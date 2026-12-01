"""Off-target search: Cas-OFFinder input construction, parsing and gating.

Two complementary scans.

Full scan      every position within a few mismatches of the whole spacer. This
               is what decides pass or fail.
Seed scan      only the PAM-proximal seed is constrained and the distal end is
               left free, because dCas binding tolerates distal mismatches that
               cleavage would not. Seed-matched sites inside regulatory regions
               are ubiquitous background for every guide, so this scan ranks
               candidates; it must not be used to eliminate them.
"""
import re
import subprocess
from collections import Counter, defaultdict

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "GC", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
         "H": "ACT", "V": "ACG", "N": "ACGT"}


def pam_matcher(pams):
    return [re.compile("".join(f"[{IUPAC[c]}]" for c in p)) for p in pams]


def is_compatible(pam, matchers):
    return any(rx.fullmatch(pam) for rx in matchers)


class Architecture:
    """Where the PAM sits relative to the protospacer, and where the seed is."""

    def __init__(self, spacer_length, pam_length, pam_side="5prime",
                 seed_length=10):
        self.L = spacer_length
        self.pam_length = pam_length
        self.five_prime = pam_side == "5prime"
        self.seed_length = seed_length

    def pattern(self, pam):
        """Cas-OFFinder search pattern line."""
        return (pam + "N" * self.L) if self.five_prime else ("N" * self.L + pam)

    def full_query(self, spacer):
        n = "N" * self.pam_length
        return (n + spacer) if self.five_prime else (spacer + n)

    def seed_of(self, spacer):
        return spacer[:self.seed_length] if self.five_prime \
            else spacer[-self.seed_length:]

    def seed_query(self, seed):
        """Seed fixed, distal end unconstrained."""
        n = "N" * self.pam_length
        free = "N" * (self.L - self.seed_length)
        return (n + seed + free) if self.five_prime else (free + seed + n)

    def split_hit(self, dna):
        """Cas-OFFinder reports PAM+protospacer; -> (pam, protospacer)."""
        dna = dna.upper()
        if self.five_prime:
            return dna[:self.pam_length], dna[self.pam_length:]
        return dna[self.L:], dna[:self.L]

    def split_seed(self, protospacer):
        if self.five_prime:
            return protospacer[:self.seed_length], protospacer[self.seed_length:]
        return protospacer[-self.seed_length:], protospacer[:-self.seed_length]

    def centre_offset(self):
        """Offset from the reported start to the middle of the matched window."""
        return (self.pam_length + self.L) // 2


def write_input(path, target, pattern, queries):
    """queries: iterable of (sequence, mismatches)."""
    with open(path, "w") as fh:
        fh.write(f"{target}\n{pattern}\n")
        for seq, mm in queries:
            fh.write(f"{seq} {mm}\n")


def run(infile, outfile, device="C", binary="cas-offinder"):
    subprocess.run([binary, str(infile), device, str(outfile)], check=True)


def parse(path):
    """-> (query, chrom_field, pos, dna, strand, mismatches) per line."""
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            yield f[0], f[1], int(f[2]), f[3], f[4], int(f[5])


# ---- seed scan scoring ------------------------------------------------------
def score_seed_scan(outfiles, arch, spacers, windowed=True, max_total_mm=6):
    """Recompute the full-length mismatch count for every seed hit.

    spacers: {candidate_id: spacer}. Several candidates may share a seed, so
    hits are expanded back over every candidate carrying that seed.
    Returns {candidate_id: {min_total_mm, n_le_max, n_seed_exact}}.
    """
    seed2ids = defaultdict(list)
    for cid, s in spacers.items():
        seed2ids[arch.seed_of(s)].append(cid)

    best, n_le, n_exact = {}, Counter(), Counter()
    for path in outfiles:
        for q, field, pos, dna, strand, smm in parse(path):
            _, qproto = arch.split_hit(q)
            ids = seed2ids.get(arch.seed_of(qproto.upper()))
            if not ids:
                continue
            _, obs = arch.split_hit(dna)
            obs_seed, obs_distal = arch.split_seed(obs)
            if windowed:                    # header is "chrom:start-end"
                chrom, se = field.split()[0].rsplit(":", 1)
                gpos = int(se.split("-")[0]) - 1 + pos
            else:
                chrom, gpos = field.split()[0], pos
            for cid in ids:
                _, cand_distal = arch.split_seed(spacers[cid])
                total = smm + sum(a != b for a, b in zip(obs_distal, cand_distal))
                if total <= max_total_mm:
                    n_le[cid] += 1
                if smm == 0:
                    n_exact[cid] += 1
                if cid not in best or total < best[cid][0]:
                    best[cid] = (total, chrom, gpos, arch.split_hit(dna)[0])

    return {cid: dict(min_total_mm=best[cid][0] if cid in best else 99,
                      n_le_max=n_le[cid], n_seed_exact=n_exact[cid],
                      min_hit_locus=f"{best[cid][1]}:{best[cid][2]}" if cid in best else "",
                      min_hit_pam=best[cid][3] if cid in best else "")
            for cid in spacers}


# ---- full scan gating -------------------------------------------------------
def collect_hits(outfile, arch, seq2id, region_index, bindable, vector_contigs,
                 tss_index=None):
    """Annotate every full-scan hit with PAM compatibility and location.

    tss_index only supplies the gene name and offset quoted in failure messages;
    the pass/fail verdict depends on region membership alone.
    """
    matchers = pam_matcher(bindable)
    hits = defaultdict(list)
    for q, field, pos, dna, strand, mm in parse(outfile):
        _, qproto = arch.split_hit(q.upper())
        cid = seq2id[qproto]
        chrom = field.split()[0]
        pam, _ = arch.split_hit(dna)
        rec = dict(mm=mm, pam=pam, compat=is_compatible(pam, matchers),
                   chrom=chrom, pos=pos)
        if chrom in vector_contigs:
            rec.update(zone="vector", gene=chrom, off="")
        else:
            centre = pos + arch.centre_offset()
            off, gene = tss_index.nearest(chrom, centre) if tss_index else ("", "")
            rec.update(zone="in_region" if (chrom, centre) in region_index
                       else "outside", gene=gene, off=off)
        hits[cid].append(rec)
    return hits


def apply_gates(spacer, hits, ruleset, pam_agnostic_max_mm=2,
                pam_compat_region_mm=3, fail_on_vector=True):
    """-> list of failure reasons; empty means the spacer passes every gate.

    The asymmetry between the two off-target gates is deliberate. Close hits are
    failed without consulting the PAM, because at that distance it is not worth
    trusting the PAM model. At the wider distance all three conditions must hold
    together, otherwise most harmless candidates would be discarded.
    """
    bad = []
    g1 = [h for h in hits if h["mm"] <= pam_agnostic_max_mm and h["zone"] != "vector"]
    g2 = [h for h in hits if h["mm"] == pam_compat_region_mm and h["compat"]
          and h["zone"] == "in_region"]
    g3 = [h for h in hits if h["zone"] == "vector"] if fail_on_vector else []
    g4 = ruleset.check(spacer)
    if g1:
        bad.append(f"le{pam_agnostic_max_mm}mm x{len(g1)}")
    if g2:
        bad.append(f"{pam_compat_region_mm}mmPAM_in_region:"
                   + ",".join(f"{h['gene']}({h['off']})" for h in g2))
    if g3:
        bad.append(f"vector x{len(g3)}")
    if g4:
        bad.append("seqrule:" + ",".join(g4))
    return bad
