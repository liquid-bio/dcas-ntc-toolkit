"""Off-target search: Cas-OFFinder input construction, parsing and gating.

Two complementary scans.

Full scan      every position within a few mismatches of the whole spacer. This
               is what decides pass or fail.
Seed scan      only the PAM-proximal seed is constrained and the distal end is
               left free, because dCas binding tolerates distal mismatches that
               cleavage would not. Seed-matched sites inside regulatory regions
               are ubiquitous background for every guide, so this scan ranks
               candidates; it must not be used to eliminate them.

A Cas-OFFinder run fixes one PAM pattern and one spacer length, so a library
that mixes PAM patterns or spacer lengths needs one input file per combination.
`NucleaseLayout.scans()` enumerates them.
"""
import os
import re
import subprocess
from collections import defaultdict
from pathlib import Path

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT",
         "S": "GC", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT",
         "H": "ACT", "V": "ACG", "N": "ACGT"}


def pam_matchers(pams):
    return [re.compile("".join(f"[{IUPAC[c]}]" for c in p)) for p in pams]


def pam_is_bindable(pam, matchers):
    return any(m.fullmatch(pam) for m in matchers)


class ScanLayout:
    """One PAM pattern at one spacer length: the unit a scan runs over."""

    def __init__(self, pam, spacer_length, pam_side="5prime", seed_length=10):
        self.pam = pam
        self.pam_length = len(pam)
        self.spacer_length = spacer_length
        self.pam_is_5_prime = pam_side == "5prime"
        self.seed_length = min(seed_length, spacer_length)

    def __repr__(self):
        return f"ScanLayout({self.pam}, {self.spacer_length}nt)"

    @property
    def pattern(self):
        """The Cas-OFFinder pattern line."""
        spacer = "N" * self.spacer_length
        return (self.pam + spacer) if self.pam_is_5_prime else (spacer + self.pam)

    def full_query(self, spacer):
        pam = "N" * self.pam_length
        return (pam + spacer) if self.pam_is_5_prime else (spacer + pam)

    def seed_of(self, spacer):
        return spacer[:self.seed_length] if self.pam_is_5_prime \
            else spacer[-self.seed_length:]

    def seed_query(self, seed):
        """Seed fixed, distal end left unconstrained."""
        pam = "N" * self.pam_length
        free = "N" * (self.spacer_length - self.seed_length)
        return (pam + seed + free) if self.pam_is_5_prime else (free + seed + pam)

    def split_hit(self, dna):
        """Cas-OFFinder reports PAM and protospacer joined; -> (pam, spacer)."""
        dna = dna.upper()
        if self.pam_is_5_prime:
            return dna[:self.pam_length], dna[self.pam_length:]
        return dna[self.spacer_length:], dna[:self.spacer_length]

    def split_seed(self, spacer):
        """-> (seed, distal)."""
        if self.pam_is_5_prime:
            return spacer[:self.seed_length], spacer[self.seed_length:]
        return spacer[-self.seed_length:], spacer[:-self.seed_length]

    def centre_offset(self):
        """From the reported start to the middle of the matched window."""
        return (self.pam_length + self.spacer_length) // 2


class NucleaseLayout:
    """A nuclease's PAM placement and seed, independent of spacer length."""

    def __init__(self, bindable_pams, pam_side="5prime", seed_length=10,
                 also_scan=()):
        self.bindable_pams = list(bindable_pams)
        self.also_scan = list(also_scan)
        self.pam_side = pam_side
        self.seed_length = seed_length
        self._matchers = pam_matchers(self.bindable_pams)

    @property
    def all_pams(self):
        return self.bindable_pams + self.also_scan

    def scan(self, pam, spacer_length):
        return ScanLayout(pam, spacer_length, self.pam_side, self.seed_length)

    def scans(self, spacer_lengths, pams=None):
        """Every (PAM, length) combination a scan has to cover."""
        return [self.scan(pam, n)
                for pam in (self.bindable_pams if pams is None else pams)
                for n in sorted(set(spacer_lengths))]

    def is_bindable(self, pam):
        return pam_is_bindable(pam, self._matchers)


def group_by_length(spacers):
    """{length: {id: spacer}} -- scans are built per length."""
    out = defaultdict(dict)
    for name, spacer in spacers.items():
        out[len(spacer)][name] = spacer
    return dict(out)


def write_input(path, target, pattern, queries):
    """queries: iterable of (sequence, mismatches)."""
    with open(path, "w") as fh:
        fh.write(f"{target}\n{pattern}\n")
        for seq, mismatches in queries:
            fh.write(f"{seq} {mismatches}\n")


def run(infile, outfile, device="C", binary="cas-offinder"):
    """Run one scan, writing through a temporary file and renaming on success.

    A scan killed partway through -- a job hitting its wall time, a node going
    down -- would otherwise leave a truncated output that looks finished to the
    next step. Fewer hits read as fewer off-targets, so candidates come back
    looking safer than they are, which is the wrong direction to fail in. The
    temporary name carries the pid so concurrent runs of the same row do not
    write over each other before the rename.
    """
    outfile = Path(outfile)
    partial = outfile.with_name(f"{outfile.name}.{os.getpid()}.partial")
    try:
        subprocess.run([binary, str(infile), device, str(partial)], check=True)
    except FileNotFoundError:
        partial.unlink(missing_ok=True)
        raise SystemExit(
            f"{binary} not found. The off-target scans need Cas-OFFinder:\n"
            f"  conda install -c bioconda cas-offinder\n"
            f"Or point tools.cas_offinder at it, or run the scans yourself --\n"
            f"the manifest lists every command.")
    except BaseException:
        partial.unlink(missing_ok=True)
        raise
    partial.replace(outfile)


def parse(path):
    """-> (query, target_field, position, dna, strand, mismatches) per line."""
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            yield f[0], f[1], int(f[2]), f[3], f[4], int(f[5])


def _locus(field, position, windowed):
    """Resolve a hit to (chrom, genomic position).

    Scans run on extracted windows report coordinates relative to a header of
    the form chrom:start-end; whole-contig scans report them directly.
    """
    if not windowed:
        return field.split()[0], position
    chrom, span = field.split()[0].rsplit(":", 1)
    return chrom, int(span.split("-")[0]) - 1 + position


# ---- seed scan scoring ------------------------------------------------------
def score_seed_scan(outputs, spacers, windowed=True, max_total_mismatch=6):
    """Recompute the full-length mismatch count behind every seed hit.

    outputs: iterable of (path, ScanLayout). Several candidates can share a
    seed, so each hit is expanded back over every candidate carrying it.
    """
    per_length = group_by_length(spacers)
    summary = {name: dict(min_total_mismatch=99, n_hits_within_mismatch=0,
                          n_seed_exact=0, nearest_locus="", nearest_pam="")
               for name in spacers}

    for path, layout in outputs:
        here = per_length.get(layout.spacer_length)
        if not here:
            continue
        seed_to_ids = defaultdict(list)
        for name, spacer in here.items():
            seed_to_ids[layout.seed_of(spacer)].append(name)

        for query, field, position, dna, _strand, seed_mm in parse(path):
            _, query_spacer = layout.split_hit(query)
            ids = seed_to_ids.get(layout.seed_of(query_spacer.upper()))
            if not ids:
                continue
            pam, observed = layout.split_hit(dna)
            _, observed_distal = layout.split_seed(observed)
            chrom, genomic = _locus(field, position, windowed)
            for name in ids:
                _, candidate_distal = layout.split_seed(here[name])
                total = seed_mm + sum(a != b for a, b in
                                      zip(observed_distal, candidate_distal))
                row = summary[name]
                if total <= max_total_mismatch:
                    row["n_hits_within_mismatch"] += 1
                if seed_mm == 0:
                    row["n_seed_exact"] += 1
                if total < row["min_total_mismatch"]:
                    row.update(min_total_mismatch=total,
                               nearest_locus=f"{chrom}:{genomic}",
                               nearest_pam=pam)
    return summary


# ---- full scan gating -------------------------------------------------------
HIT_WARNING_THRESHOLD = 2_000_000


def collect_hits(outputs, nuclease, spacers, region_index, vector_contigs,
                 tss_index=None, windowed=False, log=print):
    """Annotate every full-scan hit with PAM bindability and location.

    outputs: iterable of (path, ScanLayout). tss_index only supplies the gene
    name quoted in failure messages; the verdict depends on region membership.

    Unlike the seed scan, this holds every hit in memory, at roughly 430 MB per
    million. That is irrelevant at the intended operating point -- a 23-mer at
    three mismatches hits a mammalian genome only tens of times -- but hit
    counts grow combinatorially with the mismatch allowance, so a raised
    `genome_scan.max_mismatch` is the thing that makes this expensive.
    """
    # Several candidates may carry the same sequence; a hit belongs to all of
    # them, so this maps to a list rather than to one name.
    by_sequence = defaultdict(list)
    for name, spacer in spacers.items():
        by_sequence[spacer].append(name)

    hits = defaultdict(list)
    for path, layout in outputs:
        for query, field, position, dna, _strand, mismatches in parse(path):
            _, query_spacer = layout.split_hit(query.upper())
            names = by_sequence.get(query_spacer)
            if not names:
                continue
            chrom, genomic = _locus(field, position, windowed)
            pam, _ = layout.split_hit(dna)
            record = dict(mismatches=mismatches, pam=pam,
                          bindable=nuclease.is_bindable(pam),
                          chrom=chrom, position=genomic)
            if chrom in vector_contigs:
                record.update(zone="vector", gene=chrom, tss_offset="")
            else:
                centre = genomic + layout.centre_offset()
                offset, gene = tss_index.nearest(chrom, centre) \
                    if tss_index else ("", "")
                record.update(
                    zone="regulatory" if (chrom, centre) in region_index
                    else "elsewhere", gene=gene, tss_offset=offset)
            for name in names:
                hits[name].append(dict(record))

    total = sum(len(v) for v in hits.values())
    if total >= HIT_WARNING_THRESHOLD:
        log(f"   WARNING: {total:,} hits held in memory (~{total * 430 / 1e6:.0f} MB). "
            f"That is far above what a few mismatches should produce -- check "
            f"genome_scan.max_mismatch and the spacer length.")
    return hits


def apply_gates(spacer, hits, ruleset, any_pam_max_mismatch=2,
                regulatory_mismatch=3, reject_vector_hits=True):
    """-> list of failure reasons; empty means the spacer passes every gate.

    The asymmetry between the two off-target gates is deliberate. Close hits are
    failed without consulting the PAM, because at that distance the PAM model is
    not worth trusting. At the wider distance all three conditions must hold
    together, otherwise most harmless candidates would be discarded -- bindable
    PAMs are everywhere.
    """
    reasons = []
    close = [h for h in hits
             if h["mismatches"] <= any_pam_max_mismatch and h["zone"] != "vector"]
    regulatory = [h for h in hits if h["mismatches"] == regulatory_mismatch
                  and h["bindable"] and h["zone"] == "regulatory"]
    vector = [h for h in hits if h["zone"] == "vector"] if reject_vector_hits else []
    sequence = ruleset.violations(spacer)

    if close:
        reasons.append(f"within_{any_pam_max_mismatch}mm x{len(close)}")
    if regulatory:
        reasons.append(
            f"{regulatory_mismatch}mm_bindable_in_regulatory:"
            + ",".join(f"{h['gene']}({h['tss_offset']})" for h in regulatory))
    if vector:
        reasons.append(f"vector x{len(vector)}")
    if sequence:
        reasons.append("sequence:" + ",".join(sequence))
    return reasons


def summarise_hits(hits, regulatory_mismatch):
    return dict(
        n_genome_hits=len(hits),
        n_hits_bindable_pam=sum(1 for h in hits
                                if h["mismatches"] == regulatory_mismatch
                                and h["bindable"]),
        n_hits_regulatory=sum(1 for h in hits if h["zone"] == "regulatory"))
