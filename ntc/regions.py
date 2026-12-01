"""The search region: where a bound dCas can actually drive transcription.

For an activator the off-target question is not "does the guide bind somewhere"
but "does it bind somewhere that changes expression". Promoters are covered by
TSS windows; distal and proximal enhancers are not, so a cCRE registry is merged
in when one is supplied. Candidates are only failed on hits inside this region.
"""
import gzip
import re
from bisect import bisect_right
from collections import defaultdict

GENE_NAME = re.compile(r'gene_name "([^"]+)"')
GENE_ID = re.compile(r'gene_id "([^"]+)"')


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_tss(gtf, keep=None):
    """chrom -> sorted [(position, gene_name, strand)] for every gene."""
    tss = defaultdict(list)
    with _open(gtf) as fh:
        for line in fh:
            if line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] != "gene" or (keep and f[0] not in keep):
                continue
            s, e, strand = int(f[3]) - 1, int(f[4]), f[6]
            m = GENE_NAME.search(f[8]) or GENE_ID.search(f[8])
            tss[f[0]].append((s if strand == "+" else e, m.group(1), strand))
    for c in tss:
        tss[c].sort()
    return dict(tss)


class TssIndex:
    def __init__(self, tss):
        self.tss = tss
        self.pos = {c: [t[0] for t in v] for c, v in tss.items()}

    def nearest(self, chrom, centre):
        """-> (signed offset from the TSS, gene name). Negative is upstream."""
        tl = self.tss.get(chrom)
        if not tl:
            return None, ""
        i = bisect_right(self.pos[chrom], centre)
        best = None
        for j in (i - 1, i, i + 1):
            if 0 <= j < len(tl):
                p, name, strand = tl[j]
                off = (centre - p) if strand == "+" else (p - centre)
                if best is None or abs(off) < abs(best[0]):
                    best = (off, name)
        return best or (None, "")


def read_chrom_lengths(fai):
    with open(fai) as fh:
        return {l.split("\t")[0].split()[0]: int(l.split("\t")[1]) for l in fh}


def build(gtf, fai, ccre_bed=None, upstream=2000, downstream=1000, ccre_pad=500):
    """Merged TSS windows unioned with padded cCREs. -> [(chrom, start, end)]."""
    clen = read_chrom_lengths(fai)
    iv = defaultdict(list)

    for chrom, entries in read_tss(gtf, keep=clen).items():
        for pos, _, _ in entries:
            iv[chrom].append((max(0, pos - upstream),
                              min(clen[chrom], pos + downstream)))

    if ccre_bed:
        with _open(ccre_bed) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if f[0] not in clen:
                    continue
                iv[f[0]].append((max(0, int(f[1]) - ccre_pad),
                                 min(clen[f[0]], int(f[2]) + ccre_pad)))

    regions = []
    for c in sorted(iv):
        lst = sorted(iv[c])
        cs, ce = lst[0]
        for s, e in lst[1:]:
            if s <= ce:
                ce = max(ce, e)
            else:
                regions.append((c, cs, ce))
                cs, ce = s, e
        regions.append((c, cs, ce))
    return regions


def write(regions, path):
    with open(path, "w") as fh:
        for c, s, e in regions:
            fh.write(f"{c}:{s + 1}-{e}\n")
    return sum(e - s for _, s, e in regions)


def read(path):
    reg = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            c, se = line.strip().rsplit(":", 1)
            s, e = se.split("-")
            reg[c].append((int(s) - 1, int(e)))
    for c in reg:
        reg[c].sort()
    return dict(reg)


class RegionIndex:
    def __init__(self, regions):
        self.reg = regions
        self.start = {c: [x[0] for x in v] for c, v in regions.items()}

    def __contains__(self, chrom_pos):
        chrom, pos = chrom_pos
        v = self.reg.get(chrom)
        if not v:
            return False
        i = bisect_right(self.start[chrom], pos) - 1
        return i >= 0 and v[i][0] <= pos < v[i][1]

    def n_intervals(self):
        return sum(len(v) for v in self.reg.values())
