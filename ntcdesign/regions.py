"""The search region: where a bound dCas can actually change transcription.

For an effector fused to dCas the off-target question is not "does the guide
bind somewhere" but "does it bind somewhere that changes expression". Promoters
are covered by TSS windows; distal and proximal enhancers are not, so a cCRE
registry is merged in when one is supplied. Candidates are failed only on hits
inside this region.

A region can also be supplied directly as a BED file, in which case no gene
model is needed at all.
"""
import gzip
import re
from bisect import bisect_right
from collections import defaultdict

GTF_NAME = re.compile(r'gene_name "([^"]+)"')
GTF_ID = re.compile(r'gene_id "([^"]+)"')
GFF_NAME = re.compile(r"(?:^|;)(?:Name|gene_name)=([^;]+)")
GFF_ID = re.compile(r"(?:^|;)(?:gene_id|ID)=([^;]+)")

# A GTF calls every gene `gene`. Ensembl GFF3 splits them by biotype, and the
# non-coding ones outnumber the coding ones -- taking only `gene` from a mouse
# GFF3 drops about two thirds of the annotation and silently shrinks the search
# region. Override with search_region.gene_features if your file differs.
GENE_FEATURES = frozenset({"gene", "ncRNA_gene", "pseudogene"})


def _open(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def gene_label(attributes):
    """Pull a gene name out of either GTF or GFF3 attribute syntax."""
    for pattern in (GTF_NAME, GTF_ID, GFF_NAME, GFF_ID):
        m = pattern.search(attributes)
        if m:
            # GFF3 identifiers are namespaced, e.g. ID=gene:ENSMUSG00000024831
            return m.group(1).strip().split(":", 1)[-1]
    return ""


def read_tss(annotation, keep=None, features=GENE_FEATURES):
    """chrom -> sorted [(position, gene, strand)]. Accepts GTF or GFF3."""
    if isinstance(features, str):
        features = {features}
    tss = defaultdict(list)
    with _open(annotation) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9 or f[2] not in features or (keep and f[0] not in keep):
                continue
            start, end, strand = int(f[3]) - 1, int(f[4]), f[6]
            tss[f[0]].append((start if strand == "+" else end,
                              gene_label(f[8]), strand))
    for chrom in tss:
        tss[chrom].sort()
    return dict(tss)


class TssIndex:
    def __init__(self, tss):
        self.tss = tss
        self.positions = {c: [t[0] for t in v] for c, v in tss.items()}

    def nearest(self, chrom, centre):
        """-> (signed offset from the TSS, gene). Negative is upstream."""
        entries = self.tss.get(chrom)
        if not entries:
            return None, ""
        i = bisect_right(self.positions[chrom], centre)
        best = None
        for j in (i - 1, i, i + 1):
            if 0 <= j < len(entries):
                pos, gene, strand = entries[j]
                offset = (centre - pos) if strand == "+" else (pos - centre)
                if best is None or abs(offset) < abs(best[0]):
                    best = (offset, gene)
        return best or (None, "")


def read_chrom_lengths(fai):
    with open(fai) as fh:
        return {l.split("\t")[0].split()[0]: int(l.split("\t")[1]) for l in fh}


def read_bed(path, keep=None, pad=0):
    """-> [(chrom, start, end)] from a BED file, optionally padded."""
    out = []
    with _open(path) as fh:
        for line in fh:
            if line.startswith(("#", "track", "browser")) or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            if keep and f[0] not in keep:
                continue
            out.append((f[0], max(0, int(f[1]) - pad), int(f[2]) + pad))
    return out


def merge(intervals, chrom_lengths=None):
    by_chrom = defaultdict(list)
    for chrom, start, end in intervals:
        limit = chrom_lengths.get(chrom) if chrom_lengths else None
        by_chrom[chrom].append((max(0, start), min(end, limit) if limit else end))
    merged = []
    for chrom in sorted(by_chrom):
        ordered = sorted(by_chrom[chrom])
        current_start, current_end = ordered[0]
        for start, end in ordered[1:]:
            if start <= current_end:
                current_end = max(current_end, end)
            else:
                merged.append((chrom, current_start, current_end))
                current_start, current_end = start, end
        merged.append((chrom, current_start, current_end))
    return merged


def build_search_regions(fai, annotation=None, ccre_bed=None, extra_bed=None,
                         upstream=2000, downstream=1000, ccre_pad=500,
                         gene_features=GENE_FEATURES):
    """TSS windows unioned with any supplied regulatory BEDs."""
    lengths = read_chrom_lengths(fai)
    intervals = []
    if annotation:
        for chrom, entries in read_tss(annotation, keep=lengths,
                                       features=gene_features).items():
            intervals += [(chrom, pos - upstream, pos + downstream)
                          for pos, _, _ in entries]
    if ccre_bed:
        intervals += read_bed(ccre_bed, keep=lengths, pad=ccre_pad)
    if extra_bed:
        intervals += read_bed(extra_bed, keep=lengths)
    if not intervals:
        raise SystemExit("no annotation, cCRE or extra BED given -- "
                         "nothing to build a search region from")
    return merge(intervals, lengths)


def write_regions(regions, path):
    with open(path, "w") as fh:
        for chrom, start, end in regions:
            fh.write(f"{chrom}:{start + 1}-{end}\n")
    return sum(end - start for _, start, end in regions)


def read_regions(path):
    """Accepts the chrom:start-end listing or a plain BED."""
    by_chrom = defaultdict(list)
    with _open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            if "\t" in line:
                f = line.split("\t")
                by_chrom[f[0]].append((int(f[1]), int(f[2])))
            else:
                chrom, span = line.rsplit(":", 1)
                start, end = span.split("-")
                by_chrom[chrom].append((int(start) - 1, int(end)))
    for chrom in by_chrom:
        by_chrom[chrom].sort()
    return dict(by_chrom)


class RegionIndex:
    def __init__(self, regions):
        self.regions = regions
        self.starts = {c: [x[0] for x in v] for c, v in regions.items()}

    def __contains__(self, chrom_and_position):
        chrom, position = chrom_and_position
        entries = self.regions.get(chrom)
        if not entries:
            return False
        i = bisect_right(self.starts[chrom], position) - 1
        return i >= 0 and entries[i][0] <= position < entries[i][1]

    def n_intervals(self):
        return sum(len(v) for v in self.regions.values())

    def n_bases(self):
        return sum(e - s for v in self.regions.values() for s, e in v)
