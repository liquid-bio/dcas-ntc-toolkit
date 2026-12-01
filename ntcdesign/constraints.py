"""Sequence rules shared by the design and screen commands.

Every rule is applied both inside the spacer and across each spacer/direct-repeat
junction, so a spacer that is clean on its own but creates a forbidden motif once
spliced into the crRNA scaffold is still rejected.

Spacer length is a set rather than a single value: a library may mix lengths,
and a control has to be judged at whatever length it actually is.
"""
import csv
import re

IUPAC = {"R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
         "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]",
         "N": "[ACGT]"}
IUPAC_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def reverse_complement(seq):
    """Correct for degenerate bases too (R<->Y, K<->M, B<->V, S/W/N self-pair)."""
    return seq.translate(IUPAC_COMPLEMENT)[::-1]


rc = reverse_complement


def load_enzyme_sites(path):
    with open(path) as fh:
        return {row["enzyme"]: row["site"] for row in csv.DictReader(fh)}


def site_pattern(site):
    """Match a recognition site on both strands; palindromes collapse to one."""
    both = sorted({site, reverse_complement(site)})
    body = "|".join("".join(IUPAC.get(c, c) for c in s) for s in both)
    return re.compile(f"(?=({body}))")          # lookahead -> overlapping hits


def compile_enzyme_sites(sites):
    return {name: site_pattern(site) for name, site in sites.items()}


def enzyme_hits(seq, patterns, crossing=None):
    """Enzymes with a site in seq; with `crossing`, only sites spanning it."""
    found = []
    for name, pattern in patterns.items():
        for m in pattern.finditer(seq):
            start = m.start(1)
            if crossing is None or start < crossing < start + len(m.group(1)):
                found.append(name)
                break
    return found


def crosses(seq, motif, boundary):
    """True when an occurrence of motif straddles boundary."""
    return any(start < boundary < start + len(motif)
               for start in (m.start() for m in re.finditer(f"(?={motif})", seq)))


def max_homopolymer(seq):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", seq)), default=0)


def max_tandem_repeat(seq, max_period=4):
    longest = 0
    for period in range(1, max_period + 1):
        for i in range(len(seq) - period):
            n = period
            while i + n + period <= len(seq) and \
                    seq[i + n:i + n + period] == seq[i:i + period]:
                n += period
            if n > period:
                longest = max(longest, n)
    return longest


def max_palindrome(seq):
    """Longest even-length substring equal to its own reverse complement."""
    longest = 0
    for i in range(len(seq)):
        for j in range(i + 2, len(seq) + 1, 2):
            if seq[i:j] == reverse_complement(seq[i:j]):
                longest = max(longest, j - i)
    return longest


def max_tandem_repeat_crossing(seq, boundary, max_period=4, reach=26):
    lo, hi = max(0, boundary - reach), min(len(seq), boundary + reach)
    longest = 0
    for period in range(1, max_period + 1):
        for i in range(lo, hi - period):
            n = period
            while i + n + period <= hi and \
                    seq[i + n:i + n + period] == seq[i:i + period]:
                n += period
            if n > period and i < boundary < i + n:
                longest = max(longest, n)
    return longest


def max_palindrome_crossing(seq, boundary, reach=26):
    lo, hi = max(0, boundary - reach), min(len(seq), boundary + reach)
    longest = 0
    for i in range(lo, boundary):
        for j in range(boundary + 1, hi + 1):
            if (j - i) % 2 == 0 and seq[i:j] == reverse_complement(seq[i:j]):
                longest = max(longest, j - i)
    return longest


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


class RuleSet:
    """Sequence rules bound to one guide architecture.

    junctions is a list of (label, left, right); the spacer is spliced at the
    open side and `left or right` is the repeat it abuts. An empty list means
    the construct has no repeats to collide with, and only the spacer itself is
    checked.
    """

    def __init__(self, spacer_lengths, junctions, enzyme_patterns, gc_range,
                 max_homopolymer_run, max_tandem_repeat_length,
                 max_palindrome_length, forbidden_motifs):
        self.spacer_lengths = frozenset(spacer_lengths)
        self.junctions = junctions
        self.enzymes = enzyme_patterns
        self.gc_low, self.gc_high = gc_range
        self.max_homopolymer_run = max_homopolymer_run
        self.max_tandem_repeat_length = max_tandem_repeat_length
        self.max_palindrome_length = max_palindrome_length
        self.forbidden_motifs = forbidden_motifs

    @property
    def default_length(self):
        return max(self.spacer_lengths)

    def gc_percent(self, spacer):
        return (spacer.count("G") + spacer.count("C")) / len(spacer) * 100

    def violations(self, spacer, junctions=None):
        """-> list of violated rule names; empty means the spacer passes."""
        bad = []
        if len(spacer) not in self.spacer_lengths or set(spacer) - set("ACGT"):
            return ["alphabet"]
        if not self.gc_low <= self.gc_percent(spacer) <= self.gc_high:
            bad.append("GC")
        if max_homopolymer(spacer) > self.max_homopolymer_run:
            bad.append("homopolymer")
        for motif in self.forbidden_motifs:
            if motif in spacer:
                bad.append(motif)
        if enzyme_hits(spacer, self.enzymes):
            bad.append("RE")
        if max_tandem_repeat(spacer) > self.max_tandem_repeat_length:
            bad.append("repeat")
        if max_palindrome(spacer) > self.max_palindrome_length:
            bad.append("palindrome")

        for label, left, right in (self.junctions if junctions is None
                                   else junctions):
            context = (left or "") + spacer + (right or "")
            boundary = len(left) if left else len(spacer)
            for motif in self.forbidden_motifs:
                if crosses(context, motif, boundary):
                    bad.append(f"J_{motif}:{label}")
            if any(crosses(context, base * (self.max_homopolymer_run + 1), boundary)
                   for base in "ACGT"):
                bad.append(f"J_homopolymer:{label}")
            if enzyme_hits(context, self.enzymes, crossing=boundary):
                bad.append(f"J_RE:{label}")
            if max_tandem_repeat_crossing(context, boundary) > \
                    self.max_tandem_repeat_length:
                bad.append(f"J_repeat:{label}")
            if max_palindrome_crossing(context, boundary) > \
                    self.max_palindrome_length:
                bad.append(f"J_palindrome:{label}")
        return bad
