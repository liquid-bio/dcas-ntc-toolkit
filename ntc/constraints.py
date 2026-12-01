"""Sequence rules shared by the design and screen commands.

Every rule is applied both inside the spacer and across each spacer/direct-repeat
junction, so a spacer that is clean on its own but creates a forbidden motif once
spliced into the crRNA scaffold is still rejected.
"""
import csv
import re

IUPAC = {"R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]", "K": "[GT]",
         "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]",
         "N": "[ACGT]"}
IUPAC_COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")


def rc(s):
    """Reverse complement, correct for degenerate bases (R<->Y, K<->M, B<->V)."""
    return s.translate(IUPAC_COMP)[::-1]


def load_enzymes(path):
    with open(path) as fh:
        return {r["enzyme"]: r["site"] for r in csv.DictReader(fh)}


def site_regex(site):
    """Match on both strands; palindromic sites collapse to one alternative."""
    pats = sorted({site, rc(site)})
    body = "|".join("".join(IUPAC.get(c, c) for c in p) for p in pats)
    return re.compile(f"(?=({body}))")          # lookahead -> overlapping hits


def compile_enzymes(sites):
    return {name: site_regex(s) for name, s in sites.items()}


def re_hits(seq, pats, lo=None):
    """Enzyme names with a site in seq; if lo is given, only sites spanning lo."""
    out = []
    for name, pat in pats.items():
        for m in pat.finditer(seq):
            a = m.start(1)
            if lo is None or (a < lo < a + len(m.group(1))):
                out.append(name)
                break
    return out


def spanning(seq, motif, boundary):
    return any(a < boundary < a + len(motif)
               for a in (m.start() for m in re.finditer(f"(?={motif})", seq)))


def max_homopolymer(s):
    return max((len(m.group(0)) for m in re.finditer(r"(.)\1*", s)), default=0)


def max_tandem(s, max_period=4):
    best = 0
    for p in range(1, max_period + 1):
        for i in range(len(s) - p):
            n = p
            while i + n + p <= len(s) and s[i + n:i + n + p] == s[i:i + p]:
                n += p
            if n > p:
                best = max(best, n)
    return best


def max_palindrome(s):
    """Longest even-length substring equal to its own reverse complement."""
    best = 0
    for i in range(len(s)):
        for j in range(i + 2, len(s) + 1, 2):
            if s[i:j] == rc(s[i:j]):
                best = max(best, j - i)
    return best


def max_tandem_spanning(s, b, max_period=4, reach=26):
    lo, hi = max(0, b - reach), min(len(s), b + reach)
    best = 0
    for p in range(1, max_period + 1):
        for i in range(lo, hi - p):
            n = p
            while i + n + p <= hi and s[i + n:i + n + p] == s[i:i + p]:
                n += p
            if n > p and i < b < i + n:
                best = max(best, n)
    return best


def max_palindrome_spanning(s, b, reach=26):
    lo, hi = max(0, b - reach), min(len(s), b + reach)
    best = 0
    for i in range(lo, b):
        for j in range(b + 1, hi + 1):
            if (j - i) % 2:
                continue
            if s[i:j] == rc(s[i:j]):
                best = max(best, j - i)
    return best


def hamming(a, b):
    return sum(x != y for x, y in zip(a, b))


class RuleSet:
    """Sequence rules bound to one guide architecture.

    junctions is a list of (label, left, right); the spacer is spliced at the
    marked side, and `left or right` is the direct repeat it abuts.
    """

    def __init__(self, spacer_length, junctions, enzyme_pats, gc,
                 max_homo, max_rep, max_pal, forbid_motifs):
        self.spacer_length = spacer_length
        self.junctions = junctions
        self.enzymes = enzyme_pats
        self.gc_lo, self.gc_hi = gc
        self.max_homo = max_homo
        self.max_rep = max_rep
        self.max_pal = max_pal
        self.forbid_motifs = forbid_motifs

    def gc_pct(self, s):
        return (s.count("G") + s.count("C")) / len(s) * 100

    def check(self, spacer, junctions=None):
        """-> list of violated rule names; empty means the spacer passes."""
        bad = []
        if len(spacer) != self.spacer_length or set(spacer) - set("ACGT"):
            return ["alphabet"]
        if not self.gc_lo <= self.gc_pct(spacer) <= self.gc_hi:
            bad.append("GC")
        if max_homopolymer(spacer) > self.max_homo:
            bad.append("homopolymer")
        for motif in self.forbid_motifs:
            if motif in spacer:
                bad.append(motif)
        if re_hits(spacer, self.enzymes):
            bad.append("RE")
        if max_tandem(spacer) > self.max_rep:
            bad.append("repeat")
        if max_palindrome(spacer) > self.max_pal:
            bad.append("palindrome")

        for label, left, right in (self.junctions if junctions is None else junctions):
            s = (left or "") + spacer + (right or "")
            b = len(left) if left else len(spacer)
            for motif in self.forbid_motifs:
                if spanning(s, motif, b):
                    bad.append(f"J_{motif}:{label}")
            if any(spanning(s, base * (self.max_homo + 1), b) for base in "ACGT"):
                bad.append(f"J_homo:{label}")
            if re_hits(s, self.enzymes, lo=b):
                bad.append(f"J_RE:{label}")
            if max_tandem_spanning(s, b) > self.max_rep:
                bad.append(f"J_repeat:{label}")
            if max_palindrome_spanning(s, b) > self.max_pal:
                bad.append(f"J_palindrome:{label}")
        return bad
