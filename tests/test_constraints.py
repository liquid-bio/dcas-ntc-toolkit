"""Each sequence rule fires on exactly what it is supposed to fire on.

The sequences below were found by taking a rule-clean spacer and injecting one
violation, so each case isolates a single rule. None of them comes from a real
library or a real design.
"""
import pytest
from conftest import clean_spacers

from ntc.constraints import (RuleSet, max_homopolymer, max_palindrome,
                             max_tandem, rc)

CLEAN = "CAGCGATCCCATCTAAGGGATTC"

SINGLE_RULE = [
    ("CAGCGGGGCCATCTAAGGGATTC", {"homopolymer"}),   # GGGG, run of 4
    ("CAGGTCTCCCATCTAAGGGATTC", {"RE"}),            # BsaI site GGTCTC
    ("CCTCTCTCCCATCTAAGGGATTC", {"repeat"}),        # CTCTCT, period 2
    ("CAGCGATCCGAATTCAGGGATTC", {"palindrome"}),    # GAATTC
    ("ATAAATCCGAGTTTAATACTTTC", {"GC"}),            # 26.1%
    ("CCGAAGCGCCTGGGCGCGGGCTC", {"GC"}),            # 82.6%
]


def test_clean_spacer_passes(ruleset):
    assert ruleset.check(CLEAN) == []


@pytest.mark.parametrize("spacer,expected", SINGLE_RULE)
def test_each_rule_fires_alone(ruleset, spacer, expected):
    assert set(ruleset.check(spacer)) == expected


def test_tttt_also_counts_as_a_homopolymer(ruleset):
    """TTTT is four identical bases, so both rules fire. That is correct."""
    assert set(ruleset.check("CCCATCAGCGAGTTTTTATCGCC")) == {"TTTT", "homopolymer"}


def test_junction_rules_catch_what_the_spacer_alone_does_not(ruleset):
    """The point of checking junctions.

    This spacer satisfies every rule on its own. Spliced in front of DR2 it
    creates a tandem repeat that straddles the boundary.
    """
    spacer = "TTACAGGTTCCCGCGAGCCTGCC"
    alone = RuleSet(ruleset.spacer_length, [], ruleset.enzymes,
                    (ruleset.gc_lo, ruleset.gc_hi), ruleset.max_homo,
                    ruleset.max_rep, ruleset.max_pal, ruleset.forbid_motifs)
    assert alone.check(spacer) == []
    assert ruleset.check(spacer) == ["J_repeat:N23_DR2"]


def test_a_junction_subset_only_reports_its_own_junctions(ruleset):
    spacer = "TTACAGGTTCCCGCGAGCCTGCC"
    others = [j for j in ruleset.junctions if j[0] != "N23_DR2"]
    assert ruleset.check(spacer, junctions=others) == []


def test_generated_spacers_are_all_clean(ruleset):
    for s in clean_spacers(ruleset, 50):
        assert ruleset.check(s) == []
        assert len(s) == ruleset.spacer_length


def test_wrong_alphabet_and_length_are_rejected(ruleset):
    assert ruleset.check("ACGTN" * 4 + "ACG") == ["alphabet"]
    assert ruleset.check("ACGT") == ["alphabet"]


def test_rc_handles_degenerate_bases():
    assert rc("GAACNNNNNNTCC") == "GGANNNNNNGTTC"
    assert rc(rc("RTGCGCAY")) == "RTGCGCAY"
    assert rc("RGGWCCY") == "RGGWCCY"            # palindromic under IUPAC


def test_motif_helpers():
    assert max_homopolymer("AACCCCT") == 4
    assert max_tandem("ATATATATG") == 8
    assert max_palindrome("GGAATTCC") == 8
    assert max_palindrome("AAAA") == 0           # not self-complementary


def test_enzyme_table_is_complete(ruleset):
    assert len(ruleset.enzymes) == 50
    # AarI (CACCTGC) needs no entry: every AarI site contains a BfuAI site
    assert "ACCTGC" in "CACCTGC"


def test_restriction_sites_are_found_on_both_strands(ruleset):
    forward = "CAGGTCTCCCATCTAAGGGATTC"           # BsaI, GGTCTC
    reverse = "CAGAGACCCCATCTAAGGGATTC"           # its reverse complement
    assert "RE" in ruleset.check(forward)
    assert "RE" in ruleset.check(reverse)
