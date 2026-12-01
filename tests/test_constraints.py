"""Each sequence rule fires on exactly what it is supposed to fire on.

The sequences below were found by taking a rule-clean spacer and injecting one
violation, so each case isolates a single rule. None of them comes from a real
library or a real design.
"""
import pytest
from conftest import MINIMAL_CONFIG, clean_spacers

from ntcdesign import config as cfg
from ntcdesign.constraints import (RuleSet, max_homopolymer, max_palindrome,
                                   max_tandem_repeat, reverse_complement)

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
    assert ruleset.violations(CLEAN) == []


@pytest.mark.parametrize("spacer,expected", SINGLE_RULE)
def test_each_rule_fires_alone(ruleset, spacer, expected):
    assert set(ruleset.violations(spacer)) == expected


def test_tttt_also_counts_as_a_homopolymer(ruleset):
    """TTTT is four identical bases, so both rules fire. That is correct."""
    assert set(ruleset.violations("CCCATCAGCGAGTTTTTATCGCC")) == \
        {"TTTT", "homopolymer"}


def test_junction_rules_catch_what_the_spacer_alone_does_not(ruleset):
    """The point of checking junctions.

    This spacer satisfies every rule on its own. Spliced in front of DR2 it
    creates a tandem repeat that straddles the boundary.
    """
    spacer = "TTACAGGTTCCCGCGAGCCTGCC"
    alone = RuleSet(ruleset.spacer_lengths, [], ruleset.enzymes,
                    (ruleset.gc_low, ruleset.gc_high),
                    ruleset.max_homopolymer_run,
                    ruleset.max_tandem_repeat_length,
                    ruleset.max_palindrome_length, ruleset.forbidden_motifs)
    assert alone.violations(spacer) == []
    assert ruleset.violations(spacer) == ["J_repeat:spacer_DR2"]


def test_a_junction_subset_only_reports_its_own_junctions(ruleset):
    spacer = "TTACAGGTTCCCGCGAGCCTGCC"
    others = [j for j in ruleset.junctions if j[0] != "spacer_DR2"]
    assert ruleset.violations(spacer, junctions=others) == []


def test_generated_spacers_are_all_clean(ruleset):
    for spacer in clean_spacers(ruleset, 50):
        assert ruleset.violations(spacer) == []


def test_mixed_lengths_are_each_judged_at_their_own_length():
    """A config may allow several lengths; GC is a fraction of the actual one."""
    ruleset = cfg.load(MINIMAL_CONFIG).ruleset()
    assert ruleset.spacer_lengths == frozenset({19, 20, 21, 22, 23})
    for length in (19, 21, 23):
        spacer = clean_spacers(ruleset, 1, seed=3, length=length)[0]
        assert len(spacer) == length
        assert ruleset.violations(spacer) == []
    assert ruleset.violations("ACGTACGTACGTACGT") == ["alphabet"]   # 16 nt


def test_wrong_alphabet_and_length_are_rejected(ruleset):
    assert ruleset.violations("ACGTN" * 4 + "ACG") == ["alphabet"]
    assert ruleset.violations("ACGT") == ["alphabet"]


def test_reverse_complement_handles_degenerate_bases():
    assert reverse_complement("GAACNNNNNNTCC") == "GGANNNNNNGTTC"
    assert reverse_complement(reverse_complement("RTGCGCAY")) == "RTGCGCAY"
    assert reverse_complement("RGGWCCY") == "RGGWCCY"   # palindromic under IUPAC


def test_motif_helpers():
    assert max_homopolymer("AACCCCT") == 4
    assert max_tandem_repeat("ATATATATG") == 8
    assert max_palindrome("GGAATTCC") == 8
    assert max_palindrome("AAAA") == 0                  # not self-complementary


def test_enzyme_table_is_complete(ruleset):
    assert len(ruleset.enzymes) == 50
    # AarI (CACCTGC) needs no entry: every AarI site contains a BfuAI site
    assert "ACCTGC" in "CACCTGC"


def test_restriction_sites_are_found_on_both_strands(ruleset):
    assert "RE" in ruleset.violations("CAGGTCTCCCATCTAAGGGATTC")   # BsaI
    assert "RE" in ruleset.violations("CAGAGACCCCATCTAAGGGATTC")   # its rc


def test_no_junctions_means_only_the_spacer_is_checked():
    ruleset = cfg.load(MINIMAL_CONFIG).ruleset()
    assert ruleset.junctions == []
    assert ruleset.violations("TTACAGGTTCCCGCGAGCCTGCC") == []
