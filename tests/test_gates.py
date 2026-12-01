"""The gates encode the activation-specific off-target rule.

A candidate is failed only when a hit is close in sequence, carries a bindable
PAM, and sits inside a regulatory region. Drop any one of the three and it
should survive. These tests pin that down, because it is the whole point of the
tool and the easiest thing to break while refactoring.
"""
from conftest import clean_spacers

from ntcdesign.offtarget import (NucleaseLayout, ScanLayout, apply_gates,
                                 collect_hits, summarise_hits)
from ntcdesign.regions import RegionIndex

NUCLEASE = NucleaseLayout(["TTYN", "VTTV", "TRTV"], seed_length=10)
LAYOUT = ScanLayout("NNNN", spacer_length=23, seed_length=10)


def hit(mismatches, zone, bindable=True, gene="Gene1", offset=-200):
    return dict(mismatches=mismatches, zone=zone, bindable=bindable, gene=gene,
                tss_offset=offset, pam="TTCA", chrom="chr1", position=1000)


def gates(spacer, hits, ruleset):
    return apply_gates(spacer, hits, ruleset, any_pam_max_mismatch=2,
                       regulatory_mismatch=3, reject_vector_hits=True)


def test_no_hits_passes(ruleset):
    assert gates(clean_spacers(ruleset, 1)[0], [], ruleset) == []


def test_three_mismatch_hit_fails_only_with_pam_and_region(ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    assert gates(spacer, [hit(3, "regulatory", bindable=True)], ruleset)
    assert gates(spacer, [hit(3, "elsewhere", bindable=True)], ruleset) == []
    assert gates(spacer, [hit(3, "regulatory", bindable=False)], ruleset) == []


def test_close_hits_fail_regardless_of_pam_or_region(ruleset):
    """At two mismatches the PAM model is not trusted, so proximity wins."""
    spacer = clean_spacers(ruleset, 1)[0]
    for mismatches in (0, 1, 2):
        for zone in ("regulatory", "elsewhere"):
            for bindable in (True, False):
                reasons = gates(spacer, [hit(mismatches, zone, bindable)], ruleset)
                assert reasons, (mismatches, zone, bindable)
                assert reasons[0].startswith("within_2mm")


def test_vector_hit_fails(ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    assert any(r.startswith("vector")
               for r in gates(spacer, [hit(3, "vector", bindable=False)], ruleset))


def test_vector_hits_are_not_counted_as_genomic(ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    reasons = gates(spacer, [hit(0, "vector")], ruleset)
    assert [r.split()[0] for r in reasons] == ["vector"]


def test_sequence_rules_are_revalidated(ruleset):
    assert gates("CAGGTCTCCCATCTAAGGGATTC", [], ruleset) == ["sequence:RE"]


def test_every_failure_is_reported_not_just_the_first(ruleset):
    reasons = gates("CAGGTCTCCCATCTAAGGGATTC",
                    [hit(1, "elsewhere"), hit(3, "regulatory")], ruleset)
    kinds = {r.split()[0].split(":")[0] for r in reasons}
    assert kinds == {"within_2mm", "3mm_bindable_in_regulatory", "sequence"}


def test_summarise_hits_counts_each_category(ruleset):
    hits = [hit(3, "regulatory", True), hit(3, "elsewhere", True),
            hit(1, "regulatory", False), hit(0, "vector", False)]
    assert summarise_hits(hits, regulatory_mismatch=3) == dict(
        n_genome_hits=4, n_hits_bindable_pam=2, n_hits_regulatory=2)


# ---- collect_hits ----------------------------------------------------------
def test_collect_hits_classifies_by_position(tmp_path, ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    regions = RegionIndex({"chr1": [(900, 1100)], "chr2": [(0, 10)]})
    scan = tmp_path / "scan.tsv"
    scan.write_text(
        f"NNNN{spacer}\tchr1\t1000\tTTCA{spacer}\t+\t0\n"      # inside
        f"NNNN{spacer}\tchr2\t5000\tTTCA{spacer}\t+\t3\n"      # outside
        f"NNNN{spacer}\tpUC19\t10\tAAAA{spacer}\t+\t2\n")      # vector

    hits = collect_hits([(scan, LAYOUT)], NUCLEASE, {"c1": spacer}, regions,
                        vector_contigs={"pUC19"})["c1"]
    assert [h["zone"] for h in hits] == ["regulatory", "elsewhere", "vector"]
    assert [h["bindable"] for h in hits] == [True, True, False]
    assert hits[0]["gene"] == ""           # no TSS index supplied


def test_centre_offset_decides_region_membership(tmp_path, ruleset):
    """The matched window is judged by its midpoint, not its first base."""
    spacer = clean_spacers(ruleset, 1)[0]
    scan = tmp_path / "scan.tsv"
    scan.write_text(f"NNNN{spacer}\tchr1\t100\tTTCA{spacer}\t+\t3\n")
    for end, zone in ((113, "elsewhere"), (114, "regulatory")):
        hits = collect_hits([(scan, LAYOUT)], NUCLEASE, {"c1": spacer},
                            RegionIndex({"chr1": [(50, end)]}),
                            vector_contigs=set())
        assert hits["c1"][0]["zone"] == zone


def test_hits_from_several_scans_accumulate(tmp_path, ruleset):
    """One candidate, two PAM scans: every hit must land on the same record."""
    spacer = clean_spacers(ruleset, 1)[0]
    regions = RegionIndex({"chr1": [(0, 10_000)]})
    first, second = tmp_path / "a.tsv", tmp_path / "b.tsv"
    first.write_text(f"NNNN{spacer}\tchr1\t100\tTTCA{spacer}\t+\t3\n")
    second.write_text(f"NNNN{spacer}\tchr1\t900\tAAAA{spacer}\t+\t3\n")
    hits = collect_hits([(first, LAYOUT), (second, LAYOUT)], NUCLEASE,
                        {"c1": spacer}, regions, vector_contigs=set())["c1"]
    assert len(hits) == 2
    assert [h["bindable"] for h in hits] == [True, False]


def test_two_candidates_sharing_a_sequence_both_receive_the_hit(tmp_path, ruleset):
    """Indexing hits by sequence used to keep only the last candidate id, so a
    duplicate silently came back with no hits and passed gates it should fail."""
    spacer = clean_spacers(ruleset, 1)[0]
    scan = tmp_path / "scan.tsv"
    scan.write_text(f"NNNN{spacer}\tchr1\t100\tTTCA{spacer}\t+\t0\n")
    hits = collect_hits([(scan, LAYOUT)], NUCLEASE, {"a": spacer, "b": spacer},
                        RegionIndex({"chr1": [(0, 10_000)]}), vector_contigs=set())
    assert sorted(hits) == ["a", "b"]
    assert len(hits["a"]) == len(hits["b"]) == 1
    assert gates(spacer, hits["a"], ruleset) and gates(spacer, hits["b"], ruleset)
