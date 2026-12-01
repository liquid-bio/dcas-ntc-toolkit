"""The gates encode the activation-specific off-target rule.

A candidate is failed only when a hit is close in sequence, carries a bindable
PAM, and sits inside a regulatory region. Drop any one of the three and it
should survive. These tests pin that down, because it is the whole point of the
tool and the easiest thing to break while refactoring.
"""
from conftest import clean_spacers

from ntc.offtarget import Architecture, apply_gates, collect_hits
from ntc.regions import RegionIndex

ARCH = Architecture(spacer_length=23, pam_length=4, pam_side="5prime",
                    seed_length=10)
BINDABLE = ["TTYN", "VTTV", "TRTV"]


def hit(mm, zone, compat=True, gene="Gene1", off=-200):
    return dict(mm=mm, zone=zone, compat=compat, gene=gene, off=off,
                pam="TTCA", chrom="chr1", pos=1000)


def gates(spacer, hits, ruleset):
    return apply_gates(spacer, hits, ruleset, pam_agnostic_max_mm=2,
                       pam_compat_region_mm=3, fail_on_vector=True)


def test_no_hits_passes(ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    assert gates(spacer, [], ruleset) == []


def test_three_mismatch_hit_fails_only_with_pam_and_region(ruleset):
    spacer = clean_spacers(ruleset, 1)[0]

    # all three conditions -> fail
    assert gates(spacer, [hit(3, "in_region", compat=True)], ruleset)

    # drop the region -> survives
    assert gates(spacer, [hit(3, "outside", compat=True)], ruleset) == []

    # drop the bindable PAM -> survives
    assert gates(spacer, [hit(3, "in_region", compat=False)], ruleset) == []


def test_close_hits_fail_regardless_of_pam_or_region(ruleset):
    """At two mismatches the PAM model is not trusted, so proximity alone wins."""
    spacer = clean_spacers(ruleset, 1)[0]
    for mm in (0, 1, 2):
        for zone in ("in_region", "outside"):
            for compat in (True, False):
                reasons = gates(spacer, [hit(mm, zone, compat)], ruleset)
                assert reasons, (mm, zone, compat)
                assert reasons[0].startswith("le2mm")


def test_vector_hit_fails(ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    reasons = gates(spacer, [hit(3, "vector", compat=False)], ruleset)
    assert any(r.startswith("vector") for r in reasons)


def test_vector_hits_are_not_counted_as_genomic(ruleset):
    """A close hit on the plasmid is reported as a vector hit, not as le2mm."""
    spacer = clean_spacers(ruleset, 1)[0]
    reasons = gates(spacer, [hit(0, "vector")], ruleset)
    assert [r.split()[0] for r in reasons] == ["vector"]


def test_sequence_rules_are_revalidated(ruleset):
    reasons = gates("CAGGTCTCCCATCTAAGGGATTC", [], ruleset)   # BsaI site
    assert reasons == ["seqrule:RE"]


def test_every_failure_is_reported_not_just_the_first(ruleset):
    reasons = gates("CAGGTCTCCCATCTAAGGGATTC",
                    [hit(1, "outside"), hit(3, "in_region")], ruleset)
    kinds = {r.split()[0].split(":")[0] for r in reasons}
    assert kinds == {"le2mm", "3mmPAM_in_region", "seqrule"}


# ---- collect_hits ----------------------------------------------------------
def test_collect_hits_classifies_by_position(tmp_path, ruleset):
    spacer = clean_spacers(ruleset, 1)[0]
    seq2id = {spacer: "c1"}
    # one interval on chr1; the hit centre is start + 13
    regions = RegionIndex({"chr1": [(900, 1100)], "chr2": [(0, 10)]})

    scan = tmp_path / "scan.tsv"
    scan.write_text(
        f"NNNN{spacer}\tchr1\t1000\tTTCA{spacer}\t+\t0\n"      # inside
        f"NNNN{spacer}\tchr2\t5000\tTTCA{spacer}\t+\t3\n"      # outside
        f"NNNN{spacer}\tpUC19\t10\tAAAA{spacer}\t+\t2\n")      # vector

    hits = collect_hits(scan, ARCH, seq2id, regions, bindable=BINDABLE,
                        vector_contigs={"pUC19"})["c1"]
    assert [h["zone"] for h in hits] == ["in_region", "outside", "vector"]
    assert [h["compat"] for h in hits] == [True, True, False]
    assert hits[0]["gene"] == ""      # no TSS index supplied


def test_centre_offset_decides_region_membership(tmp_path, ruleset):
    """The matched window is judged by its midpoint, not its first base."""
    spacer = clean_spacers(ruleset, 1)[0]
    scan = tmp_path / "scan.tsv"
    scan.write_text(f"NNNN{spacer}\tchr1\t100\tTTCA{spacer}\t+\t3\n")

    just_misses = RegionIndex({"chr1": [(50, 113)]})     # centre is 113
    just_covers = RegionIndex({"chr1": [(50, 114)]})
    for index, zone in ((just_misses, "outside"), (just_covers, "in_region")):
        hits = collect_hits(scan, ARCH, {spacer: "c1"}, index,
                            bindable=BINDABLE, vector_contigs=set())
        assert hits["c1"][0]["zone"] == zone
