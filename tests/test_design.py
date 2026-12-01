"""Generation, library distance, and final selection."""
from conftest import clean_spacers, needs_rnafold

from ntc.constraints import hamming
from ntc.design import LibraryDistance, gc_counts, generate, rank_score, select

WEIGHTS = dict(genome_hits=3, hits_compat=5, hits_in_region=2,
               region_n_le_max=2, region_min_total_mm=4,
               region_mm_reference=7, junction_ddg=2)


def test_gc_counts_respects_the_configured_range():
    assert gc_counts(23, 52.0, 65.3) == (12, 13, 14, 15)
    assert gc_counts(20, 40.0, 60.0) == (8, 9, 10, 11, 12)


# ---- library distance -------------------------------------------------------
def test_library_distance_rejects_and_accepts_at_the_boundary():
    lib = ["ACGTACGTACGTACGTACGTACG"]
    d = LibraryDistance(lib, 23, min_distance=6)
    assert d.too_close(lib[0])                       # distance 0

    def mutate(s, positions):
        out = list(s)
        for i in positions:
            out[i] = "T" if out[i] != "T" else "A"
        return "".join(out)

    assert d.too_close(mutate(lib[0], range(5)))     # distance 5 -> too close
    assert not d.too_close(mutate(lib[0], range(6)))  # distance 6 -> accepted


def test_library_index_is_exact_when_mismatches_are_spread_out():
    """The pigeonhole case that a too-coarse block index would miss.

    Five mismatches placed one per block still leave one block matching
    exactly, so the pair must be found. Indexing with fewer blocks than the
    minimum distance would silently let this candidate through.
    """
    lib = ["ACGTACGTACGTACGTACGTACG"]
    d = LibraryDistance(lib, 23, min_distance=6)
    assert len(d.bounds) == 6

    one_per_block = [a for a, b in d.bounds[:5]]     # first base of 5 blocks
    out = list(lib[0])
    for i in one_per_block:
        out[i] = "T" if out[i] != "T" else "A"
    candidate = "".join(out)

    assert hamming(candidate, lib[0]) == 5
    assert d.too_close(candidate)


def test_library_distance_is_skipped_when_no_library_given(ruleset):
    s = clean_spacers(ruleset, 1)[0]
    d = LibraryDistance([], 23, min_distance=6)
    assert not d.too_close(s)


# ---- generation -------------------------------------------------------------
@needs_rnafold
def test_generate_is_deterministic_and_clean(ruleset):
    a, _ = generate(ruleset, n_target=60, seed=3, min_mutual=8, ddg_min=-2.0,
                    log=lambda *x: None)
    b, _ = generate(ruleset, n_target=60, seed=3, min_mutual=8, ddg_min=-2.0,
                    log=lambda *x: None)
    assert [r["spacer"] for r in a] == [r["spacer"] for r in b]
    assert a, "generation produced nothing"
    for r in a:
        assert ruleset.check(r["spacer"]) == []
        assert r["worst_junction_ddg"] > -2.0


@needs_rnafold
def test_generate_respects_mutual_distance(ruleset):
    rows, _ = generate(ruleset, n_target=60, seed=3, min_mutual=8, ddg_min=-2.0,
                       log=lambda *x: None)
    seqs = [r["spacer"] for r in rows]
    worst = min(hamming(a, b) for i, a in enumerate(seqs) for b in seqs[i + 1:])
    assert worst >= 8


@needs_rnafold
def test_generate_honours_the_library(ruleset):
    rows, _ = generate(ruleset, n_target=40, seed=5, min_mutual=8, ddg_min=-2.0,
                       log=lambda *x: None)
    library = LibraryDistance([r["spacer"] for r in rows[:10]], 23, 6)
    rows2, stats = generate(ruleset, n_target=40, seed=5, library=library,
                            min_mutual=8, ddg_min=-2.0, log=lambda *x: None)
    produced = {r["spacer"] for r in rows2}
    assert produced.isdisjoint({r["spacer"] for r in rows[:10]})
    assert stats["reasons"].get("near_library", 0) > 0


# ---- selection --------------------------------------------------------------
def row(cand, gc, hits=0, compat=0, in_region=0, n_le=0, mm=7, ddg=-0.5):
    return dict(cand_id=cand, spacer=cand, gc_pct=gc, fail_reasons="",
                genome_hits=hits, hits_compat=compat, hits_in_region=in_region,
                region_n_le_max=n_le, region_min_total_mm=mm,
                worst_junction_ddg=ddg)


def test_rank_score_rewards_a_clean_candidate():
    best = rank_score(row("a", "60.9"), WEIGHTS)
    worse = rank_score(row("b", "60.9", hits=2, compat=1, mm=4), WEIGHTS)
    assert best < worse
    assert best == 0.0


def test_failed_candidates_are_never_selected():
    rows = [row(f"c{i}", "60.9") for i in range(5)]
    rows[0]["fail_reasons"] = "le2mm x1"
    out = select(rows, n_final=4, gc_quota={"60.9": 4}, weights=WEIGHTS,
                 log=lambda *x: None)
    assert "c0" not in {r["cand_id"] for r in out}


def test_zero_hit_candidates_are_preferred_when_supply_allows():
    rows = [row(f"z{i}", "60.9") for i in range(3)] + \
           [row(f"h{i}", "60.9", hits=1) for i in range(3)]
    out = select(rows, n_final=3, gc_quota={"60.9": 3}, weights=WEIGHTS,
                 require_zero_hits=True, log=lambda *x: None)
    assert {r["cand_id"] for r in out} == {"z0", "z1", "z2"}


def test_gc_shortfall_is_redistributed():
    rows = ([row(f"a{i}", "52.2") for i in range(2)] +
            [row(f"b{i}", "60.9") for i in range(10)])
    out = select(rows, n_final=6, gc_quota={"52.2": 3, "60.9": 3},
                 weights=WEIGHTS, log=lambda *x: None)
    counts = {}
    for r in out:
        counts[r["gc_pct"]] = counts.get(r["gc_pct"], 0) + 1
    assert counts == {"52.2": 2, "60.9": 4}
    assert len(out) == 6


def test_selection_is_ordered_and_identified():
    rows = [row(f"c{i}", "60.9") for i in range(4)]
    out = select(rows, n_final=4, gc_quota={"60.9": 4}, weights=WEIGHTS,
                 log=lambda *x: None)
    assert [r["ntc_id"] for r in out] == ["nNTC001", "nNTC002", "nNTC003", "nNTC004"]
