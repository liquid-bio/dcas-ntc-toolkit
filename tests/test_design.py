"""Generation, library distance, and final selection."""
import pytest
from conftest import MINIMAL_CONFIG, clean_spacers, needs_rnafold

from ntcdesign import config as cfg
from ntcdesign.constraints import hamming
from ntcdesign.design import (LibraryDistance, gc_counts, generate, rank_score,
                              select)

WEIGHTS = dict(genome_hits=3, hits_bindable_pam=5, hits_regulatory=2,
               hits_within_mismatch=2, min_total_mismatch=4,
               mismatch_reference=7, junction_ddg=2)


def test_gc_counts_respects_the_configured_range():
    assert gc_counts(23, 52.0, 65.3) == (12, 13, 14, 15)
    assert gc_counts(20, 40.0, 60.0) == (8, 9, 10, 11, 12)


# ---- library distance -------------------------------------------------------
def test_library_distance_rejects_and_accepts_at_the_boundary():
    library = ["ACGTACGTACGTACGTACGTACG"]
    index = LibraryDistance(library, min_distance=6)
    assert index.too_close(library[0])

    def mutate(seq, positions):
        out = list(seq)
        for i in positions:
            out[i] = "T" if out[i] != "T" else "A"
        return "".join(out)

    assert index.too_close(mutate(library[0], range(5)))        # distance 5
    assert not index.too_close(mutate(library[0], range(6)))    # distance 6


def test_library_index_is_exact_when_mismatches_are_spread_out():
    """The pigeonhole case a too-coarse block index would miss.

    Five mismatches placed one per block still leave one block matching
    exactly, so the pair must be found. Indexing with fewer blocks than the
    minimum distance would silently let this candidate through.
    """
    library = ["ACGTACGTACGTACGTACGTACG"]
    index = LibraryDistance(library, min_distance=6)
    assert len(index.bounds[23]) == 6

    out = list(library[0])
    for start, _ in index.bounds[23][:5]:
        out[start] = "T" if out[start] != "T" else "A"
    candidate = "".join(out)

    assert hamming(candidate, library[0]) == 5
    assert index.too_close(candidate)


def test_library_distance_only_compares_within_a_length():
    """Hamming is undefined across lengths, and a different-length readout is
    already distinguishable."""
    index = LibraryDistance(["ACGTACGTACGTACGTACGTACG"], min_distance=6)
    assert index.too_close("ACGTACGTACGTACGTACGTACG")
    assert not index.too_close("ACGTACGTACGTACGTACGT")       # 20 nt
    assert index.nearest("ACGTACGTACGTACGTACGT") == ""


def test_empty_library_never_rejects(ruleset):
    index = LibraryDistance([], min_distance=6)
    assert not index.too_close(clean_spacers(ruleset, 1)[0])
    assert len(index) == 0


# ---- generation -------------------------------------------------------------
@needs_rnafold
def test_generate_is_deterministic_and_clean(ruleset):
    first, _ = generate(ruleset, n_target=60, seed=3, min_mutual=8,
                        ddg_min=-2.0, log=lambda *a: None)
    second, _ = generate(ruleset, n_target=60, seed=3, min_mutual=8,
                         ddg_min=-2.0, log=lambda *a: None)
    assert [r["spacer"] for r in first] == [r["spacer"] for r in second]
    assert first
    for row in first:
        assert ruleset.violations(row["spacer"]) == []
        assert row["worst_junction_ddg"] > -2.0


@needs_rnafold
def test_generate_respects_mutual_distance(ruleset):
    rows, _ = generate(ruleset, n_target=60, seed=3, min_mutual=8,
                       ddg_min=-2.0, log=lambda *a: None)
    spacers = [r["spacer"] for r in rows]
    assert min(hamming(a, b) for i, a in enumerate(spacers)
               for b in spacers[i + 1:]) >= 8


@needs_rnafold
def test_generate_honours_the_library(ruleset):
    rows, _ = generate(ruleset, n_target=40, seed=5, min_mutual=8,
                       ddg_min=-2.0, log=lambda *a: None)
    library = LibraryDistance([r["spacer"] for r in rows[:10]], min_distance=6)
    again, stats = generate(ruleset, n_target=40, seed=5, library=library,
                            min_mutual=8, ddg_min=-2.0, log=lambda *a: None)
    assert {r["spacer"] for r in again}.isdisjoint({r["spacer"] for r in rows[:10]})
    assert stats["reasons"].get("near_library", 0) > 0


def test_generate_spreads_over_several_lengths():
    """No RNAfold needed: the minimal config has no junctions to fold."""
    ruleset = cfg.load(MINIMAL_CONFIG).ruleset()
    rows, _ = generate(ruleset, n_target=50, seed=11, min_mutual=4,
                       ddg_min=-2.0, lengths=[20, 23], log=lambda *a: None)
    lengths = {r["length"] for r in rows}
    assert lengths == {20, 23}
    for row in rows:
        assert len(row["spacer"]) == row["length"]


# ---- selection --------------------------------------------------------------
def row(name, gc, hits=0, bindable=0, regulatory=0, within=0, mismatch=7,
        ddg=-0.5):
    return dict(candidate_id=name, spacer=name, gc_percent=gc, fail_reasons="",
                n_genome_hits=hits, n_hits_bindable_pam=bindable,
                n_hits_regulatory=regulatory, n_hits_within_mismatch=within,
                min_total_mismatch=mismatch, worst_junction_ddg=ddg)


def test_rank_score_rewards_a_clean_candidate():
    best = rank_score(row("a", "60.9"), WEIGHTS)
    worse = rank_score(row("b", "60.9", hits=2, bindable=1, mismatch=4), WEIGHTS)
    assert best == 0.0 and best < worse


def test_failed_candidates_are_never_selected():
    rows = [row(f"c{i}", "60.9") for i in range(5)]
    rows[0]["fail_reasons"] = "within_2mm x1"
    out = select(rows, n_final=4, gc_quota={"60.9": 4}, weights=WEIGHTS,
                 log=lambda *a: None)
    assert "c0" not in {r["candidate_id"] for r in out}


def test_zero_hit_candidates_are_preferred_when_supply_allows():
    rows = [row(f"z{i}", "60.9") for i in range(3)] + \
           [row(f"h{i}", "60.9", hits=1) for i in range(3)]
    out = select(rows, n_final=3, gc_quota={"60.9": 3}, weights=WEIGHTS,
                 require_zero_hits=True, log=lambda *a: None)
    assert {r["candidate_id"] for r in out} == {"z0", "z1", "z2"}


def test_gc_shortfall_is_redistributed():
    rows = ([row(f"a{i}", "52.2") for i in range(2)] +
            [row(f"b{i}", "60.9") for i in range(10)])
    out = select(rows, n_final=6, gc_quota={"52.2": 3, "60.9": 3},
                 weights=WEIGHTS, log=lambda *a: None)
    counts = {}
    for r in out:
        counts[r["gc_percent"]] = counts.get(r["gc_percent"], 0) + 1
    assert counts == {"52.2": 2, "60.9": 4} and len(out) == 6


def test_selection_is_ordered_and_identified():
    rows = [row(f"c{i}", "60.9") for i in range(4)]
    out = select(rows, n_final=4, gc_quota={"60.9": 4}, weights=WEIGHTS,
                 log=lambda *a: None)
    assert [r["control_id"] for r in out] == \
        ["NTC001", "NTC002", "NTC003", "NTC004"]


def test_gc_quota_parses_from_the_config_list_form():
    quota = cfg.load(MINIMAL_CONFIG).gc_quota()
    assert quota == {"45.0": 5, "55.0": 5, "47.8": 5, "52.2": 5}


# ---- regressions ------------------------------------------------------------
def test_gc_bin_labels_are_canonical():
    """`gc: 60` and `gc: 60.0` must mean the same bin.

    The integer form used to match nothing, which dropped that bin's quota and
    let selection fall back to the best-ranked candidates regardless of
    composition -- silently, with a full-size result set.
    """
    rows = ([row(f"a{i}", 52.2, mismatch=7) for i in range(10)] +
            [row(f"b{i}", 60.0, mismatch=6) for i in range(10)])
    for label in ("60", "60.0", 60, 60.0):
        out = select(rows, n_final=4, gc_quota={"52.2": 2, label: 2},
                     weights=WEIGHTS, log=lambda *a: None)
        counts = {}
        for r in out:
            counts[str(r["gc_percent"])] = counts.get(str(r["gc_percent"]), 0) + 1
        assert counts == {"52.2": 2, "60.0": 2}, label


def test_a_gc_bin_with_no_candidates_is_reported(capsys):
    messages = []
    rows = [row(f"a{i}", 52.2) for i in range(5)]
    select(rows, n_final=3, gc_quota={"52.2": 2, "99.0": 1}, weights=WEIGHTS,
           log=messages.append)
    assert any("no candidate sits in GC bin" in m and "99.0" in m
               for m in messages), messages


def test_config_gc_quota_canonicalises_integer_entries():
    from ntcdesign.config import Config
    quota = Config({"select": {"gc_quota": [{"gc": 60, "n": 5},
                                            {"gc": 52.2, "n": 3}]}}).gc_quota()
    assert quota == {"60.0": 5, "52.2": 3}


def test_mismatch_term_is_a_bounded_penalty():
    """A candidate with no regulatory hit at all carries the sentinel 99.

    Unclamped, (7 - 99) * 4 = -368 would outweigh every other term by two
    orders of magnitude and decide the ranking on its own.
    """
    no_hit = rank_score(row("a", 60.9, mismatch=99), WEIGHTS)
    far = rank_score(row("b", 60.9, mismatch=10), WEIGHTS)
    at_reference = rank_score(row("c", 60.9, mismatch=7), WEIGHTS)
    close = rank_score(row("d", 60.9, mismatch=4), WEIGHTS)

    assert no_hit == far == at_reference == 0.0      # all simply far enough
    assert close == 12.0                             # (7 - 4) * 4
    assert min(no_hit, far, at_reference, close) >= 0.0

    # a real penalty must still outrank "far enough"
    with_a_hit = rank_score(row("e", 60.9, hits=1, mismatch=99), WEIGHTS)
    assert with_a_hit > no_hit


def test_clamping_does_not_change_scores_within_the_reference_range():
    """Every candidate in the validated run sat at 2-7 mismatches."""
    for mismatch in range(2, 8):
        expected = (7 - mismatch) * WEIGHTS["min_total_mismatch"]
        assert rank_score(row("x", 60.9, mismatch=mismatch), WEIGHTS) == expected


@needs_rnafold
def test_running_out_of_tries_is_reported():
    """Asking for more than the rules can supply must not pass silently."""
    import ntcdesign.config as _cfg
    from conftest import CONFIG as _C
    ruleset = _cfg.load(_C).ruleset()
    messages = []
    rows, stats = generate(ruleset, n_target=500, seed=1, min_mutual=8,
                           ddg_min=-2.0, max_tries=200, log=messages.append)
    assert stats["tries"] == 200
    assert len(rows) < 500
    assert any("max_tries" in m for m in messages), messages
    assert any("target of 500" in m for m in messages), messages


@needs_rnafold
def test_length_override_reaches_the_rules_too(tmp_path):
    """--length used to change only what was generated, not what was accepted,
    so every spacer was rejected for having the wrong length."""
    import ntcdesign.config as _cfg
    from conftest import CONFIG as _C
    config = _cfg.load(_C)
    assert config.spacer_lengths == [23]
    ruleset = config.ruleset(spacer_lengths=[20, 21])
    assert ruleset.spacer_lengths == frozenset({20, 21})
    rows, _ = generate(ruleset, n_target=30, seed=2, min_mutual=6,
                       ddg_min=-2.0, lengths=[20, 21], log=lambda *a: None)
    assert rows
    assert {r["length"] for r in rows} == {20, 21}


def test_an_impossible_gc_range_says_so():
    import ntcdesign.config as _cfg
    from conftest import CONFIG as _C
    import os, tempfile, yaml
    with open(_C) as fh:
        data = yaml.safe_load(fh)
    data["rules"]["gc"] = [99.0, 99.5]
    path = os.path.join(tempfile.mkdtemp(), "c.yaml")
    with open(path, "w") as fh:
        yaml.safe_dump(data, fh)
    ruleset = _cfg.load(path).ruleset()
    with pytest.raises(SystemExit, match="no GC count"):
        generate(ruleset, n_target=5, seed=1, log=lambda *a: None)


def test_a_length_no_gc_bin_can_reach_is_reported():
    """Achievable GC values depend on length: 45.0% exists at 20 nt, not at 23.
    A bin list written for one length silently excludes the others."""
    rows = ([row(f"a{i}", 45.0) for i in range(5)] +
            [row(f"b{i}", 47.8) for i in range(5)])
    for r in rows[:5]:
        r["spacer"] = "A" * 20
    for r in rows[5:]:
        r["spacer"] = "A" * 23
    messages = []
    out = select(rows, n_final=3, gc_quota={"45.0": 3}, weights=WEIGHTS,
                 log=messages.append)
    assert {len(r["spacer"]) for r in out} == {20}
    assert any("length 23 nt" in m for m in messages), messages


def test_a_quota_larger_than_n_final_is_scaled_not_overshot():
    """Returning more controls than were asked for is never right, and
    truncating the GC-ordered result would drop the high end wholesale."""
    rows = ([row(f"a{i}", 45.0) for i in range(10)] +
            [row(f"b{i}", 55.0) for i in range(10)])
    messages = []
    out = select(rows, n_final=6, gc_quota={"45.0": 10, "55.0": 10},
                 weights=WEIGHTS, log=messages.append)
    assert len(out) == 6
    counts = {}
    for r in out:
        counts[r["gc_percent"]] = counts.get(r["gc_percent"], 0) + 1
    assert counts == {45.0: 3, 55.0: 3}, counts
    assert any("scaling the bins down" in m for m in messages)


def test_an_exact_quota_is_untouched():
    """The validated run's quota summed to n_final; that path must not move."""
    rows = ([row(f"a{i}", 45.0) for i in range(10)] +
            [row(f"b{i}", 55.0) for i in range(10)])
    messages = []
    out = select(rows, n_final=6, gc_quota={"45.0": 2, "55.0": 4},
                 weights=WEIGHTS, log=messages.append)
    counts = {}
    for r in out:
        counts[r["gc_percent"]] = counts.get(r["gc_percent"], 0) + 1
    assert counts == {45.0: 2, 55.0: 4}
    assert not any("scaling" in m for m in messages)


def test_library_nearest_is_exact_below_the_threshold():
    """Checked against brute force on randomised input.

    The index only has to be right where the number changes a verdict. Above
    the threshold it reports a bound, because resolving an exact distance that
    decides nothing cost more than the rest of the screen put together.
    """
    import random
    rng = random.Random(7)
    library = ["".join(rng.choice("ACGT") for _ in range(23)) for _ in range(400)]
    index = LibraryDistance(library, min_distance=6)

    for _ in range(1500):
        if rng.random() < 0.5:                     # a near neighbour
            spacer = list(rng.choice(library))
            for i in rng.sample(range(23), rng.randint(0, 8)):
                spacer[i] = rng.choice("ACGT")
            spacer = "".join(spacer)
        else:
            spacer = "".join(rng.choice("ACGT") for _ in range(23))

        truth = min(hamming(spacer, o) for o in library)
        got = index.nearest(spacer)
        if truth < 6:
            assert got == truth, (spacer, got, truth)
        else:
            assert got == ">=6", (spacer, got, truth)


def test_library_nearest_on_an_unseen_length_is_blank():
    index = LibraryDistance(["ACGTACGTACGTACGTACGTACG"], min_distance=6)
    assert index.nearest("ACGTACGTACGTACGTACGT") == ""
