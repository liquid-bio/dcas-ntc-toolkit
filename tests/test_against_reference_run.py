"""Optional: check the code still reproduces a real, private design run.

The run this package was extracted from cannot ship its data -- the candidate
and control sequences are unpublished, and the library they were designed
against is not ours to distribute. The checks themselves are useful, so they
live here and skip unless pointed at the data:

    NTC_REFERENCE_RUN=/path/to/run pytest tests/test_against_reference_run.py

The directory is expected to contain

    designed_phase1.csv        cand_id, ntc23, gc_pct, worst_junction_ddg, ...
    targeting_spacers_23nt.txt one library spacer per line
    final/index.tsv            cand_id and spacer, one per line
    final/phase2.csv           cand_id, ntc23, min_total_mm, n_le6
    final/scan_NNNN.tsv        PAM-agnostic Cas-OFFinder output
    final/search_regions.txt   chrom:start-end per line
    final/expected_final.csv   ntc_id, cand_id, ntc23, rank_score, ...

When this last ran against the original dataset it reproduced it exactly:
3,113 phase 1 spacers in the same order with identical GC and folding values,
and the same 100 selected controls with the same identifiers and scores.
"""
import csv
import os
from pathlib import Path

import pytest
from conftest import CONFIG, needs_rnafold

from ntc import config as cfg
from ntc.cli import main
from ntc.design import LibraryDistance, generate

RUN = os.environ.get("NTC_REFERENCE_RUN")

pytestmark = pytest.mark.skipif(
    not RUN, reason="set NTC_REFERENCE_RUN to the private reference run")


def path(*parts):
    return Path(RUN).joinpath(*parts)


def read(p):
    with open(p) as fh:
        return list(csv.DictReader(fh))


@needs_rnafold
def test_phase1_is_reproduced_exactly():
    c = cfg.load(CONFIG)
    rs = c.ruleset()
    library = LibraryDistance(
        [l.strip() for l in open(path("targeting_spacers_23nt.txt")) if l.strip()],
        rs.spacer_length, c["distance.min_to_library"])

    rows, _ = generate(rs, n_target=c["design.n_candidates"],
                       seed=c["design.random_seed"], library=library,
                       min_mutual=c["distance.min_mutual"],
                       ddg_min=c["rules.junction_ddg_min"], log=lambda *x: None)

    want = read(path("designed_phase1.csv"))
    assert [r["spacer"] for r in rows] == [r["ntc23"] for r in want]
    for got, exp in zip(rows, want):
        assert got["gc_pct"] == float(exp["gc_pct"])
        assert got["worst_junction_ddg"] == float(exp["worst_junction_ddg"])


def normalise_seed_scores(src, dst):
    """The reference run called these columns n_le6 and n_seed0."""
    rows = read(src)
    with open(dst, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cand_id", "spacer", "min_total_mm", "n_le_max"])
        for r in rows:
            w.writerow([r["cand_id"], r.get("spacer") or r["ntc23"],
                        r["min_total_mm"], r.get("n_le_max") or r["n_le6"]])
    return dst


def test_selection_is_reproduced_exactly(tmp_path):
    out = tmp_path / "final.csv"
    seed_scores = normalise_seed_scores(path("final", "phase2.csv"),
                                        tmp_path / "phase2.csv")
    main(["-c", str(CONFIG), "design", "finalize",
          "--candidates", str(path("designed_phase1.csv")),
          "--seed-scores", str(seed_scores),
          "--index", str(path("final", "index.tsv")),
          "--scan", str(path("final", "scan_NNNN.tsv")),
          "--regions", str(path("final", "search_regions.txt")),
          "-o", str(out)])

    got, want = read(out), read(path("final", "expected_final.csv"))
    assert len(got) == len(want)
    assert [r["spacer"] for r in got] == [r["ntc23"] for r in want]
    assert [r["ntc_id"] for r in got] == [r["ntc_id"] for r in want]
    assert [float(r["rank_score"]) for r in got] == \
           [float(r["rank_score"]) for r in want]
