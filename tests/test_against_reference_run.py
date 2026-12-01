"""Optional: check the code still reproduces a real, private design run.

The run this package was extracted from cannot ship its data -- the candidate
and control sequences are unpublished, and the library they were designed
against is not ours to distribute. The checks themselves are useful, so they
live here and skip unless pointed at the data:

    NTC_REFERENCE_RUN=/path/to/run pytest tests/test_against_reference_run.py

The directory is expected to hold the original run's own file names:

    designed_phase1.csv        cand_id, ntc23, gc_pct, worst_junction_ddg
    targeting_spacers_23nt.txt one library spacer per line
    final/index.tsv            cand_id and spacer per line
    final/phase2.csv           cand_id, ntc23, min_total_mm, n_le6
    final/scan_NNNN.tsv        PAM-agnostic Cas-OFFinder output, whole contigs
    final/search_regions.txt   chrom:start-end per line
    final/expected_final.csv   ntc_id, cand_id, ntc23, rank_score

Those columns predate the current names, so the fixtures are translated here
rather than making the package carry aliases.
"""
import csv
import os
from pathlib import Path

import pytest
from conftest import CONFIG, needs_rnafold

from ntcdesign import config as cfg
from ntcdesign.cli import main
from ntcdesign.design import LibraryDistance, generate

RUN = os.environ.get("NTC_REFERENCE_RUN")

pytestmark = pytest.mark.skipif(
    not RUN, reason="set NTC_REFERENCE_RUN to the private reference run")


def path(*parts):
    return Path(RUN).joinpath(*parts)


def read(source):
    with open(source) as fh:
        return list(csv.DictReader(fh))


def write(destination, columns, rows):
    with open(destination, "w", newline="") as fh:
        writer = csv.writer(fh)
        writer.writerow(columns)
        writer.writerows(rows)
    return destination


@needs_rnafold
def test_phase1_is_reproduced_exactly():
    config = cfg.load(CONFIG)
    ruleset = config.ruleset()
    library = LibraryDistance(
        [l.strip() for l in open(path("targeting_spacers_23nt.txt")) if l.strip()],
        config["distance.min_to_library"])

    rows, _ = generate(ruleset,
                       n_target=config["generate.target_candidates"],
                       seed=config["generate.random_seed"], library=library,
                       min_mutual=config["distance.min_mutual"],
                       ddg_min=config["rules.junction_ddg_min"],
                       log=lambda *a: None)

    expected = read(path("designed_phase1.csv"))
    assert [r["spacer"] for r in rows] == [r["ntc23"] for r in expected]
    for got, want in zip(rows, expected):
        assert got["gc_percent"] == float(want["gc_pct"])
        assert got["worst_junction_ddg"] == float(want["worst_junction_ddg"])


def test_selection_is_reproduced_exactly(tmp_path):
    candidates = write(
        tmp_path / "candidates.csv",
        ["candidate_id", "spacer", "gc_percent", "worst_junction_ddg"],
        [(r["cand_id"], r["ntc23"], r["gc_pct"], r["worst_junction_ddg"])
         for r in read(path("designed_phase1.csv"))])

    seed_scores = write(
        tmp_path / "seed_scores.csv",
        ["candidate_id", "spacer", "min_total_mismatch", "n_hits_within_mismatch"],
        [(r["cand_id"], r["ntc23"], r["min_total_mm"], r["n_le6"])
         for r in read(path("final", "phase2.csv"))])

    manifest = tmp_path / "manifest.tsv"
    manifest.write_text(
        "mode\tpam\tspacer_length\tinput\toutput\n"
        f"full\tNNNN\t23\t-\t{path('final', 'scan_NNNN.tsv')}\n")

    out = tmp_path / "final.csv"
    main(["-c", str(CONFIG), "design", "finalize",
          "--candidates", str(candidates),
          "--seed-scores", str(seed_scores),
          "--index", str(path("final", "index.tsv")),
          "--manifest", str(manifest),
          "--regions", str(path("final", "search_regions.txt")),
          "-o", str(out)])

    got, want = read(out), read(path("final", "expected_final.csv"))
    assert len(got) == len(want)
    assert [r["spacer"] for r in got] == [r["ntc23"] for r in want]
    assert [float(r["rank_score"]) for r in got] == \
           [float(r["rank_score"]) for r in want]
    # identifiers are positional, so the nth control must be the nth row
    assert [r["control_id"][-3:] for r in got] == [r["ntc_id"][-3:] for r in want]
