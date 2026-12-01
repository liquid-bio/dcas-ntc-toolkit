"""Screening spacers that already exist.

Needs RNAfold, because the junction folding energy is part of the verdict.
"""
import csv

from conftest import CONFIG, clean_spacers, needs_rnafold

from ntc.cli import main
from ntc.screen import read_spacers, screen

pytestmark = needs_rnafold

CLEAN = "CAGCGATCCCATCTAAGGGATTC"
BAD_RE = "CAGGTCTCCCATCTAAGGGATTC"          # BsaI site
JUNCTION_ONLY = "TTACAGGTTCCCGCGAGCCTGCC"   # clean alone, fails at N23_DR2


def entries(*pairs):
    return [dict(id=i, spacer=s, position=p) for i, s, p in pairs]


def test_verdicts_and_reasons(config, ruleset):
    rows = screen(entries(("ok", CLEAN, None), ("bad", BAD_RE, None)),
                  ruleset, log=lambda *x: None)
    by_id = {r["id"]: r for r in rows}
    assert by_id["ok"]["sequence_verdict"] == "PASS"
    assert by_id["ok"]["sequence_reasons"] == ""
    assert by_id["bad"]["sequence_verdict"] == "FAIL"
    assert "RE" in by_id["bad"]["sequence_reasons"]


def test_position_limits_which_junctions_are_checked(config, ruleset):
    """The same spacer passes at one array position and fails at the other."""
    pos_map = config["architecture.positions"]
    rows = screen(entries(("p1", JUNCTION_ONLY, "1"), ("p2", JUNCTION_ONLY, "2")),
                  ruleset, position_map=pos_map, log=lambda *x: None)
    by_id = {r["id"]: r for r in rows}
    assert by_id["p1"]["sequence_verdict"] == "FAIL"
    assert "J_repeat:N23_DR2" in by_id["p1"]["sequence_reasons"]
    assert by_id["p2"]["sequence_verdict"] == "PASS"


def test_without_a_position_every_junction_is_checked(config, ruleset):
    rows = screen(entries(("x", JUNCTION_ONLY, None)), ruleset,
                  position_map=config["architecture.positions"],
                  log=lambda *x: None)
    assert rows[0]["sequence_verdict"] == "FAIL"


def test_folding_energy_is_reported_and_gated(config, ruleset):
    spacers = clean_spacers(ruleset, 30, seed=13)
    rows = screen([dict(id=f"s{i}", spacer=s, position=None)
                   for i, s in enumerate(spacers)], ruleset,
                  ddg_min=config["rules.junction_ddg_min"], log=lambda *x: None)
    assert all(isinstance(r["worst_junction_ddg"], float) for r in rows)
    assert all(r["worst_junction_ddg"] <= 0 for r in rows)
    for r in rows:
        if "ddG" in r["sequence_reasons"]:
            assert r["worst_junction_ddg"] <= config["rules.junction_ddg_min"]


def test_mutual_distance_is_reported(config, ruleset):
    rows = screen(entries(("a", CLEAN, None), ("b", BAD_RE, None)), ruleset,
                  min_mutual=8, log=lambda *x: None)
    assert rows[0]["d_mutual"] == rows[1]["d_mutual"] > 0


def test_cli_writes_a_report(tmp_path):
    src = tmp_path / "spacers.csv"
    src.write_text("id,spacer,position\nok,%s,1\nbad,%s,1\n" % (CLEAN, BAD_RE))
    out = tmp_path / "report.csv"
    main(["-c", str(CONFIG), "screen", str(src), "-o", str(out)])
    rows = list(csv.DictReader(open(out)))
    assert len(rows) == 2
    assert {"id", "spacer", "gc_pct", "worst_junction_ddg",
            "sequence_verdict", "sequence_reasons"} <= set(rows[0])
    assert {r["id"]: r["sequence_verdict"] for r in rows} == \
        {"ok": "PASS", "bad": "FAIL"}


def test_bare_sequence_list_is_accepted(tmp_path):
    p = tmp_path / "plain.txt"
    p.write_text(f"{CLEAN}\n{BAD_RE}\n")
    got = read_spacers(p)
    assert [e["spacer"] for e in got] == [CLEAN, BAD_RE]
    assert all(e["position"] is None for e in got)


def test_tsv_and_csv_are_both_accepted(tmp_path):
    for name, delim in (("x.csv", ","), ("x.tsv", "\t")):
        p = tmp_path / name
        p.write_text(delim.join(["id", "spacer"]) + "\n"
                     + delim.join(["a", CLEAN]) + "\n")
        assert read_spacers(p)[0]["spacer"] == CLEAN
