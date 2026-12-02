"""Screening spacers that already exist."""
import csv

import pytest
from conftest import CONFIG, MINIMAL_CONFIG, clean_spacers, needs_rnafold

from ntcdesign import config as cfg
from ntcdesign.cli import main
from ntcdesign.screen import read_spacers, screen

CLEAN = "CAGCGATCCCATCTAAGGGATTC"
BAD_RE = "CAGGTCTCCCATCTAAGGGATTC"          # BsaI site
JUNCTION_ONLY = "TTACAGGTTCCCGCGAGCCTGCC"   # clean alone, fails at spacer_DR2


def entries(*rows):
    return [dict(id=i, spacer=s, position=p) for i, s, p in rows]


# ---- input formats ----------------------------------------------------------
def test_bare_sequence_list_is_accepted(tmp_path):
    path = tmp_path / "plain.txt"
    path.write_text(f"{CLEAN}\n{BAD_RE}\n")
    got = read_spacers(path)
    assert [e["spacer"] for e in got] == [CLEAN, BAD_RE]
    assert all(e["position"] is None for e in got)


def test_fasta_is_accepted(tmp_path):
    path = tmp_path / "in.fa"
    path.write_text(f">ctrl_1 some description\n{CLEAN[:12]}\n{CLEAN[12:]}\n"
                    f">ctrl_2\n{BAD_RE.lower()}\n")
    got = read_spacers(path)
    assert [e["id"] for e in got] == ["ctrl_1", "ctrl_2"]
    assert [e["spacer"] for e in got] == [CLEAN, BAD_RE]   # wrapped and upcased


@pytest.mark.parametrize("name,delimiter", [("x.csv", ","), ("x.tsv", "\t")])
def test_csv_and_tsv_are_accepted(tmp_path, name, delimiter):
    path = tmp_path / name
    path.write_text(delimiter.join(["id", "spacer"]) + "\n"
                    + delimiter.join(["a", CLEAN]) + "\n")
    assert read_spacers(path)[0]["spacer"] == CLEAN


def test_alternative_column_names_are_found(tmp_path):
    path = tmp_path / "x.csv"
    path.write_text(f"guide_id,protospacer\ng1,{CLEAN}\n")
    got = read_spacers(path)
    assert got[0]["id"] == "g1" and got[0]["spacer"] == CLEAN


def test_a_missing_sequence_column_is_an_error(tmp_path):
    path = tmp_path / "x.csv"
    path.write_text("id,notes\na,hello\n")
    with pytest.raises(SystemExit, match="no sequence column"):
        read_spacers(path)


# ---- verdicts ---------------------------------------------------------------
@needs_rnafold
def test_verdicts_and_reasons(ruleset):
    rows = screen(entries(("ok", CLEAN, None), ("bad", BAD_RE, None)),
                  ruleset, log=lambda *a: None)
    by_id = {r["id"]: r for r in rows}
    assert by_id["ok"]["sequence_verdict"] == "PASS"
    assert by_id["ok"]["sequence_reasons"] == ""
    assert "RE" in by_id["bad"]["sequence_reasons"]


@needs_rnafold
def test_position_limits_which_junctions_are_checked(config, ruleset):
    """The same spacer passes at one array position and fails at the other."""
    rows = screen(entries(("p1", JUNCTION_ONLY, "1"), ("p2", JUNCTION_ONLY, "2")),
                  ruleset, position_map=config["architecture.positions"],
                  log=lambda *a: None)
    by_id = {r["id"]: r for r in rows}
    assert by_id["p1"]["sequence_verdict"] == "FAIL"
    assert "J_repeat:spacer_DR2" in by_id["p1"]["sequence_reasons"]
    assert by_id["p2"]["sequence_verdict"] == "PASS"


@needs_rnafold
def test_folding_energy_is_reported_and_gated(config, ruleset):
    spacers = clean_spacers(ruleset, 30, seed=13)
    rows = screen([dict(id=f"s{i}", spacer=s, position=None)
                   for i, s in enumerate(spacers)], ruleset,
                  ddg_min=config["rules.junction_ddg_min"], log=lambda *a: None)
    assert all(r["worst_junction_ddg"] <= 0 for r in rows)
    for row in rows:
        if "ddG" in row["sequence_reasons"]:
            assert row["worst_junction_ddg"] <= config["rules.junction_ddg_min"]


def test_mixed_lengths_are_screened_in_one_pass():
    """No RNAfold needed: the minimal config has no junctions."""
    ruleset = cfg.load(MINIMAL_CONFIG).ruleset()
    rows = screen(entries(("a", CLEAN, None), ("b", CLEAN[:20], None),
                          ("c", CLEAN[:16], None)), ruleset, log=lambda *a: None)
    by_id = {r["id"]: r for r in rows}
    assert by_id["a"]["length"] == 23 and by_id["a"]["sequence_verdict"] == "PASS"
    assert by_id["b"]["length"] == 20 and by_id["b"]["sequence_verdict"] == "PASS"
    assert by_id["c"]["sequence_reasons"] == "alphabet"      # 16 nt, out of range


def test_mutual_distance_is_within_a_length():
    ruleset = cfg.load(MINIMAL_CONFIG).ruleset()
    rows = screen(entries(("a", CLEAN, None), ("b", BAD_RE, None),
                          ("c", CLEAN[:20], None)), ruleset, log=lambda *a: None)
    by_id = {r["id"]: r for r in rows}
    assert by_id["a"]["mutual_distance"] == by_id["b"]["mutual_distance"] > 0
    assert by_id["c"]["mutual_distance"] == ""      # the only 20-mer


# ---- cli --------------------------------------------------------------------
@needs_rnafold
def test_cli_writes_a_report(tmp_path):
    src = tmp_path / "spacers.csv"
    src.write_text(f"id,spacer,position\nok,{CLEAN},1\nbad,{BAD_RE},1\n")
    out = tmp_path / "report.csv"
    main(["-c", str(CONFIG), "screen", str(src), "-o", str(out)])
    rows = list(csv.DictReader(open(out)))
    assert {"id", "spacer", "length", "gc_percent", "worst_junction_ddg",
            "sequence_verdict", "sequence_reasons"} <= set(rows[0])
    assert {r["id"]: r["sequence_verdict"] for r in rows} == \
        {"ok": "PASS", "bad": "FAIL"}


def test_cli_works_without_rnafold_when_there_are_no_junctions(tmp_path):
    src = tmp_path / "in.fa"
    src.write_text(f">a\n{CLEAN}\n")
    out = tmp_path / "report.csv"
    main(["-c", str(MINIMAL_CONFIG), "screen", str(src), "-o", str(out)])
    rows = list(csv.DictReader(open(out)))
    assert rows[0]["sequence_verdict"] == "PASS"


# ---- regressions ------------------------------------------------------------
def test_fasta_header_without_a_name_does_not_crash(tmp_path):
    path = tmp_path / "x.fa"
    path.write_text(f">\n{CLEAN}\n> \n{BAD_RE}\n")
    got = read_spacers(path)
    assert [e["spacer"] for e in got] == [CLEAN, BAD_RE]
    assert all(e["id"] for e in got)          # some name was invented


def test_empty_sequence_is_rejected_without_dividing_by_zero():
    ruleset = cfg.load(MINIMAL_CONFIG).ruleset()
    rows = screen(entries(("empty", "", None)), ruleset, log=lambda *a: None)
    assert rows[0]["sequence_reasons"] == "alphabet"
    assert rows[0]["gc_percent"] == ""


def test_a_malformed_index_line_is_reported_with_its_line_number(tmp_path):
    from ntcdesign.cli import read_spacer_map
    path = tmp_path / "index.tsv"
    path.write_text(f"c1\t{CLEAN}\nc2\n")
    with pytest.raises(SystemExit, match="index.tsv:2"):
        read_spacer_map(path)


@needs_rnafold
def test_a_blank_position_means_not_stated(config, ruleset):
    """A half-filled position column is ordinary input, not an error."""
    rows = screen(entries(("blank", JUNCTION_ONLY, ""),
                          ("none", JUNCTION_ONLY, None)),
                  ruleset, position_map=config["architecture.positions"],
                  log=lambda *a: None)
    # both fall back to every junction, so both see the DR2 collision
    assert {r["sequence_verdict"] for r in rows} == {"FAIL"}


@needs_rnafold
def test_an_unknown_position_says_which_ones_exist(config, ruleset):
    with pytest.raises(SystemExit, match="architecture.positions"):
        screen(entries(("x", CLEAN, "3")), ruleset,
               position_map=config["architecture.positions"],
               log=lambda *a: None)


@needs_rnafold
def test_cli_accepts_a_half_filled_position_column(tmp_path):
    src = tmp_path / "mixed.csv"
    src.write_text(f"id,spacer,position\na,{CLEAN},1\nb,{CLEAN},\n")
    out = tmp_path / "r.csv"
    main(["-c", str(CONFIG), "screen", str(src), "-o", str(out)])
    rows = list(csv.DictReader(open(out)))
    assert [r["id"] for r in rows] == ["a", "b"]


def test_a_spreadsheet_byte_order_mark_does_not_hide_the_first_column(tmp_path):
    """Excel writes a BOM, which glues itself to the first column name."""
    path = tmp_path / "excel.csv"
    path.write_bytes(("﻿" + f"spacer,note\n{CLEAN},x\n").encode("utf-8"))
    assert [e["spacer"] for e in read_spacers(path)] == [CLEAN]


def test_crlf_line_endings_are_accepted(tmp_path):
    path = tmp_path / "win.csv"
    path.write_bytes(f"id,spacer\r\na,{CLEAN}\r\nb,{BAD_RE}\r\n".encode())
    assert [e["spacer"] for e in read_spacers(path)] == [CLEAN, BAD_RE]


def test_mutual_distance_is_the_closest_other_of_the_same_length():
    from ntcdesign.screen import annotate_mutual_distance
    rows = [dict(spacer="AAAAA"), dict(spacer="AAAAT"), dict(spacer="GGGGG"),
            dict(spacer="AAA")]
    annotate_mutual_distance(rows)
    assert [r["mutual_distance"] for r in rows] == [1, 1, 5, ""]


def test_mutual_distance_on_a_single_spacer_is_blank():
    from ntcdesign.screen import annotate_mutual_distance
    rows = [dict(spacer="ACGTACGTACGTACGTACGTACG")]
    annotate_mutual_distance(rows)
    assert rows[0]["mutual_distance"] == ""
