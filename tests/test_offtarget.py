"""Unit tests for the off-target layer.

The 3'-PAM path has no counterpart in the original pipeline, which was Cas12a
only, so it has no published output to check against. These tests are the only
guard on it.
"""
from ntc.offtarget import (Architecture, is_compatible, pam_matcher,
                           score_seed_scan)

CAS12A = Architecture(spacer_length=23, pam_length=4, pam_side="5prime",
                      seed_length=10)
CAS9 = Architecture(spacer_length=20, pam_length=3, pam_side="3prime",
                    seed_length=12)

SPACER12A = "ACGTACGTACTTTTGGGGCCCAA"[:23]
SPACER9 = "ACGTACGTACGTACGTACGT"


def test_cas12a_layout():
    assert CAS12A.pattern("TTTV") == "TTTV" + "N" * 23
    assert CAS12A.full_query(SPACER12A) == "NNNN" + SPACER12A
    assert CAS12A.seed_of(SPACER12A) == SPACER12A[:10]
    assert CAS12A.seed_query(SPACER12A[:10]) == "NNNN" + SPACER12A[:10] + "N" * 13
    pam, proto = CAS12A.split_hit("TTTA" + SPACER12A)
    assert (pam, proto) == ("TTTA", SPACER12A)
    assert CAS12A.split_seed(proto) == (SPACER12A[:10], SPACER12A[10:])
    assert CAS12A.centre_offset() == 13


def test_cas9_layout():
    """PAM and seed both move to the 3' end; nothing else changes."""
    assert CAS9.pattern("NGG") == "N" * 20 + "NGG"
    assert CAS9.full_query(SPACER9) == SPACER9 + "NNN"
    assert CAS9.seed_of(SPACER9) == SPACER9[-12:]
    assert CAS9.seed_query(SPACER9[-12:]) == "N" * 8 + SPACER9[-12:] + "NNN"
    pam, proto = CAS9.split_hit(SPACER9 + "AGG")
    assert (pam, proto) == ("AGG", SPACER9)
    assert CAS9.split_seed(proto) == (SPACER9[-12:], SPACER9[:-12])


def test_pam_compatibility():
    m = pam_matcher(["TTYN", "VTTV", "TRTV"])
    assert is_compatible("TTCA", m)          # TTYN
    assert is_compatible("ATTC", m)          # VTTV
    assert is_compatible("TATC", m)          # TRTV
    assert not is_compatible("AAAA", m)
    assert not is_compatible("GGGG", m)


def write_hits(path, rows):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_seed_scan_recomputes_full_length_mismatches(tmp_path):
    """The scan constrains the seed only, so the distal mismatches it ignored
    have to be counted back in when scoring."""
    spacer = "ACGTACGTACGGGGCCCCAAATT"
    cands = {"c1": spacer}
    query = CAS12A.seed_query(CAS12A.seed_of(spacer))

    perfect = "TTCA" + spacer
    distal3 = "TTCA" + spacer[:10] + "TTT" + spacer[13:]     # 3 distal mismatches
    f = tmp_path / "out.tsv"
    write_hits(f, [
        (query, "chr1:1001-2000", 10, perfect, "+", 0),
        (query, "chr1:1001-2000", 50, distal3, "+", 0),
    ])

    got = score_seed_scan([f], CAS12A, cands, windowed=True, max_total_mm=6)["c1"]
    assert got["min_total_mm"] == 0          # the perfect hit
    assert got["n_le_max"] == 2              # both are within 6
    assert got["n_seed_exact"] == 2          # neither had a seed mismatch
    assert got["min_hit_locus"] == "chr1:1010"   # window offset applied


def test_seed_scan_window_offset_is_skipped_for_whole_contigs(tmp_path):
    spacer = "ACGTACGTACGGGGCCCCAAATT"
    query = CAS12A.seed_query(CAS12A.seed_of(spacer))
    f = tmp_path / "out.tsv"
    write_hits(f, [(query, "chr1", 500, "TTCA" + spacer, "+", 0)])
    got = score_seed_scan([f], CAS12A, {"c1": spacer}, windowed=False)["c1"]
    assert got["min_hit_locus"] == "chr1:500"


def test_candidates_sharing_a_seed_both_get_the_hit(tmp_path):
    a = "ACGTACGTACGGGGCCCCAAATT"
    b = "ACGTACGTACTTTTGGGGCCCAA"          # same first 10 nt, different distal
    assert CAS12A.seed_of(a) == CAS12A.seed_of(b)
    query = CAS12A.seed_query(CAS12A.seed_of(a))
    f = tmp_path / "out.tsv"
    write_hits(f, [(query, "chr1:1-1000", 0, "TTCA" + a, "+", 0)])
    got = score_seed_scan([f], CAS12A, {"a": a, "b": b}, windowed=True)
    assert got["a"]["min_total_mm"] == 0
    assert got["b"]["min_total_mm"] == sum(x != y for x, y in zip(a[10:], b[10:]))
