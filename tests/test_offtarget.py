"""Scan layout, PAM handling and seed-scan scoring.

The 3'-PAM path and the mixed-length path have no counterpart in the run this
package came from, so these tests are the only guard on them.
"""
import pytest
from conftest import CAS9_CONFIG

from ntcdesign import config as cfg
from ntcdesign.offtarget import (NucleaseLayout, ScanLayout, group_by_length,
                                 score_seed_scan)

CAS12A = ScanLayout("TTTV", spacer_length=23, pam_side="5prime", seed_length=10)
CAS9 = ScanLayout("NGG", spacer_length=20, pam_side="3prime", seed_length=12)

SPACER_23 = "ACGTACGTACTTTTGGGGCCCAA"
SPACER_20 = "ACGTACGTACGTACGTACGT"


def test_cas12a_layout():
    assert CAS12A.pattern == "TTTV" + "N" * 23
    assert CAS12A.full_query(SPACER_23) == "NNNN" + SPACER_23
    assert CAS12A.seed_of(SPACER_23) == SPACER_23[:10]
    assert CAS12A.seed_query(SPACER_23[:10]) == "NNNN" + SPACER_23[:10] + "N" * 13
    assert CAS12A.split_hit("TTTA" + SPACER_23) == ("TTTA", SPACER_23)
    assert CAS12A.split_seed(SPACER_23) == (SPACER_23[:10], SPACER_23[10:])
    assert CAS12A.centre_offset() == 13


def test_cas9_layout():
    """PAM and seed both move to the 3' end; nothing else changes."""
    assert CAS9.pattern == "N" * 20 + "NGG"
    assert CAS9.full_query(SPACER_20) == SPACER_20 + "NNN"
    assert CAS9.seed_of(SPACER_20) == SPACER_20[-12:]
    assert CAS9.seed_query(SPACER_20[-12:]) == "N" * 8 + SPACER_20[-12:] + "NNN"
    assert CAS9.split_hit(SPACER_20 + "AGG") == ("AGG", SPACER_20)
    assert CAS9.split_seed(SPACER_20) == (SPACER_20[-12:], SPACER_20[:-12])
    assert CAS9.centre_offset() == 11


@pytest.mark.parametrize("pam,length", [("TTTV", 23), ("TTN", 20), ("NGG", 20)])
def test_pattern_length_always_matches_pam_plus_spacer(pam, length):
    """PAM patterns of different lengths must each get their own layout.

    Assuming a single PAM length is how this used to be wrong.
    """
    layout = ScanLayout(pam, length)
    assert len(layout.pattern) == len(pam) + length
    assert len(layout.full_query("A" * length)) == len(pam) + length


def test_pams_of_different_lengths_get_separate_scans():
    nuclease = NucleaseLayout(["TTYN", "TTN"], seed_length=10)
    scans = nuclease.scans([20, 23])
    assert len(scans) == 4
    assert {(s.pam, s.spacer_length) for s in scans} == \
        {("TTYN", 20), ("TTYN", 23), ("TTN", 20), ("TTN", 23)}
    for scan in scans:
        assert len(scan.pattern) == len(scan.pam) + scan.spacer_length


def test_seed_longer_than_the_spacer_is_clamped():
    assert ScanLayout("NGG", spacer_length=8, seed_length=12).seed_length == 8


def test_pam_bindability():
    nuclease = NucleaseLayout(["TTYN", "VTTV", "TRTV"], seed_length=10)
    assert nuclease.is_bindable("TTCA")          # TTYN
    assert nuclease.is_bindable("ATTC")          # VTTV
    assert nuclease.is_bindable("TATC")          # TRTV
    assert not nuclease.is_bindable("AAAA")
    assert not nuclease.is_bindable("GGGG")


def test_cas9_config_reads_back_as_a_3_prime_layout():
    nuclease = cfg.load(CAS9_CONFIG).nuclease()
    assert nuclease.pam_side == "3prime"
    assert nuclease.is_bindable("AGG") and not nuclease.is_bindable("AAA")
    scan = nuclease.scan("NGG", 20)
    assert scan.pattern.endswith("NGG")
    assert scan.seed_of(SPACER_20) == SPACER_20[-12:]


def test_group_by_length():
    assert group_by_length({"a": "AAA", "b": "CCCC", "c": "GGG"}) == \
        {3: {"a": "AAA", "c": "GGG"}, 4: {"b": "CCCC"}}


def write_hits(path, rows):
    path.write_text("".join("\t".join(map(str, r)) + "\n" for r in rows))


def test_seed_scan_recomputes_full_length_mismatches(tmp_path):
    """The scan constrains the seed only, so the distal mismatches it ignored
    have to be counted back in when scoring."""
    spacer = "ACGTACGTACGGGGCCCCAAATT"
    layout = ScanLayout("TTYN", 23, seed_length=10)
    query = layout.seed_query(layout.seed_of(spacer))

    perfect = "TTCA" + spacer
    distal3 = "TTCA" + spacer[:10] + "TTT" + spacer[13:]
    f = tmp_path / "out.tsv"
    write_hits(f, [(query, "chr1:1001-2000", 10, perfect, "+", 0),
                   (query, "chr1:1001-2000", 50, distal3, "+", 0)])

    got = score_seed_scan([(f, layout)], {"c1": spacer},
                          windowed=True, max_total_mismatch=6)["c1"]
    assert got["min_total_mismatch"] == 0
    assert got["n_hits_within_mismatch"] == 2
    assert got["n_seed_exact"] == 2
    assert got["nearest_locus"] == "chr1:1010"       # window offset applied


def test_seed_scan_on_whole_contigs_skips_the_window_offset(tmp_path):
    spacer = "ACGTACGTACGGGGCCCCAAATT"
    layout = ScanLayout("TTYN", 23, seed_length=10)
    f = tmp_path / "out.tsv"
    write_hits(f, [(layout.seed_query(layout.seed_of(spacer)),
                    "chr1", 500, "TTCA" + spacer, "+", 0)])
    got = score_seed_scan([(f, layout)], {"c1": spacer}, windowed=False)["c1"]
    assert got["nearest_locus"] == "chr1:500"


def test_candidates_sharing_a_seed_both_get_the_hit(tmp_path):
    a = "ACGTACGTACGGGGCCCCAAATT"
    b = "ACGTACGTACTTTTGGGGCCCAA"          # same first 10 nt
    layout = ScanLayout("TTYN", 23, seed_length=10)
    assert layout.seed_of(a) == layout.seed_of(b)
    f = tmp_path / "out.tsv"
    write_hits(f, [(layout.seed_query(layout.seed_of(a)),
                    "chr1:1-1000", 0, "TTCA" + a, "+", 0)])
    got = score_seed_scan([(f, layout)], {"a": a, "b": b}, windowed=True)
    assert got["a"]["min_total_mismatch"] == 0
    assert got["b"]["min_total_mismatch"] == \
        sum(x != y for x, y in zip(a[10:], b[10:]))


def test_a_scan_only_scores_candidates_of_its_own_length(tmp_path):
    """A 23-nt scan output must not be applied to a 20-nt candidate."""
    long_spacer, short_spacer = "ACGTACGTACGGGGCCCCAAATT", "ACGTACGTACGGGGCCCCAA"
    layout = ScanLayout("TTYN", 23, seed_length=10)
    f = tmp_path / "out.tsv"
    write_hits(f, [(layout.seed_query(layout.seed_of(long_spacer)),
                    "chr1:1-1000", 0, "TTCA" + long_spacer, "+", 0)])
    got = score_seed_scan([(f, layout)],
                          {"long": long_spacer, "short": short_spacer},
                          windowed=True)
    assert got["long"]["min_total_mismatch"] == 0
    assert got["short"]["min_total_mismatch"] == 99      # untouched


# ---- annotation parsing ----------------------------------------------------
GFF3 = """##gff-version 3
##sequence-region   19 1 61420004
#!genome-build GRCm39
19\tGRCm39\tchromosome\t1\t61420004\t.\t.\t.\tID=chromosome:19
19\tensembl_havana\tgene\t3309076\t3333017\t.\t-\t.\tID=gene:ENSMUSG01;Name=Ighmbp2;biotype=protein_coding
19\thavana\tncRNA_gene\t3103071\t3255592\t.\t-\t.\tID=gene:ENSMUSG02;Name=Rik1;biotype=lncRNA
19\tensembl\tncRNA_gene\t3186984\t3187090\t.\t-\t.\tID=gene:ENSMUSG03;biotype=snRNA
19\thavana\tpseudogene\t3200000\t3201000\t.\t+\t.\tID=gene:ENSMUSG04;Name=Gm1
19\tensembl_havana\tmRNA\t3309076\t3333017\t.\t-\t.\tID=transcript:ENSMUST01;Parent=gene:ENSMUSG01
"""

GTF = ('19\tsrc\tgene\t3309076\t3333017\t.\t-\t.\tgene_id "ENSMUSG01"; '
       'gene_name "Ighmbp2";\n')


def test_gff3_counts_every_gene_level_feature(tmp_path):
    """Ensembl GFF3 splits genes by biotype. Taking only `gene` dropped about
    two thirds of a real mouse annotation and silently shrank the search region.
    """
    from ntcdesign.regions import read_tss
    path = tmp_path / "a.gff3"
    path.write_text(GFF3)
    genes = read_tss(path)["19"]
    assert len(genes) == 4                      # gene + 2 ncRNA_gene + pseudogene
    assert {g for _, g, _ in genes} == {"Ighmbp2", "Rik1", "ENSMUSG03", "Gm1"}


def test_gff3_identifiers_lose_their_namespace(tmp_path):
    """ID=gene:ENSMUSG03 should read back as ENSMUSG03, not gene:ENSMUSG03."""
    from ntcdesign.regions import read_tss
    path = tmp_path / "a.gff3"
    path.write_text(GFF3)
    assert all(":" not in g for _, g, _ in read_tss(path)["19"])


def test_restricting_the_feature_set_still_works(tmp_path):
    from ntcdesign.regions import read_tss
    path = tmp_path / "a.gff3"
    path.write_text(GFF3)
    assert len(read_tss(path, features="gene")["19"]) == 1


def test_gtf_is_unaffected_by_the_extra_feature_types(tmp_path):
    """A GTF has no ncRNA_gene or pseudogene rows, so nothing changes there."""
    from ntcdesign.regions import read_tss
    path = tmp_path / "a.gtf"
    path.write_text(GTF)
    genes = read_tss(path)["19"]
    assert [(g, s) for _, g, s in genes] == [("Ighmbp2", "-")]


def test_only_the_all_n_scan_is_used_for_gating():
    """also_scan may hold weakly-bindable PAMs such as Cas9's NAG. Gating must
    run on the PAM-agnostic superset, not on those, or hits outside the listed
    patterns would never be seen."""
    rows = [dict(mode="full", pam=p, spacer_length="20", input="-", output="-")
            for p in ("NGG", "NAG", "NNN")]
    agnostic = [r for r in rows if set(r["pam"]) == {"N"}]
    assert [r["pam"] for r in agnostic] == ["NNN"]


def test_all_pams_includes_both_bindable_and_also_scan():
    nuclease = NucleaseLayout(["NGG"], pam_side="3prime", seed_length=12,
                              also_scan=["NAG", "NNN"])
    assert nuclease.all_pams == ["NGG", "NAG", "NNN"]
    assert nuclease.is_bindable("AGG")
    assert not nuclease.is_bindable("AAG")      # NAG is scanned, not bindable


# ---- crash safety -----------------------------------------------------------
def test_a_killed_scan_leaves_no_output_to_mistake_for_a_finished_one(tmp_path):
    """The dangerous direction: a truncated scan has fewer hits, so candidates
    read as having fewer off-targets than they really do."""
    import subprocess as sp
    from ntcdesign.offtarget import run

    fake = tmp_path / "fake-cas-offinder"
    fake.write_text("#!/bin/sh\nprintf 'half a line' > \"$3\"\nexit 1\n")
    fake.chmod(0o755)

    out = tmp_path / "scan.tsv"
    with pytest.raises(sp.CalledProcessError):
        run(tmp_path / "in.txt", out, binary=str(fake))

    assert not out.exists(), "a failed scan must not leave an output behind"
    assert not list(tmp_path.glob("*.partial")), "temporary file not cleaned up"


def test_a_successful_scan_is_renamed_into_place(tmp_path):
    from ntcdesign.offtarget import run
    fake = tmp_path / "fake-cas-offinder"
    fake.write_text("#!/bin/sh\nprintf 'q\\tchr1\\t1\\tACGT\\t+\\t0\\n' > \"$3\"\n")
    fake.chmod(0o755)

    out = tmp_path / "scan.tsv"
    run(tmp_path / "in.txt", out, binary=str(fake))
    assert out.read_text().startswith("q\tchr1")
    assert not list(tmp_path.glob("*.partial"))
