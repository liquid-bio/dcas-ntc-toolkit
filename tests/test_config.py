"""A mistyped config should say what is wrong, not fail somewhere else.

The worst case here is not a crash. `spacer_lengths: "23"` used to list out to
['2', '3'], after which every spacer was rejected for having a bad alphabet --
a message pointing nowhere near the real cause.
"""
import copy

import pytest
import yaml
from conftest import CONFIG

from ntcdesign import config as cfg


@pytest.fixture(scope="module")
def base():
    with open(CONFIG) as fh:
        return yaml.safe_load(fh)


def build(tmp_path, base, mutate):
    data = copy.deepcopy(base)
    mutate(data)
    path = tmp_path / "c.yaml"
    with open(path, "w") as fh:
        yaml.safe_dump(data, fh)
    return cfg.load(path)


MISSING = [
    ("rules.gc", lambda d: d["rules"].pop("gc"), "ruleset"),
    ("rules.max_homopolymer_run",
     lambda d: d["rules"].pop("max_homopolymer_run"), "ruleset"),
    ("rules.max_tandem_repeat",
     lambda d: d["rules"].pop("max_tandem_repeat"), "ruleset"),
    ("architecture.spacer_lengths",
     lambda d: d["architecture"].pop("spacer_lengths"), "ruleset"),
    ("nuclease.seed_length", lambda d: d["nuclease"].pop("seed_length"), "nuclease"),
    ("nuclease.pam.bindable",
     lambda d: d["nuclease"]["pam"].pop("bindable"), "nuclease"),
]


@pytest.mark.parametrize("key,mutate,builder", MISSING)
def test_a_missing_key_is_named(tmp_path, base, key, mutate, builder):
    config = build(tmp_path, base, mutate)
    with pytest.raises(SystemExit, match=key.replace(".", r"\.")):
        getattr(config, builder)()


def test_a_quoted_spacer_length_is_caught(tmp_path, base):
    """YAML "23" lists out to ['2', '3'] and silently rejects everything."""
    config = build(tmp_path, base,
                   lambda d: d["architecture"].update(spacer_lengths="23"))
    with pytest.raises(SystemExit, match="Quote marks"):
        config.spacer_lengths


@pytest.mark.parametrize("value,pattern", [
    ([23.0], "whole numbers"),
    ([], "is empty"),
    ([0], "not positive"),
    ([True], "whole numbers"),
])
def test_bad_spacer_lengths(tmp_path, base, value, pattern):
    config = build(tmp_path, base,
                   lambda d: d["architecture"].update(spacer_lengths=value))
    with pytest.raises(SystemExit, match=pattern):
        config.spacer_lengths


def test_a_plain_integer_spacer_length_is_fine(tmp_path, base):
    config = build(tmp_path, base,
                   lambda d: d["architecture"].update(spacer_lengths=23))
    assert config.spacer_lengths == [23]


@pytest.mark.parametrize("value,pattern", [
    (52, "two numbers"),
    ([65, 52], "inverted"),
    (["a", "b"], "two numbers"),
])
def test_bad_gc_range(tmp_path, base, value, pattern):
    config = build(tmp_path, base, lambda d: d["rules"].update(gc=value))
    with pytest.raises(SystemExit, match=pattern):
        config.ruleset()


def test_a_misspelled_pam_side_is_caught(tmp_path, base):
    config = build(tmp_path, base,
                   lambda d: d["nuclease"]["pam"].update(side="5-prime"))
    with pytest.raises(SystemExit, match="5prime or 3prime"):
        config.nuclease()


def test_a_single_pam_string_is_accepted(tmp_path, base):
    config = build(tmp_path, base,
                   lambda d: d["nuclease"]["pam"].update(bindable="TTTV"))
    assert config.nuclease().bindable_pams == ["TTTV"]


def test_a_quota_entry_without_n_is_caught(tmp_path, base):
    config = build(tmp_path, base,
                   lambda d: d["select"].update(gc_quota=[{"gc": 52.2}]))
    with pytest.raises(SystemExit, match="needs a gc and an n"):
        config.gc_quota()


def test_a_missing_enzyme_table_is_named(tmp_path, base):
    config = build(tmp_path, base,
                   lambda d: d["rules"].update(enzymes="/nope/enzymes.csv"))
    with pytest.raises(SystemExit, match="does not exist"):
        config.ruleset()


def test_a_junction_naming_an_unknown_repeat_is_caught(tmp_path, base):
    config = build(tmp_path, base, lambda d: d["architecture"]["junctions"]
                   .append({"label": "x", "left": "DR9"}))
    with pytest.raises(SystemExit, match="DR9"):
        config.junctions


def test_the_shipped_configs_all_load():
    from conftest import CONFIGS
    for path in sorted(CONFIGS.glob("*.yaml")):
        config = cfg.load(path)
        config.ruleset()
        config.nuclease()
        config.gc_quota()
        assert config.spacer_lengths


def test_a_repeated_id_with_two_sequences_is_refused(tmp_path):
    """Keyed by id, the second row would silently replace the first."""
    from ntcdesign.cli import read_spacer_map
    path = tmp_path / "dup.csv"
    path.write_text("candidate_id,spacer\n"
                    "c1,CAGCGATCCCATCTAAGGGATTC\n"
                    "c1,CAGGTCTCCCATCTAAGGGATTC\n")
    with pytest.raises(SystemExit, match="appears twice"):
        read_spacer_map(path)


def test_an_exactly_repeated_row_is_tolerated(tmp_path):
    from ntcdesign.cli import read_spacer_map
    path = tmp_path / "same.csv"
    path.write_text("candidate_id,spacer\n"
                    "c1,CAGCGATCCCATCTAAGGGATTC\n"
                    "c1,CAGCGATCCCATCTAAGGGATTC\n")
    assert read_spacer_map(path) == {"c1": "CAGCGATCCCATCTAAGGGATTC"}


@pytest.mark.parametrize("content,pattern", [
    ("", "no rows"),
    ("candidate_id,spacer\n", "no rows"),
    ("candidate_id,note\nc1,x\n", "no sequence column"),
])
def test_an_unusable_candidate_file_says_why(tmp_path, content, pattern):
    """An earlier step filtering everything out leaves exactly these files."""
    from ntcdesign.cli import read_spacer_map
    path = tmp_path / "c.csv"
    path.write_text(content)
    with pytest.raises(SystemExit, match=pattern):
        read_spacer_map(path)


def test_a_header_only_spacer_list_says_why(tmp_path):
    from ntcdesign.screen import read_spacers
    path = tmp_path / "s.csv"
    path.write_text("id,spacer\n")
    with pytest.raises(SystemExit, match="header but no rows"):
        read_spacers(path)


def test_a_bundled_config_loads_by_bare_name():
    """A pip install has no checkout, so the configs travel with the package."""
    assert "minimal" in cfg.bundled()
    assert cfg.load("minimal").spacer_lengths


def test_an_unknown_config_lists_the_bundled_ones():
    with pytest.raises(SystemExit, match="encas12a_two_spacer_array"):
        cfg.load("/no/such/config.yaml")


@pytest.mark.parametrize("argv", [
    ["screen", "-c", "minimal"],        # flag after the subcommand
    ["-c", "minimal", "screen"],        # flag before it
])
def test_the_config_flag_works_on_either_side_of_the_subcommand(tmp_path, argv):
    """The README wrote it one way and the parser only accepted the other."""
    from ntcdesign.cli import main
    source = tmp_path / "s.csv"
    source.write_text("id,spacer\na,CAGCGATCCCATCTAAGGGATTC\n")
    out = tmp_path / "r.csv"
    main(argv + [str(source), "-o", str(out)])
    assert out.exists()


def test_omitting_the_config_is_an_error_except_for_config_itself():
    from ntcdesign.cli import main
    with pytest.raises(SystemExit):
        main(["screen", "x", "-o", "y"])
    main(["config"])                     # no -c needed


def test_a_missing_rnafold_explains_itself(tmp_path):
    """The README's first example is a screen, and a reader without ViennaRNA
    used to meet a raw traceback."""
    from ntcdesign.fold import fold
    with pytest.raises(SystemExit, match="conda install -c bioconda viennarna"):
        fold(["ACGU"], binary="definitely-not-rnafold")


def test_a_missing_cas_offinder_explains_itself(tmp_path):
    from ntcdesign.offtarget import run
    with pytest.raises(SystemExit, match="conda install -c bioconda cas-offinder"):
        run(tmp_path / "in.txt", tmp_path / "out.tsv",
            binary="definitely-not-cas-offinder")
    assert not list(tmp_path.glob("*.partial"))
