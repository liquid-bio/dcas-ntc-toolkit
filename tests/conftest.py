import random
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

CONFIGS = ROOT / "ntcdesign" / "configs"
CONFIG = CONFIGS / "encas12a_two_spacer_array.yaml"
CAS9_CONFIG = CONFIGS / "spcas9_single_spacer.yaml"
MINIMAL_CONFIG = CONFIGS / "minimal.yaml"

needs_rnafold = pytest.mark.skipif(
    shutil.which("RNAfold") is None, reason="RNAfold not on PATH")


@pytest.fixture(scope="session")
def config():
    from ntcdesign import config as cfg
    return cfg.load(CONFIG)


@pytest.fixture(scope="session")
def ruleset(config):
    return config.ruleset()


@pytest.fixture(scope="session")
def nuclease(config):
    return config.nuclease()


def clean_spacers(ruleset, n, seed=7, length=None):
    """Spacers that satisfy every rule, drawn deterministically.

    Test material is generated rather than shipped: no real library or design
    sequence appears anywhere in this repository.
    """
    from ntcdesign.design import gc_counts, random_spacer
    length = length or ruleset.default_length
    rng = random.Random(seed)
    choices = gc_counts(length, ruleset.gc_low, ruleset.gc_high)
    out = []
    while len(out) < n:
        spacer = random_spacer(rng, length, rng.choice(choices))
        if not ruleset.violations(spacer):
            out.append(spacer)
    return out
