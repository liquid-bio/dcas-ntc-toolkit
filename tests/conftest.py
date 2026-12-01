import random
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

CONFIG = ROOT / "configs" / "encas12a_mcap_mm39.yaml"

needs_rnafold = pytest.mark.skipif(
    shutil.which("RNAfold") is None, reason="RNAfold not on PATH")


@pytest.fixture(scope="session")
def config():
    from ntc import config as cfg
    return cfg.load(CONFIG)


@pytest.fixture(scope="session")
def ruleset(config):
    return config.ruleset()


def clean_spacers(ruleset, n, seed=7):
    """Spacers that satisfy every rule, drawn deterministically.

    Test material is generated rather than shipped: no real library or design
    sequence appears anywhere in this repository.
    """
    from ntc.design import gc_counts, random_spacer
    rng = random.Random(seed)
    choices = gc_counts(ruleset.spacer_length, ruleset.gc_lo, ruleset.gc_hi)
    out = []
    while len(out) < n:
        s = random_spacer(rng, ruleset.spacer_length, rng.choice(choices))
        if not ruleset.check(s):
            out.append(s)
    return out
