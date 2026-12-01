"""Configuration loading.

Everything that is specific to a nuclease, a guide architecture, a genome or a
library lives in a YAML file. Nothing in the package hardcodes a species, a
vector or a laboratory's spacer list.
"""
import os
from pathlib import Path

import yaml

from .constraints import RuleSet, compile_enzymes, load_enzymes

PACKAGE_DATA = Path(__file__).parent / "data"


class Config:
    def __init__(self, d, source=None):
        self.d = d
        self.source = Path(source).parent if source else Path.cwd()

    def __getitem__(self, key):
        node = self.d
        for part in key.split("."):
            node = node[part]
        return node

    def get(self, key, default=None):
        try:
            return self[key]
        except (KeyError, TypeError):
            return default

    def path(self, key, default=None):
        """Resolve a path setting relative to the config file, expanding $VARS."""
        v = self.get(key, default)
        if v is None:
            return None
        v = os.path.expandvars(os.path.expanduser(str(v)))
        p = Path(v)
        return p if p.is_absolute() else (self.source / p)

    # ---- derived objects ----------------------------------------------------
    @property
    def direct_repeats(self):
        return {k: v.upper() for k, v in self["architecture.direct_repeats"].items()}

    @property
    def junctions(self):
        """(label, left, right) per junction the spacer must be clean across."""
        dr = self.direct_repeats
        out = []
        for j in self["architecture.junctions"]:
            left, right = j.get("left"), j.get("right")
            label = j.get("label") or f"{left or 'N'}_{right or 'N'}"
            out.append((label, dr[left] if left else None,
                        dr[right] if right else None))
        return out

    def ruleset(self, junctions=None):
        enz_path = self.path("rules.enzymes", PACKAGE_DATA / "enzymes_default.csv")
        return RuleSet(
            spacer_length=self["architecture.spacer_length"],
            junctions=self.junctions if junctions is None else junctions,
            enzyme_pats=compile_enzymes(load_enzymes(enz_path)),
            gc=tuple(self["rules.gc"]),
            max_homo=self["rules.max_homopolymer"],
            max_rep=self["rules.max_tandem"],
            max_pal=self["rules.max_palindrome"],
            forbid_motifs=self["rules.forbid_motifs"],
        )


def load(path):
    with open(path) as fh:
        return Config(yaml.safe_load(fh), source=path)
