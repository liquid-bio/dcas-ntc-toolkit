"""Configuration loading.

Everything specific to a nuclease, a guide architecture, a genome or a library
lives in a YAML file. Nothing in the package assumes a species, a vector or a
laboratory's spacer list.
"""
import os
from pathlib import Path

import yaml

from .constraints import RuleSet, compile_enzyme_sites, load_enzyme_sites
from .design import gc_key
from . import regions
from .offtarget import NucleaseLayout

PACKAGE_DATA = Path(__file__).parent / "data"
MISSING = object()


class Config:
    def __init__(self, data, source=None):
        self.data = data
        self.directory = Path(source).parent if source else Path.cwd()

    def __getitem__(self, key):
        node = self.data
        for part in key.split("."):
            node = node[part]
        return node

    def get(self, key, default=None):
        try:
            return self[key]
        except (KeyError, TypeError):
            return default

    def require(self, key, hint=""):
        value = self.get(key, MISSING)
        if value is MISSING or value is None:
            raise SystemExit(f"config is missing `{key}`" + (f" -- {hint}" if hint else ""))
        return value

    def path(self, key, default=None):
        """Resolve a path setting relative to the config file, expanding $VARS."""
        value = self.get(key, default)
        if value is None:
            return None
        value = os.path.expandvars(os.path.expanduser(str(value)))
        candidate = Path(value)
        return candidate if candidate.is_absolute() else (self.directory / candidate)

    # ---- derived objects ---------------------------------------------------
    @property
    def spacer_lengths(self):
        lengths = self["architecture.spacer_lengths"]
        return [lengths] if isinstance(lengths, int) else list(lengths)

    @property
    def direct_repeats(self):
        return {k: v.upper()
                for k, v in (self.get("architecture.direct_repeats") or {}).items()}

    @property
    def junctions(self):
        """(label, left, right) per junction the spacer must stay clean across."""
        repeats = self.direct_repeats
        out = []
        for spec in self.get("architecture.junctions") or []:
            left, right = spec.get("left"), spec.get("right")
            for side in (left, right):
                if side and side not in repeats:
                    raise SystemExit(
                        f"junction references `{side}`, which is not in "
                        f"architecture.direct_repeats")
            label = spec.get("label") or f"{left or 'spacer'}_{right or 'spacer'}"
            out.append((label, repeats[left] if left else None,
                        repeats[right] if right else None))
        return out

    def ruleset(self, junctions=None):
        enzymes = self.path("rules.enzymes", PACKAGE_DATA / "enzymes_default.csv")
        return RuleSet(
            spacer_lengths=self.spacer_lengths,
            junctions=self.junctions if junctions is None else junctions,
            enzyme_patterns=compile_enzyme_sites(load_enzyme_sites(enzymes)),
            gc_range=tuple(self["rules.gc"]),
            max_homopolymer_run=self["rules.max_homopolymer_run"],
            max_tandem_repeat_length=self["rules.max_tandem_repeat"],
            max_palindrome_length=self["rules.max_palindrome"],
            forbidden_motifs=self.get("rules.forbidden_motifs") or [])

    def nuclease(self):
        return NucleaseLayout(
            bindable_pams=self["nuclease.pam.bindable"],
            pam_side=self.get("nuclease.pam.side", "5prime"),
            seed_length=self["nuclease.seed_length"],
            also_scan=self.get("nuclease.pam.also_scan") or [])

    def gene_features(self):
        """Feature types that count as a gene; GFF3 files split them up."""
        configured = self.get("search_region.gene_features")
        return frozenset(configured) if configured else regions.GENE_FEATURES

    def gc_quota(self):
        """-> {"52.2": 23, ...} from a list of {gc, n} entries.

        Keys go through `gc_key` so that `gc: 60` and `gc: 60.0` mean the same
        bin. Writing the integer form used to silently match nothing, which
        dropped that bin's quota and let selection fall back to taking the
        best-ranked candidates regardless of composition.
        """
        quota = self.get("select.gc_quota") or []
        entries = quota.items() if isinstance(quota, dict) \
            else ((e["gc"], e["n"]) for e in quota)
        return {gc_key(gc): n for gc, n in entries}


def load(path):
    with open(path) as fh:
        return Config(yaml.safe_load(fh), source=path)
