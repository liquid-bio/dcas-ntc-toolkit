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
BUNDLED_CONFIGS = Path(__file__).parent / "configs"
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

    def number_pair(self, key):
        value = self.require(key)
        try:
            low, high = (float(v) for v in value)
        except (TypeError, ValueError):
            raise SystemExit(f"`{key}` must be two numbers, got {value!r}")
        if low > high:
            raise SystemExit(f"`{key}` is inverted: {low} > {high}")
        return low, high

    # ---- derived objects ---------------------------------------------------
    @property
    def spacer_lengths(self):
        """Always a list of ints.

        A bare string here is the trap: YAML `spacer_lengths: "23"` would list
        out to ['2', '3'], and every spacer would then be rejected as having
        the wrong length -- reported as a bad alphabet, which points nowhere
        near the real cause.
        """
        lengths = self.require("architecture.spacer_lengths")
        if isinstance(lengths, int):
            lengths = [lengths]
        if isinstance(lengths, str) or not hasattr(lengths, "__iter__"):
            raise SystemExit(
                f"`architecture.spacer_lengths` must be a number or a list of "
                f"numbers, got {lengths!r}. Quote marks make it a string.")
        out = []
        for n in lengths:
            if isinstance(n, bool) or not isinstance(n, int):
                raise SystemExit(
                    f"`architecture.spacer_lengths` entries must be whole "
                    f"numbers, got {n!r}")
            if n < 1:
                raise SystemExit(f"spacer length {n} is not positive")
            out.append(n)
        if not out:
            raise SystemExit("`architecture.spacer_lengths` is empty")
        return out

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

    def ruleset(self, junctions=None, spacer_lengths=None):
        """spacer_lengths overrides the config, for a one-off run at another
        length. Without it the rules would keep rejecting the new length."""
        enzymes = self.path("rules.enzymes", PACKAGE_DATA / "enzymes_default.csv")
        if not Path(enzymes).exists():
            raise SystemExit(f"`rules.enzymes` points at {enzymes}, which does "
                             f"not exist")
        return RuleSet(
            spacer_lengths=spacer_lengths or self.spacer_lengths,
            junctions=self.junctions if junctions is None else junctions,
            enzyme_patterns=compile_enzyme_sites(load_enzyme_sites(enzymes)),
            gc_range=self.number_pair("rules.gc"),
            max_homopolymer_run=self.require("rules.max_homopolymer_run"),
            max_tandem_repeat_length=self.require("rules.max_tandem_repeat"),
            max_palindrome_length=self.require("rules.max_palindrome"),
            forbidden_motifs=self.get("rules.forbidden_motifs") or [])

    def nuclease(self):
        side = self.get("nuclease.pam.side", "5prime")
        if side not in ("5prime", "3prime"):
            raise SystemExit(f"`nuclease.pam.side` must be 5prime or 3prime, "
                             f"got {side!r}")
        pams = self.require("nuclease.pam.bindable",
                            "the PAM patterns this nuclease can bind")
        if isinstance(pams, str):
            pams = [pams]
        return NucleaseLayout(
            bindable_pams=pams, pam_side=side,
            seed_length=self.require("nuclease.seed_length"),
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
        if isinstance(quota, dict):
            entries = list(quota.items())
        else:
            entries = []
            for entry in quota:
                if not isinstance(entry, dict) or "gc" not in entry \
                        or "n" not in entry:
                    raise SystemExit(
                        f"each `select.gc_quota` entry needs a gc and an n, "
                        f"got {entry!r}")
                entries.append((entry["gc"], entry["n"]))
        return {gc_key(gc): n for gc, n in entries}


def bundled():
    """Configs shipped inside the package, so a pip install is self-sufficient."""
    return sorted(p.stem for p in BUNDLED_CONFIGS.glob("*.yaml"))


def resolve(path):
    """A filesystem path, or the bare name of a bundled config."""
    candidate = Path(path)
    if candidate.exists():
        return candidate
    builtin = BUNDLED_CONFIGS / f"{candidate.stem}.yaml"
    if builtin.exists():
        return builtin
    raise SystemExit(
        f"no config at {path}. Give a file, or the name of one that ships "
        f"with the package: {', '.join(bundled())}")


def load(path):
    path = resolve(path)
    with open(path) as fh:
        return Config(yaml.safe_load(fh), source=path)
