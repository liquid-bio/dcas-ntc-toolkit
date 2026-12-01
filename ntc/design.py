"""De-novo generation and final selection of non-targeting spacers.

Phase 1 here: rejection-sample random spacers that satisfy every sequence rule,
survive the junction folding gate, stay far enough from the real library, and
are mutually distinct. Phases 2 and 3 are off-target scans and live in
offtarget.py; the selection step at the bottom consumes their output.
"""
import random
from collections import Counter, defaultdict

from .constraints import hamming
from .fold import contexts, fold, worst_ddg


def gc_counts(length, gc_lo, gc_hi):
    """GC base counts whose percentage falls inside the configured range."""
    return tuple(c for c in range(length + 1) if gc_lo <= c / length * 100 <= gc_hi)


class LibraryDistance:
    """Reject spacers too close to any real library guide.

    The readout sequences the spacer itself, so a control within a couple of
    mismatches of a real guide could be miscalled as that guide. Indexing by
    `min_distance` disjoint blocks is exact: a pair at Hamming <= min_distance-1
    cannot differ in every block.
    """

    def __init__(self, spacers, length, min_distance):
        self.spacers = list(spacers)
        self.min_distance = min_distance
        n = max(1, min_distance)
        self.bounds = [(i * length // n, (i + 1) * length // n) for i in range(n)]
        self.index = defaultdict(list)
        for s in self.spacers:
            for bi, (a, b) in enumerate(self.bounds):
                self.index[(bi, s[a:b])].append(s)

    def too_close(self, s):
        seen = set()
        for bi, (a, b) in enumerate(self.bounds):
            for t in self.index.get((bi, s[a:b]), ()):
                if t not in seen:
                    seen.add(t)
                    if hamming(s, t) < self.min_distance:
                        return True
        return False


def random_spacer(rng, length, gc):
    bases = ["G" if rng.random() < 0.5 else "C" for _ in range(gc)]
    bases += ["A" if rng.random() < 0.5 else "T" for _ in range(length - gc)]
    rng.shuffle(bases)
    return "".join(bases)


def generate(ruleset, n_target, seed, library=None, min_mutual=8,
             ddg_min=-2.0, rnafold="RNAfold", max_tries=8_000_000, log=print):
    """-> (rows, stats). Each row carries the spacer and its Phase 1 metrics."""
    length = ruleset.spacer_length
    choices = gc_counts(length, ruleset.gc_lo, ruleset.gc_hi)
    rng = random.Random(seed)

    reasons = Counter()
    kept, seen = [], set()
    tries = 0
    while len(kept) < n_target and tries < max_tries:
        tries += 1
        s = random_spacer(rng, length, rng.choice(choices))
        if s in seen:
            continue
        bad = ruleset.check(s)
        if bad:
            reasons[bad[0].split(":")[0]] += 1
            continue
        if library and library.too_close(s):
            reasons["near_library"] += 1
            continue
        seen.add(s)
        kept.append(s)
    log(f"generated {tries} random {length}-mers -> {len(kept)} passed sequence "
        f"rules ({len(kept) / tries * 100:.1f}%)")
    for k, v in reasons.most_common():
        log(f"   {k:16s} {v:9d}  ({v / tries * 100:5.1f}%)")

    need = contexts(kept, ruleset.junctions)
    log(f"folding {len(need)} sequences...")
    mfe = fold(need, binary=rnafold)

    rows = []
    for s in kept:
        worst, where = worst_ddg(s, ruleset.junctions, mfe)
        if worst <= ddg_min:
            continue
        rows.append(dict(spacer=s, gc_pct=round(ruleset.gc_pct(s), 1),
                         worst_junction_ddg=round(worst, 2), worst_junction=where))
    log(f"passed ddG > {ddg_min}: {len(rows)} / {len(kept)}")

    rng.shuffle(rows)
    chosen = []
    for r in rows:
        if all(hamming(r["spacer"], c["spacer"]) >= min_mutual for c in chosen):
            chosen.append(r)
    log(f"after mutual Hamming >= {min_mutual}: {len(chosen)}")

    chosen.sort(key=lambda r: r["spacer"])
    for i, r in enumerate(chosen, 1):
        r["cand_id"] = f"cand{i:05d}"
    return chosen, dict(tries=tries, kept=len(kept), after_ddg=len(rows),
                        final=len(chosen), reasons=dict(reasons))


# ---- final selection --------------------------------------------------------
def rank_score(r, weights):
    """Off-target quality only. GC is handled by stratification: penalising
    distance from one GC value would collapse the set onto a single composition
    instead of spanning the library's range."""
    return round(
        r["genome_hits"] * weights["genome_hits"]
        + r["hits_compat"] * weights["hits_compat"]
        + r["hits_in_region"] * weights["hits_in_region"]
        + r["region_n_le_max"] * weights["region_n_le_max"]
        + (weights["region_mm_reference"] - r["region_min_total_mm"])
        * weights["region_min_total_mm"]
        + max(0.0, -r["worst_junction_ddg"] - 1.0) * weights["junction_ddg"], 2)


def select(rows, n_final, gc_quota, weights, require_zero_hits=True, log=print):
    """Fill the GC quota from the best-ranked passing candidates."""
    ok = [r for r in rows if not r["fail_reasons"]]
    for r in ok:
        r["rank_score"] = rank_score(r, weights)

    pool = [r for r in ok if r["genome_hits"] == 0] if require_zero_hits else ok
    log(f"selection pool: {len(pool)} / {len(ok)}")

    by_gc = defaultdict(list)
    for r in sorted(pool, key=lambda r: r["rank_score"]):
        by_gc[f"{r['gc_pct']}"].append(r)

    alloc = {g: min(n, len(by_gc[g])) for g, n in gc_quota.items()}
    while sum(alloc.values()) < n_final:
        room = {g: len(by_gc[g]) - alloc[g] for g in gc_quota
                if len(by_gc[g]) > alloc[g]}
        if not room:
            break
        g = max(room, key=lambda g: (gc_quota[g] - alloc[g], room[g]))
        alloc[g] += 1
    for g in sorted(gc_quota):
        if alloc[g] != gc_quota[g]:
            log(f"   GC {g}: allocated {alloc[g]} (target {gc_quota[g]}, "
                f"supply {len(by_gc[g])})")

    final = [r for g in gc_quota for r in by_gc[g][:alloc[g]]]
    if len(final) < n_final:                 # top up from whatever is left
        used = {id(r) for r in final}
        final += [r for r in sorted(pool, key=lambda r: r["rank_score"])
                  if id(r) not in used][:n_final - len(final)]
    final.sort(key=lambda r: (float(r["gc_pct"]), r["rank_score"]))
    for i, r in enumerate(final, 1):
        r["ntc_id"] = f"nNTC{i:03d}"
    return final
