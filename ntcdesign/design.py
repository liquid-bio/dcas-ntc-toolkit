"""De-novo generation and final selection of non-targeting spacers.

Phase 1 lives here: rejection-sample random spacers that satisfy every sequence
rule, survive the junction folding gate, stay far enough from the real library,
and are mutually distinct. The off-target scans are in offtarget.py; the
selection step at the bottom consumes their output.
"""
import random
from collections import Counter, defaultdict

from .constraints import hamming
from .fold import fold, fold_inputs, worst_junction_ddg


def gc_key(value):
    """Canonical bin label, so 60, 60.0 and "60.0" are the same bin."""
    return f"{float(value)}"


def gc_counts(length, gc_low, gc_high):
    """GC base counts whose percentage falls inside the configured range."""
    return tuple(n for n in range(length + 1) if gc_low <= n / length * 100 <= gc_high)


class LibraryDistance:
    """Reject spacers too close to any real library guide.

    The readout sequences the spacer itself, so a control within a couple of
    mismatches of a real guide could be miscalled as that guide. Comparison is
    within a length: a readout of a different length is already distinguishable,
    and Hamming distance is not defined across lengths.

    Indexing by `min_distance` disjoint blocks is exact -- a pair at Hamming
    <= min_distance-1 cannot differ in every block.
    """

    def __init__(self, spacers, min_distance):
        self.min_distance = min_distance
        self.by_length = defaultdict(list)
        for s in spacers:
            self.by_length[len(s)].append(s)
        self.bounds, self.index = {}, defaultdict(list)
        blocks = max(1, min_distance)
        for length, seqs in self.by_length.items():
            self.bounds[length] = [(i * length // blocks, (i + 1) * length // blocks)
                                   for i in range(blocks)]
            for s in seqs:
                for b, (lo, hi) in enumerate(self.bounds[length]):
                    self.index[(length, b, s[lo:hi])].append(s)

    def __len__(self):
        return sum(len(v) for v in self.by_length.values())

    def add(self, spacer):
        """Index one more spacer, so a growing set can be checked against
        itself without comparing every pair."""
        length = len(spacer)
        if length not in self.bounds:
            blocks = max(1, self.min_distance)
            self.bounds[length] = [
                (i * length // blocks, (i + 1) * length // blocks)
                for i in range(blocks)]
        self.by_length[length].append(spacer)
        for b, (lo, hi) in enumerate(self.bounds[length]):
            self.index[(length, b, spacer[lo:hi])].append(spacer)

    def too_close(self, spacer):
        length = len(spacer)
        if length not in self.bounds:
            return False
        seen = set()
        for b, (lo, hi) in enumerate(self.bounds[length]):
            for other in self.index.get((length, b, spacer[lo:hi]), ()):
                if other not in seen:
                    seen.add(other)
                    if hamming(spacer, other) < self.min_distance:
                        return True
        return False

    def nearest(self, spacer):
        """Distance to the closest library guide of the same length.

        Resolved through the block index, which is exact for every pair below
        min_distance -- the only range in which the number changes a verdict.
        A spacer with nothing that close reports as ">=min_distance" instead of
        paying a full library scan to put an exact figure on a distance that
        decides nothing: against a 5,000-guide library that scan cost more than
        everything else in the screen put together.
        """
        length = len(spacer)
        if length not in self.bounds:
            return ""
        best, seen = None, set()
        for block, (lo, hi) in enumerate(self.bounds[length]):
            for other in self.index.get((length, block, spacer[lo:hi]), ()):
                if other in seen:
                    continue
                seen.add(other)
                distance = hamming(spacer, other)
                if best is None or distance < best:
                    best = distance
        return best if best is not None and best < self.min_distance \
            else f">={self.min_distance}"


def random_spacer(rng, length, gc):
    bases = ["G" if rng.random() < 0.5 else "C" for _ in range(gc)]
    bases += ["A" if rng.random() < 0.5 else "T" for _ in range(length - gc)]
    rng.shuffle(bases)
    return "".join(bases)


def generate(ruleset, n_target, seed, library=None, min_mutual=8,
             ddg_min=-2.0, lengths=None, rnafold="RNAfold",
             max_tries=8_000_000, log=print):
    """-> (rows, stats). Each row carries a spacer and its phase 1 metrics.

    With several lengths configured the target is split evenly across them.
    """
    lengths = sorted(lengths or ruleset.spacer_lengths)
    per_length = {n: n_target // len(lengths) for n in lengths}
    for n in lengths[:n_target % len(lengths)]:
        per_length[n] += 1
    choices = {n: gc_counts(n, ruleset.gc_low, ruleset.gc_high) for n in lengths}
    for n, options in choices.items():
        if not options:
            raise SystemExit(f"no GC count at length {n} falls in "
                             f"{ruleset.gc_low}-{ruleset.gc_high}%")

    rng = random.Random(seed)
    reasons = Counter()
    kept, seen = [], set()
    remaining = dict(per_length)
    tries = 0
    while sum(remaining.values()) > 0 and tries < max_tries:
        tries += 1
        length = lengths[0] if len(lengths) == 1 else rng.choice(
            [n for n in lengths if remaining[n] > 0])
        spacer = random_spacer(rng, length, rng.choice(choices[length]))
        if spacer in seen:
            continue
        bad = ruleset.violations(spacer)
        if bad:
            reasons[bad[0].split(":")[0]] += 1
            continue
        if library and library.too_close(spacer):
            reasons["near_library"] += 1
            continue
        seen.add(spacer)
        kept.append(spacer)
        remaining[length] -= 1

    log(f"generated {tries} random spacers -> {len(kept)} passed sequence rules "
        f"({len(kept) / tries * 100:.1f}%)")
    for name, count in reasons.most_common():
        log(f"   {name:16s} {count:9d}  ({count / tries * 100:5.1f}%)")
    if sum(remaining.values()) > 0:
        log(f"   WARNING: stopped after max_tries={max_tries} with "
            f"{sum(remaining.values())} of {n_target} still wanted. The rules "
            f"may be too tight for this GC range, or max_tries too low.")

    if ruleset.junctions:
        needed = fold_inputs(kept, ruleset.junctions)
        log(f"folding {len(needed)} sequences...")
        energies = fold(needed, binary=rnafold)
    else:
        log("no junctions configured -- skipping the folding gate")
        energies = {}

    rows = []
    for spacer in kept:
        worst, where = worst_junction_ddg(spacer, ruleset.junctions, energies) \
            if ruleset.junctions else (0.0, "")
        if worst <= ddg_min:
            continue
        rows.append(dict(spacer=spacer, length=len(spacer),
                         gc_percent=round(ruleset.gc_percent(spacer), 1),
                         worst_junction_ddg=round(worst, 2),
                         worst_junction=where))
    log(f"passed ddG > {ddg_min}: {len(rows)} / {len(kept)}")

    # Greedy, in shuffled order. The blocked index makes this near-linear
    # instead of comparing every surviving pair, and is exact, so it keeps the
    # candidates a full pairwise sweep would have kept.
    rng.shuffle(rows)
    taken = LibraryDistance([], min_mutual)
    chosen = []
    for row in rows:
        if not taken.too_close(row["spacer"]):
            chosen.append(row)
            taken.add(row["spacer"])
    log(f"after mutual Hamming >= {min_mutual}: {len(chosen)}")
    if len(chosen) < n_target:
        log(f"   NOTE: {len(chosen)} candidates from a target of {n_target}. "
            f"The folding and distance gates run after generation, so ask for "
            f"more than you need.")

    chosen.sort(key=lambda r: r["spacer"])
    for i, row in enumerate(chosen, 1):
        row["candidate_id"] = f"cand{i:05d}"
    return chosen, dict(tries=tries, kept=len(kept), after_ddg=len(rows),
                        final=len(chosen), reasons=dict(reasons))


# ---- final selection --------------------------------------------------------
def rank_score(row, weights):
    """Off-target quality only. Lower is better; every term is a penalty.

    GC is handled by stratification: penalising distance from one GC value would
    collapse the set onto a single composition instead of spanning the library's
    range.

    The mismatch term is clamped at `mismatch_reference` rather than allowed to
    go negative. Past that distance a candidate is simply far enough, and
    letting the term keep growing would let one dimension swamp the others --
    a candidate with no hit at all carries the sentinel 99, which unclamped
    would outweigh every real penalty by two orders of magnitude.
    """
    return round(
        row["n_genome_hits"] * weights["genome_hits"]
        + row["n_hits_bindable_pam"] * weights["hits_bindable_pam"]
        + row["n_hits_regulatory"] * weights["hits_regulatory"]
        + row["n_hits_within_mismatch"] * weights["hits_within_mismatch"]
        + max(0, weights["mismatch_reference"] - row["min_total_mismatch"])
        * weights["min_total_mismatch"]
        + max(0.0, -row["worst_junction_ddg"] - 1.0) * weights["junction_ddg"], 2)


def select(rows, n_final, gc_quota, weights, require_zero_hits=True, log=print):
    """Fill the GC quota from the best-ranked passing candidates."""
    passing = [r for r in rows if not r["fail_reasons"]]
    for row in passing:
        row["rank_score"] = rank_score(row, weights)

    pool = [r for r in passing if r["n_genome_hits"] == 0] \
        if require_zero_hits else passing
    log(f"selection pool: {len(pool)} / {len(passing)}")

    by_gc = defaultdict(list)
    for row in sorted(pool, key=lambda r: r["rank_score"]):
        by_gc[gc_key(row["gc_percent"])].append(row)

    quota = {gc_key(gc): n for gc, n in gc_quota.items()}
    unmatched = [gc for gc in quota if not by_gc[gc]]
    if unmatched:
        log(f"   WARNING: no candidate sits in GC bin(s) {', '.join(unmatched)}; "
            f"available bins are {', '.join(sorted(by_gc))}")

    # Achievable GC percentages depend on the length: 45.0% exists at 20 nt and
    # not at 23 nt, where the neighbours are 43.5 and 47.8. With mixed lengths a
    # bin list written for one of them quietly excludes the others entirely.
    pool_lengths = {len(r["spacer"]) for r in pool}
    binned_lengths = {len(r["spacer"]) for gc in quota for r in by_gc[gc]}
    shut_out = sorted(pool_lengths - binned_lengths)
    if shut_out:
        log(f"   WARNING: no GC bin matches any candidate of length "
            f"{', '.join(str(n) for n in shut_out)} nt, so none can be "
            f"selected. Achievable percentages differ by length -- give each "
            f"length its own bins.")

    allocated = {gc: min(n, len(by_gc[gc])) for gc, n in quota.items()}

    # A quota adding up to more than n_final would otherwise return more
    # controls than were asked for. Scale it down by largest remainder rather
    # than truncating the result, which is ordered by GC and would drop the
    # high-GC end wholesale.
    total = sum(allocated.values())
    if total > n_final:
        log(f"   quota sums to {total} but n_final is {n_final}; "
            f"scaling the bins down proportionally")
        exact = {gc: n_final * a / total for gc, a in allocated.items()}
        allocated = {gc: int(v) for gc, v in exact.items()}
        order = sorted(exact, key=lambda gc: exact[gc] - int(exact[gc]),
                       reverse=True)
        for gc in order[:n_final - sum(allocated.values())]:
            allocated[gc] += 1

    while sum(allocated.values()) < n_final:
        room = {gc: len(by_gc[gc]) - allocated[gc] for gc in quota
                if len(by_gc[gc]) > allocated[gc]}
        if not room:
            break
        pick = max(room, key=lambda gc: (quota[gc] - allocated[gc], room[gc]))
        allocated[pick] += 1
    for gc in sorted(quota):
        if allocated[gc] != quota[gc]:
            log(f"   GC {gc}: allocated {allocated[gc]} "
                f"(target {quota[gc]}, supply {len(by_gc[gc])})")

    final = [r for gc in quota for r in by_gc[gc][:allocated[gc]]]
    if len(final) < n_final:                   # top up from whatever is left
        used = {id(r) for r in final}
        final += [r for r in sorted(pool, key=lambda r: r["rank_score"])
                  if id(r) not in used][:n_final - len(final)]
    final.sort(key=lambda r: (float(r["gc_percent"]), r["rank_score"]))
    for i, row in enumerate(final, 1):
        row["control_id"] = f"NTC{i:03d}"
    return final
