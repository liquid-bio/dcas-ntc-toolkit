# Method

## The premise

Off-target criteria written for cleavage do not transfer to activation.

For a nuclease, harm follows from binding plus cutting, so mismatch count is
most of the story. For an activator, a bound dCas that is not near anything
transcribable does nothing at all. Harm is the product of two conditions: can
the protein bind, and does binding there change expression.

Every stage below follows from that split. It also explains an asymmetry that
looks odd out of context: the pipeline ranks candidates on one measure and
eliminates them on another.

## Stage 1 — sequence rules

Rejection sampling over random spacers at a configured GC composition.

Five motif rules are checked **both inside the spacer and across each junction
with a direct repeat**:

| Rule | Reference threshold |
|---|---|
| Homopolymer run | ≤3 nt |
| `TTTT` (Pol III termination) | absent |
| Forbidden restriction sites | absent (50 enzymes by default) |
| Tandem repeat, period 1–4 | <6 nt |
| Reverse-complement palindrome | <6 nt |

The junction half matters more than it looks. A spacer can be clean in
isolation and still create a `TTTT` or a cloning-fatal restriction site once
spliced into the scaffold. Only motifs that *straddle* the splice boundary
count — motifs already inside the repeat are intrinsic, not the candidate's
fault. In the reference run the junction checks contributed 14% of all
rejections and drove the acceptance rate from 34.2% down to 22.2%.

Then rules on the spacer alone:

| Rule | Reference threshold |
|---|---|
| GC content | 52–65% |
| Junction folding energy | ΔΔG > −2 kcal/mol |
| Hamming distance to any real library guide | ≥6 |
| Hamming distance between designed controls | ≥8 |

### Why GC is not simply 50%

Controls should be compositionally comparable to the library they sit in. A
CRISPRa library targets CpG-island promoters and is markedly GC-rich — median
61% in the reference library, against 59% for its existing controls. Designing
at the easiest composition would make the controls differ from both, adding a
systematic difference unrelated to perturbation.

### Why folding energy, and why subtract a baseline

What matters is not whether a spacer folds, but whether splicing it into the
scaffold disturbs the repeat's hairpin. So

```
ddG = MFE(repeat + spacer) − MFE(repeat) − MFE(spacer)
```

taking the worst of the architecture's junctions. Using `MFE(repeat + spacer)`
directly is dominated by the repeat's own structure and barely discriminates
between candidates. A thermodynamic quantity is used rather than stem length
because stem length does not distinguish a GC stem from an AT one.

### Why distance to the library

The readout sequences the spacer itself. A control within two or three
mismatches of a real guide could be miscalled as that guide through sequencing
error alone. The index that enforces this is exact: partitioning into
`min_distance` disjoint blocks guarantees any pair at Hamming ≤ `min_distance`−1
matches exactly in at least one block.

In practice this rule rejects about 0.03% of candidates. It is a safety net,
not a filter that shapes the output.

## Stage 2 — seed scan (ranking only)

A full-length scan at ≤3 mismatches is a cleavage-era criterion. Binding
tolerates far more: there exist sites with a matching seed, a bindable PAM, and
a position right beside a TSS, whose full-length mismatch count is well above 3.
This stage covers that gap.

The query fixes only the PAM-proximal seed and leaves the distal end free:

```
PAM(N) + seed(real bases) + N...        ≤2 mismatches inside the seed
```

Only bindable PAMs are scanned; a PAM-agnostic seed scan returns a flood of
positions the protein cannot occupy. Every hit's full-length mismatch count is
then recomputed.

**The result is that this measure cannot eliminate anything.** Seed-matched,
regulatory-region hits are ubiquitous background for every guide. In the
reference run, all 52 existing control sequences had between 5 and 63 such sites
in the window, with a mode of 5 mismatches minimum — using it as a rejection
criterion would have eliminated the entire set. It is used to rank.

This is the most transferable negative result in the pipeline, and the easiest
mistake to make when reading the code quickly.

## Stage 3 — full scan and gates

Candidates are scanned against the whole reference at ≤3 mismatches, including
a PAM-agnostic `NNNN` pass used as the superset for judging.

Four gates; any one fails the candidate:

| Gate | Condition |
|---|---|
| G1 | Any hit at ≤2 mismatches, **PAM not consulted** |
| G2 | A 3-mismatch hit **with a bindable PAM** **inside the search region** |
| G3 | A hit on a vector contig |
| G4 | Any sequence rule, re-validated |

The asymmetry between G1 and G2 is deliberate. At ≤2 mismatches the PAM model
is not worth trusting, so proximity alone fails the candidate. At 3 mismatches
all three conditions must hold together; requiring fewer would discard most
harmless candidates, since bindable PAMs are everywhere.

### The search region

TSS windows unioned with a cCRE registry, each padded. Promoters alone are not
enough — a dCas activator landing on an enhancer can drive transcription too. In
the reference run this union covered 818.3 Mb, about 30% of the mouse genome.

### Cross-check

The PAM-agnostic hit count is independently reproduced with `bowtie -v 3 -a`.
Two tools with different algorithms agreeing on the hit count is a cheap guard
against a malformed search pattern silently returning nothing.

## Stage 4 — selection

Ranking uses off-target quality only:

```
score = n_genome_hits            × 3
      + n_hits_bindable_pam      × 5
      + n_hits_regulatory        × 2
      + n_hits_within_mismatch   × 2
      + (7 − min_total_mismatch) × 4
      + max(0, −ddG − 1)         × 2
```

Lower is better. Folding energy appears twice by design: a hard gate in stage 1,
a graded penalty here.

Zero genome hits is a requirement rather than a tradeoff whenever supply allows
it. GC is handled by stratified quotas, not by a penalty term — penalising
distance from a target GC collapses the set onto a single composition instead of
spanning the library's range. An earlier version of the pipeline did exactly
that and had to be corrected.

## Thresholds are read off the data

`seed_scan.min_total_mismatch` is set from the observed distribution, not the literature.
Widening the search region from 90.6 Mb to 818.3 Mb shifted the median minimum
mismatch from 6 to 5; carrying the narrow-region threshold over would have left
a single candidate out of 3,113. Any change to the search region requires
re-deriving this threshold.

## Adapting to another nuclease

Three things move together and are all configuration.

**Where the PAM sits.** Cas12a reads its PAM 5′ of the protospacer, Cas9 3′ of
it. `nuclease.pam.side` flips the layout, which in turn decides which end the
seed is on — the seed is PAM-proximal by definition, so it follows the PAM
rather than being specified separately.

**Which PAMs count as bindable.** `nuclease.pam.bindable` is the set used by
gate G2; `also_scan` holds patterns that are scanned but not treated as
evidence of binding, including the all-N superset the gating pass uses.
Patterns may differ in length — each (PAM, spacer length) pair becomes its own
Cas-OFFinder run, because a single run fixes both.

**What the spacer is spliced into.** `architecture.junctions` lists the
contexts a spacer must stay clean across. A single-spacer sgRNA vector has one;
the two-spacer array in the reference run has four. An empty list turns the
junction checks and the folding gate off entirely, which is the right setting
when there is no scaffold to collide with.

Spacer length is a list rather than a value, so a library that mixes lengths is
handled in one pass. Length-sensitive comparisons stay within a length: Hamming
distance is not defined across lengths, and a readout of a different length is
already distinguishable from the guides it might otherwise be confused with.

## Resource behaviour

Measured, not estimated, because the two scanning steps behave differently and
only one of them sees the large files.

**The seed scan streams.** Scoring the reference run's real 2.44 GB output —
29,646,503 hit rows against 3,113 candidates — peaks at **12 MB** and takes
about three minutes. Memory is a function of the candidate count, not the hit
count: each hit updates a per-candidate summary and is discarded.

**The full scan accumulates**, at roughly **430 MB per million hits**, because
every hit is kept so the gates can be applied to it. This is irrelevant at the
intended operating point — a 23-mer at three mismatches hits a mammalian genome
tens of times, and the reference run's whole PAM-agnostic scan was 34 rows —
but hit counts grow combinatorially with the mismatch allowance. Raising
`genome_scan.max_mismatch` is what makes this step expensive, and the run warns
when it is holding more than two million hits.

The asymmetry is the useful thing to remember: the step handed gigabytes is the
one written to stream, and the step that accumulates is the one whose input is
small by construction.

## Crash safety

Scans write through a temporary file and are renamed into place on success. A
job killed partway through — wall time, a node going down — therefore leaves no
output rather than a truncated one. This matters more than it sounds: a
truncated scan has fewer hits, fewer hits read as fewer off-targets, and
candidates come back looking safer than they are. `run-scans` skips outputs
that already exist, so a file that looked finished but was not would quietly
propagate.

For the same reason, scoring refuses to run against a manifest with no matching
rows. Scoring zero scans is indistinguishable in its output from scanning
everything and finding nothing.
