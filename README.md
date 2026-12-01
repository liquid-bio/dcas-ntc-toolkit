# cas12a-ntc-toolkit

Design and screening of non-targeting control (NTC) spacers for CRISPR
activation screens.

For an activator, the off-target question is not whether a guide binds
somewhere in the genome. A catalytically dead Cas bound to the middle of an
intron does nothing. The question is whether it binds somewhere that changes
transcription. This toolkit therefore fails a candidate only when a near-match
is **close in sequence**, carries a **PAM the nuclease can bind**, and sits
**inside a regulatory region** — all three at once. Guides are not discarded for
seed-level similarity alone, because seed matches inside regulatory regions turn
out to be ubiquitous background for every guide (see
[docs/method.md](docs/method.md)).

Two workflows:

| Command | Question it answers |
|---|---|
| `ntc design` | Build me a set of N controls for this library and genome. |
| `ntc screen` | Here are spacers I already have — can I use them? |

Both run on the same rule engine, so a designed control and a purchased one are
held to the same standard.

## Install

```bash
pip install -e .
```

Python ≥3.9. The only Python dependency is PyYAML.

Two external tools are needed for the full pipeline and are not bundled:

- [ViennaRNA](https://www.tbi.univie.ac.at/RNA/) (`RNAfold`) — junction folding energy
- [Cas-OFFinder](https://github.com/snugel/cas-offinder) — genome-wide off-target search

`ntc screen` needs only RNAfold. `ntc design` needs both.

## Quick start

### Screening spacers you already have

```bash
ntc screen -c configs/encas12a_mcap_mm39.yaml examples/demo_spacers.csv -o report.csv
```

Input is a CSV with `id,spacer[,position]`, or a plain list of one spacer per
line. The report gives a verdict per spacer and names every rule that fired:

```
id,spacer,position,gc_pct,worst_junction_ddg,sequence_verdict,sequence_reasons
demo01,CAGCGATCCCATCTAAGGGATTC,1,52.2,0.0,PASS,
demo02,CAGGTCTCCCATCTAAGGGATTC,1,52.2,-3.2,FAIL,RE
demo07,ATAAATCCGAGTTTAATACTTTC,2,26.1,-0.0,FAIL,GC
```

`position` matters: a spacer in an array only ever abuts the repeats of the
position it is cloned into, so only those junctions are checked. Omit it and all
junctions are checked, which is the standard a new design must meet to be usable
in either position.

### Designing a new set

The off-target scans are long cluster jobs, so `design` is split into steps that
hand plain CSV to each other. Drive them with whatever scheduler you use.

```bash
CFG=configs/mine.yaml

# Phase 1 — random spacers that satisfy every sequence rule
ntc -c $CFG design generate -o phase1.csv

# Build the regulatory search region once per genome
ntc -c $CFG regions -o search_regions.txt

# Phase 2 — seed scan, ranks candidates by binding-level background
ntc -c $CFG design scan-input --mode seed --candidates phase1.csv --prefix seed
#   ... run cas-offinder on seed_in_*.txt ...
ntc -c $CFG design score-seed --candidates phase1.csv --outputs seed_out_*.tsv \
    -o phase2.csv --pass-out phase2_survivors.csv

# Phase 3 — full-length scan, gates, and selection
ntc -c $CFG design scan-input --mode full --candidates phase2_survivors.csv --prefix p3
#   ... run cas-offinder on p3_in_*.txt ...
ntc -c $CFG design finalize --candidates phase1.csv --seed-scores phase2.csv \
    --index p3_index.tsv --scan p3_out_NNNN.tsv --regions search_regions.txt \
    -o final.csv --all-out all_screened.csv
```

## Configuration

Everything nuclease-, genome- and library-specific lives in one YAML file.
Nothing in the package hardcodes a species, a vector, or a laboratory's library.
Start from [`configs/encas12a_mcap_mm39.yaml`](configs/encas12a_mcap_mm39.yaml),
which is annotated throughout.

The parts you are most likely to change:

```yaml
architecture:
  spacer_length: 23
  direct_repeats: {DR1: ..., DR2: ..., DR3: ...}   # your crRNA scaffold
nuclease:
  pam:
    side: 5prime                                   # 3prime for Cas9
    bindable: [TTYN, VTTV, TRTV]
  seed: {length: 10}
gates:
  pam_agnostic_max_mm: 2
  pam_compat_region_mm: 3
```

### What you must supply

Nothing in `reference:` ships with the package:

| Setting | What it is |
|---|---|
| `fasta` / `fasta_index` | Genome, plus any vector contigs you want flagged |
| `gtf` | Gene models, for TSS positions |
| `ccre_bed` | Optional cCRE registry; without it the region is TSS windows only |
| `vector_contigs` | Contig names that are plasmid rather than genome |
| `library_spacers` | Your real library spacers, one per line |

`library_spacers` is used for one rule: a control must stay at least
`distance.min_to_library` mismatches from every real guide, so sequencing error
cannot cause a control to be miscalled as a targeting guide. Leave it unset and
the rule is skipped with a warning.

## Thresholds are not transferable

The one number most worth re-deriving for your own data is
`phase2.min_region_total_mm`. It is read off the observed mismatch distribution,
not taken from the literature. In the reference run, widening the search region
from 90.6 Mb to 818.3 Mb moved the median minimum mismatch from 6 to 5; carrying
the old threshold across would have left one candidate standing out of 3,113.
Change the search region and you must re-derive the threshold.

## Tests

```bash
pytest tests/
```

Tests generate their own sequences. No real library or design sequence is
distributed with this repository, so the suite covers behaviour rather than
replaying a stored result: each sequence rule firing on exactly what it should,
the three off-target conditions being required together, the library-distance
index being exact at its pigeonhole boundary, and selection honouring the
zero-hit requirement and the GC quota.

The pipeline was validated bit-exactly against the private run it was extracted
from — 3,113 phase 1 spacers in the same order with identical GC and folding
values, and the same 100 selected controls with the same identifiers and
scores. Those checks ship in
[`tests/test_against_reference_run.py`](tests/test_against_reference_run.py)
and skip unless pointed at the data:

```bash
NTC_REFERENCE_RUN=/path/to/run pytest tests/test_against_reference_run.py
```

Tests needing RNAfold skip themselves when it is absent.

## What this does not do

- It does not score on-target activation. Controls are meant not to work; for
  targeting guides use an activation-efficiency predictor.
- It does not model chromatin state. A site is judged by position and PAM, not
  by whether it is accessible in your cell type.
- It does not design cloning oligos, barcodes, or vectors.

## License

MIT. See [LICENSE](LICENSE).
