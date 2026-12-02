# dcas-ntc-toolkit

Design and screening of non-targeting control (NTC) spacers for dCas effector
screens — CRISPRa, CRISPRi, or anything else where a catalytically dead Cas is
recruited rather than cutting.

For an effector, the off-target question is not whether a guide binds somewhere
in the genome. A dCas parked in the middle of an intron does nothing. The
question is whether it binds somewhere that changes transcription. A candidate
is therefore failed only when a near-match is **close in sequence**, carries a
**PAM the nuclease can bind**, and sits **inside a regulatory region** — all
three at once. Guides are not discarded for seed-level similarity alone,
because seed matches inside regulatory regions turn out to be ubiquitous
background for every guide (see [docs/method.md](docs/method.md)).

Two workflows:

| Command | Question it answers |
|---|---|
| `ntc design` | Build me a set of N controls for this library and genome. |
| `ntc screen` | Here are spacers I already have — can I use them? |

Both run on the same rule engine, so a designed control and a purchased one are
held to the same standard.

## Status

**Version 0.2.0 — early, actively developed. Interfaces, config keys and output
column names may change between versions without a deprecation period.** Pin a
commit if you depend on them.

If you hit something wrong, please open an issue — a failing input is more
useful than a workaround.

## Install

```bash
pip install git+https://github.com/liquid-bio/dcas-ntc-toolkit.git
```

Or clone first, which also gets you the examples and the test suite:

```bash
git clone https://github.com/liquid-bio/dcas-ntc-toolkit.git
cd dcas-ntc-toolkit
pip install .            # -e instead, if you mean to change the code
```

Python ≥3.9, and PyYAML is the only Python dependency.

The configs travel with the package, so an installed copy needs nothing else
to start from:

```bash
ntc config                          # list what ships
ntc config minimal > my.yaml        # copy one out, edit, pass it with -c
```

`-c` takes either a path or the bare name of a bundled config.

Two external tools are needed for the full pipeline and are not bundled:

- [ViennaRNA](https://www.tbi.univie.ac.at/RNA/) (`RNAfold`) — junction folding energy
- [Cas-OFFinder](https://github.com/snugel/cas-offinder) — genome-wide off-target search

```bash
conda install -c bioconda viennarna cas-offinder
```

`ntc screen` needs RNAfold only when the architecture has scaffold junctions to
fold; with `junctions: []` it needs neither.

## Quick start

### Screening spacers you already have

```bash
ntc screen -c encas12a_two_spacer_array my_spacers.csv -o report.csv
```

Input can be FASTA, CSV, TSV, or a bare list of one spacer per line. Lengths may
be mixed; each spacer is judged at its own length. The report gives a verdict
per spacer and names every rule that fired:

```
id,spacer,length,position,gc_percent,worst_junction_ddg,sequence_verdict,sequence_reasons
demo01,CAGCGATCCCATCTAAGGGATTC,23,1,52.2,0.0,PASS,
demo02,CAGGTCTCCCATCTAAGGGATTC,23,1,52.2,-3.2,FAIL,RE
demo07,ATAAATCCGAGTTTAATACTTTC,23,2,26.1,-0.0,FAIL,GC
```

`position` matters: a spacer in an array only abuts the repeats of the position
it is cloned into, so only those junctions are checked. Omit it and all
junctions are checked, which is the standard a new design must meet to be
usable in either position.

### Designing a new set

A Cas-OFFinder run fixes one PAM pattern and one spacer length, so `scan-input`
writes one input file per combination together with a manifest. Later steps read
the manifest instead of guessing how each output should be parsed. The scans are
long cluster jobs, so the steps exchange plain CSV and any scheduler can drive
them.

```bash
CFG=encas12a_two_spacer_array    # a bundled name, or a path to your own copy

# Sequence rules and junction folding
ntc -c $CFG design generate -o candidates.csv

# Build the regulatory search region once per genome
ntc -c $CFG regions -o search_regions.txt

# Seed scan: ranks candidates by binding-level background
ntc -c $CFG design scan-input --mode seed --candidates candidates.csv --prefix scan
ntc -c $CFG design run-scans --manifest scan_seed_manifest.tsv   # or your own scheduler
ntc -c $CFG design score-seed --candidates candidates.csv --manifest scan_seed_manifest.tsv \
    -o seed_scores.csv --pass-out survivors.csv

# Full-length scan, gates, and selection
ntc -c $CFG design scan-input --mode full --candidates survivors.csv --prefix scan
ntc -c $CFG design run-scans --manifest scan_full_manifest.tsv
ntc -c $CFG design finalize --candidates candidates.csv --seed-scores seed_scores.csv \
    --index scan_full_index.tsv --manifest scan_full_manifest.tsv \
    --regions search_regions.txt -o controls.csv --all-out all_screened.csv
```

`run-scans` is a convenience that shells out to Cas-OFFinder row by row. On a
cluster you will usually submit the manifest rows yourself instead.

## Configuration

Everything nuclease-, genome- and library-specific lives in one YAML file.
Nothing in the package hardcodes a species, a vector, or a laboratory's library.

| Config | What it is |
|---|---|
| [`encas12a_two_spacer_array`](ntcdesign/configs/encas12a_two_spacer_array.yaml) | The validated reference setup: 5′ PAM, 23 nt, four array junctions |
| [`spcas9_single_spacer`](ntcdesign/configs/spcas9_single_spacer.yaml) | 3′ PAM, 20 nt, one sgRNA scaffold junction |
| [`minimal`](ntcdesign/configs/minimal.yaml) | Sequence rules only — no scaffold, mixed lengths, no RNAfold |

`ntc config <name>` prints any of them; edit the copy and pass it with `-c`.

The parts you are most likely to change:

```yaml
architecture:
  spacer_lengths: [23]                             # a list; mixed lengths are fine
  direct_repeats: {DR1: ..., DR2: ...}             # your scaffold
  junctions: [{label: DR1_spacer, left: DR1}]      # empty list = no scaffold checks
nuclease:
  pam:
    side: 5prime                                   # 3prime for Cas9
    bindable: [TTYN, VTTV, TRTV]                   # patterns may differ in length
  seed_length: 10
gates:
  any_pam_max_mismatch: 2
  regulatory_mismatch: 3
```

### What you must supply

Nothing under `reference:` ships with the package:

| Setting | What it is |
|---|---|
| `fasta` / `fasta_index` | Genome, plus any vector contigs you want flagged |
| `annotation` | Gene models for TSS positions — GTF or GFF3 |
| `ccre_bed` | Optional cCRE registry; without it the region is TSS windows only |
| `region_bed` | Optional: use this BED as the search region and skip building one |
| `vector_contigs` | Contig names that are plasmid rather than genome |
| `library_spacers` | Your real library spacers, one per line |

`library_spacers` drives one rule: a control must stay at least
`distance.min_to_library` mismatches from every real guide of the same length,
so sequencing error cannot cause a control to be miscalled as a targeting
guide. Leave it unset and the rule is skipped with a warning.

The reported `library_distance` is an exact count when it falls below that
threshold, and `>=N` otherwise. Only the first range changes a verdict, and
resolving an exact figure for the rest meant scanning the whole library for
every spacer — against five thousand guides that cost more than the rest of
the screen together.

## Thresholds are not transferable

The number most worth re-deriving for your own data is
`seed_scan.min_total_mismatch`. It is read off the observed mismatch
distribution, which `score-seed` prints, not taken from the literature. In the
reference run, widening the search region from 90.6 Mb to 818.3 Mb moved the
median minimum mismatch from 6 to 5; carrying the old threshold across would
have left one candidate standing out of 3,113. Change the search region and you
must re-derive the threshold.

## Tests

```bash
pytest tests/
```

Tests generate their own sequences. No real library or design sequence is
distributed with this repository, so the suite covers behaviour rather than
replaying a stored result: each sequence rule firing on exactly what it should,
the three off-target conditions being required together, scans staying matched
to their own PAM length and spacer length, the library-distance index being
exact at its pigeonhole boundary, and selection honouring the zero-hit
requirement and the GC quota.

The pipeline was validated bit-exactly against the private run it was extracted
from — 3,113 candidates in the same order with identical GC and folding values,
and the same 100 selected controls with the same ranking scores. Those checks
ship in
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
