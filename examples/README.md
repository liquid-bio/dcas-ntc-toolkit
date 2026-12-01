# Examples

Both files are made up. No real library or design sequence is distributed in
this repository.

## `demo_spacers.csv` — one rule per row

Eight spacers for trying `ntc screen` without any reference data:

```bash
ntc screen -c configs/encas12a_two_spacer_array.yaml examples/demo_spacers.csv -o report.csv
```

Each is constructed to trip one rule, so the report shows what each failure
looks like:

| id | what it demonstrates |
|---|---|
| `demo01` | passes everything |
| `demo02` | a BsaI site in the spacer |
| `demo03` | a four-base homopolymer |
| `demo04` | a six-base palindrome |
| `demo05` | clean on its own, but creates a tandem repeat across the DR2 junction |
| `demo06` | the same spacer at the other array position, where that junction does not exist — it passes |
| `demo07` | GC below the configured range |
| `demo08` | `TTTT`, which also counts as a homopolymer |

The `demo05` / `demo06` pair is the one worth looking at. It is the same
sequence twice, and the verdict differs only because a spacer abuts different
repeats depending on which position of the array it is cloned into.

## `demo_mixed_lengths.fa` — FASTA, several lengths at once

```bash
ntc screen -c configs/minimal.yaml examples/demo_mixed_lengths.fa -o report.csv
```

`minimal.yaml` allows 19–23 nt and declares no scaffold junctions, so this runs
without RNAfold. Each spacer is judged at its own length — GC is a fraction of
the actual length, not of a nominal one — and the 16-mer falls outside the
configured range and is rejected as `alphabet`.

Screening the same file against `encas12a_two_spacer_array.yaml`, which allows
only 23 nt, rejects everything shorter. That is the intended behaviour: the
allowed lengths are a property of the construct, not of the input file.
