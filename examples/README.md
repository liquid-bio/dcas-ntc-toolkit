# Examples

## `demo_spacers.csv`

Eight made-up spacers for trying `ntc screen` without any reference data:

```bash
ntc screen -c configs/encas12a_mcap_mm39.yaml examples/demo_spacers.csv -o report.csv
```

They are constructed to trip one rule each, so the report shows what each
failure looks like:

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

## No real sequences are distributed here

The control sets this tool was built for are unpublished, and the libraries they
were designed against are not ours to redistribute. Tests therefore generate
their own material; see `tests/test_against_reference_run.py` for how to re-run
the full comparison against a real design run you hold locally.
