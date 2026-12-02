"""Screen spacers that already exist against the same rules and gates.

Same engine as design, different entry point: instead of generating sequences
and keeping the survivors, this takes sequences someone already has -- an
existing control set, a vendor's proposal, a published library -- and reports
per sequence why each one would pass or fail.

A spacer only ever sees the junctions of the array position it is built into,
so a position may be supplied per sequence. With no position given, every
junction in the architecture is checked, which is the standard a newly designed
spacer must meet to be usable in either position.
"""
import csv
from collections import defaultdict

from .constraints import hamming
from .fold import fold, fold_inputs, worst_junction_ddg

SEQUENCE_COLUMNS = ("spacer", "sequence", "seq", "protospacer", "ntc23", "guide")
ID_COLUMNS = ("id", "name", "ntc_id", "control_id", "candidate_id", "guide_id")


def read_fasta(text):
    records, name, parts = [], None, []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if name is not None:
                records.append((name, "".join(parts)))
            header = line[1:].split()
            name, parts = (header[0] if header else f"seq{len(records) + 1}"), []
        else:
            parts.append(line)
    if name is not None:
        records.append((name, "".join(parts)))
    return [dict(id=n, spacer=s.upper(), position=None) for n, s in records]


def read_spacers(path, id_column=None, sequence_column=None):
    """Read spacers from FASTA, CSV, TSV, or a bare one-per-line list.

    Decoded as utf-8-sig: a spreadsheet export carries a byte-order mark, which
    would otherwise glue itself to the first column name and hide it.
    """
    with open(path, encoding="utf-8-sig") as fh:
        text = fh.read()
    lines = [l for l in text.splitlines() if l.strip()]
    if not lines:
        return []
    if lines[0].startswith(">"):
        return read_fasta(text)
    if "," not in lines[0] and "\t" not in lines[0]:
        return [dict(id=f"seq{i:03d}", spacer=l.strip().upper(), position=None)
                for i, l in enumerate(lines, 1)]

    delimiter = "\t" if "\t" in lines[0] else ","
    rows = list(csv.DictReader(lines, delimiter=delimiter))
    if not rows:
        raise SystemExit(f"{path} has a header but no rows")
    columns = list(rows[0])
    id_col = id_column or next(
        (c for c in columns if c.lower() in ID_COLUMNS), columns[0])
    seq_col = sequence_column or next(
        (c for c in columns if c.lower() in SEQUENCE_COLUMNS), None)
    if seq_col is None:
        raise SystemExit(
            f"no sequence column in {path}; expected one of "
            f"{', '.join(SEQUENCE_COLUMNS)}, found {', '.join(columns)}")
    return [dict(id=r[id_col], spacer=r[seq_col].strip().upper(),
                 position=r.get("position")) for r in rows]


def junctions_for(ruleset, position, position_map):
    """The junction subset a spacer at `position` actually sees.

    A blank position means "not stated", which is the same as not supplying the
    column: a half-filled position column is an ordinary thing to be handed.
    """
    if position is None or not position_map or not str(position).strip():
        return ruleset.junctions
    key = str(position).strip()
    if key not in position_map:
        raise SystemExit(
            f"position {key!r} is not in architecture.positions; "
            f"this config defines {', '.join(sorted(position_map))}")
    labels = set(position_map[key])
    return [j for j in ruleset.junctions if j[0] in labels]


def annotate_mutual_distance(rows):
    """Closest other spacer of the same length, for each row.

    One sweep per length group, updating both ends of each pair. The naive
    version rebuilt the comparison list for every row, which made screening a
    whole library quadratic in allocations as well as in comparisons.
    """
    by_length = defaultdict(list)
    for row in rows:
        by_length[len(row["spacer"])].append(row)

    for group in by_length.values():
        closest = [None] * len(group)
        for i in range(len(group)):
            left = group[i]["spacer"]
            for j in range(i + 1, len(group)):
                distance = hamming(left, group[j]["spacer"])
                if closest[i] is None or distance < closest[i]:
                    closest[i] = distance
                if closest[j] is None or distance < closest[j]:
                    closest[j] = distance
        for row, distance in zip(group, closest):
            row["mutual_distance"] = "" if distance is None else distance


def screen(entries, ruleset, library=None, ddg_min=None, report_mutual=True,
           position_map=None, rnafold="RNAfold", log=print):
    """-> rows with the sequence verdict and every metric behind it."""
    spacers = [e["spacer"] for e in entries]
    energies = fold(fold_inputs(spacers, ruleset.junctions), binary=rnafold) \
        if ruleset.junctions else {}

    rows = []
    for entry in entries:
        spacer = entry["spacer"]
        junctions = junctions_for(ruleset, entry.get("position"), position_map)
        bad = ruleset.violations(spacer, junctions=junctions)
        worst, where = worst_junction_ddg(spacer, junctions, energies) \
            if junctions else (0.0, "")
        if ddg_min is not None and worst <= ddg_min:
            bad.append(f"ddG={worst:.1f}")
        # An int means the index found something closer than the threshold;
        # ">=N" means nothing was, which is the passing case.
        nearest = library.nearest(spacer) if library else ""
        if isinstance(nearest, int) and nearest < library.min_distance:
            bad.append(f"library_distance={nearest}")
        rows.append(dict(
            id=entry["id"], spacer=spacer, length=len(spacer),
            position=entry.get("position") or "",
            gc_percent=round(ruleset.gc_percent(spacer), 1)
            if spacer and set(spacer) <= set("ACGT") else "",
            worst_junction_ddg=round(worst, 2), worst_junction=where,
            library_distance=nearest,
            sequence_verdict="PASS" if not bad else "FAIL",
            sequence_reasons="; ".join(bad)))

    if report_mutual:
        annotate_mutual_distance(rows)

    failed = sum(r["sequence_verdict"] == "FAIL" for r in rows)
    log(f"screened {len(rows)} spacers: {len(rows) - failed} PASS, {failed} FAIL")
    return rows
