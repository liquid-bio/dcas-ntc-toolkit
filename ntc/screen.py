"""Screen spacers that already exist against the same rules and gates.

Same engine as design, different entry point: instead of generating sequences
and keeping the survivors, this takes sequences someone already has -- an
existing control set, a vendor's proposal, a published library -- and reports
per-sequence why each one would pass or fail.

A spacer only ever sees the junctions of the array position it is built into,
so a position may be supplied per sequence. With no position given, every
junction in the architecture is checked, which is the standard a newly designed
spacer must meet to be usable in either position.
"""
from .constraints import hamming
from .fold import contexts, fold, worst_ddg


def read_spacers(path, id_col=None, seq_col=None):
    """Read id,sequence[,position] from CSV/TSV, or one bare sequence per line."""
    import csv
    with open(path) as fh:
        text = fh.read()
    lines = [l for l in text.splitlines() if l.strip()]
    if "," not in lines[0] and "\t" not in lines[0]:
        return [dict(id=f"seq{i:03d}", spacer=l.strip().upper(), position=None)
                for i, l in enumerate(lines, 1)]
    delim = "\t" if "\t" in lines[0] else ","
    rows = list(csv.DictReader(lines, delimiter=delim))
    cols = list(rows[0])
    idc = id_col or cols[0]
    seqc = seq_col or next(c for c in cols
                           if c.lower() in ("spacer", "sequence", "seq", "ntc23"))
    return [dict(id=r[idc], spacer=r[seqc].strip().upper(),
                 position=r.get("position")) for r in rows]


def junctions_for(ruleset, position, position_map):
    """Junction subset a spacer at `position` actually sees."""
    if position is None or not position_map:
        return ruleset.junctions
    labels = set(position_map[str(position)])
    return [j for j in ruleset.junctions if j[0] in labels]


def screen(entries, ruleset, library=None, ddg_min=None, min_mutual=None,
           position_map=None, rnafold="RNAfold", log=print):
    """-> rows with the sequence verdict and every metric behind it."""
    spacers = [e["spacer"] for e in entries]
    mfe = fold(contexts(spacers, ruleset.junctions), binary=rnafold)

    rows = []
    for e in entries:
        s = e["spacer"]
        js = junctions_for(ruleset, e.get("position"), position_map)
        bad = ruleset.check(s, junctions=js)
        worst, where = worst_ddg(s, js, mfe)
        if ddg_min is not None and worst <= ddg_min:
            bad.append(f"ddG={worst:.1f}")
        d_lib = min((hamming(s, t) for t in library.spacers), default="") \
            if library else ""
        if library and d_lib != "" and d_lib < library.min_distance:
            bad.append(f"d_library={d_lib}")
        rows.append(dict(
            id=e["id"], spacer=s, position=e.get("position") or "",
            gc_pct=round(ruleset.gc_pct(s), 1),
            worst_junction_ddg=round(worst, 2), worst_junction=where,
            d_library=d_lib,
            sequence_verdict="PASS" if not bad else "FAIL",
            sequence_reasons="; ".join(bad),
        ))

    if min_mutual is not None:
        for i, a in enumerate(rows):
            others = [b for j, b in enumerate(rows) if j != i]
            a["d_mutual"] = min((hamming(a["spacer"], b["spacer"])
                                 for b in others), default="")

    n_fail = sum(r["sequence_verdict"] == "FAIL" for r in rows)
    log(f"screened {len(rows)} spacers: {len(rows) - n_fail} PASS, {n_fail} FAIL")
    return rows
