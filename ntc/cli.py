"""Command line interface.

Two workflows: `design` builds a new control set, `screen` judges one you
already have. `design` is split into steps because the off-target scans are
long cluster jobs that run between them -- the steps write and read plain CSV,
so they can be driven by any scheduler.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

from . import config as cfg
from . import design, offtarget, regions, screen
from .constraints import hamming


def write_csv(path, rows, cols=None):
    if not rows:
        print(f"nothing to write to {path}")
        return
    cols = cols or list(rows[0])
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


SPACER_COLUMNS = ("spacer", "sequence", "seq", "ntc23", "protospacer")


def read_csv(path):
    """Read a CSV, normalising whatever the spacer column is called to `spacer`."""
    with open(path) as fh:
        rows = list(csv.DictReader(fh))
    if rows and "spacer" not in rows[0]:
        col = next((c for c in rows[0] if c.lower() in SPACER_COLUMNS), None)
        if col:
            for r in rows:
                r["spacer"] = r[col]
    return rows


def load_library(c, ruleset):
    path = c.path("reference.library_spacers")
    if not path or not Path(path).exists():
        print("no library_spacers configured -- skipping the library-distance rule")
        return None
    seqs = [l.strip().upper() for l in open(path) if l.strip()]
    seqs = [s for s in seqs if len(s) == ruleset.spacer_length]
    print(f"library spacers: {len(seqs)}")
    return design.LibraryDistance(seqs, ruleset.spacer_length,
                                  c["distance.min_to_library"])


# ---- regions ----------------------------------------------------------------
def cmd_regions(args):
    c = cfg.load(args.config)
    out = args.out or "search_regions.txt"
    r = regions.build(
        gtf=c.path("reference.gtf"), fai=c.path("reference.fasta_index"),
        ccre_bed=c.path("reference.ccre_bed"),
        upstream=c["region.tss_upstream"], downstream=c["region.tss_downstream"],
        ccre_pad=c["region.ccre_pad"])
    total = regions.write(r, out)
    print(f"merged regions: {len(r)}\ntotal bases   : {total / 1e6:.1f} Mb")


# ---- design -----------------------------------------------------------------
def cmd_design_generate(args):
    c = cfg.load(args.config)
    rs = c.ruleset()
    rows, _ = design.generate(
        rs, n_target=args.n or c["design.n_candidates"],
        seed=args.seed if args.seed is not None else c["design.random_seed"],
        library=load_library(c, rs), min_mutual=c["distance.min_mutual"],
        ddg_min=c["rules.junction_ddg_min"], rnafold=c.get("tools.rnafold", "RNAfold"))
    write_csv(args.out, rows, ["cand_id", "spacer", "gc_pct",
                               "worst_junction_ddg", "worst_junction"])


def architecture(c):
    pams = c["nuclease.pam.bindable"]
    return offtarget.Architecture(
        spacer_length=c["architecture.spacer_length"],
        pam_length=len(pams[0]), pam_side=c["nuclease.pam.side"],
        seed_length=c["nuclease.seed.length"])


def cmd_design_scan_input(args):
    c = cfg.load(args.config)
    arch = architecture(c)
    rows = read_csv(args.candidates)
    spacers = {r["cand_id"]: r["spacer"] for r in rows}
    target = args.target or str(c.path("reference.fasta"))
    prefix = Path(args.prefix)

    if args.mode == "seed":
        seeds = sorted({arch.seed_of(s) for s in spacers.values()})
        for pam in c["nuclease.pam.bindable"]:
            offtarget.write_input(
                f"{prefix}_in_{pam}.txt", target, arch.pattern(pam),
                [(arch.seed_query(s), c["phase2.seed_mismatch"]) for s in seeds])
        print(f"candidates {len(spacers)}, distinct seeds {len(seeds)}")
    else:
        pams = list(c["nuclease.pam.bindable"]) + c.get("nuclease.pam.extra", [])
        for pam in pams:
            offtarget.write_input(
                f"{prefix}_in_{pam}.txt", target, arch.pattern(pam),
                [(arch.full_query(s), c["phase3.max_mismatch"])
                 for s in sorted(set(spacers.values()))])
        print(f"candidates {len(spacers)}, PAM patterns {pams}")

    with open(f"{prefix}_index.tsv", "w") as fh:
        for cid, s in spacers.items():
            fh.write(f"{cid}\t{s}\t{arch.seed_of(s)}\n")


def cmd_design_score_seed(args):
    c = cfg.load(args.config)
    arch = architecture(c)
    spacers = {r["cand_id"]: r["spacer"] for r in read_csv(args.candidates)}
    out = offtarget.score_seed_scan(
        args.outputs, arch, spacers, windowed=not args.whole_genome,
        max_total_mm=c["phase2.max_total_mm"])
    rows = [dict(cand_id=cid, spacer=spacers[cid], **v) for cid, v in out.items()]
    rows.sort(key=lambda r: (-r["min_total_mm"], r["n_le_max"]))
    write_csv(args.out, rows)
    floor = args.min_mm if args.min_mm is not None else c["phase2.min_region_total_mm"]
    kept = [r for r in rows if r["min_total_mm"] >= floor]
    print(f"at >= {floor} mismatches: {len(kept)} of {len(rows)} candidates")
    print("   distribution:",
          dict(sorted(Counter(r["min_total_mm"] for r in rows).items())))
    if args.pass_out:
        write_csv(args.pass_out, kept)


def cmd_design_finalize(args):
    c = cfg.load(args.config)
    rs, arch = c.ruleset(), architecture(c)
    phase1 = {r["spacer"]: r for r in read_csv(args.candidates)}
    phase2 = {r["cand_id"]: r for r in read_csv(args.seed_scores)}

    idx = dict(l.split()[:2] for l in open(args.index))
    seq2id = {v: k for k, v in idx.items()}
    region_index = regions.RegionIndex(regions.read(args.regions))
    gtf = c.path("reference.gtf")
    tss_index = regions.TssIndex(regions.read_tss(gtf)) if gtf else None
    print(f"search region: {region_index.n_intervals()} intervals")

    hits = offtarget.collect_hits(
        args.scan, arch, seq2id, region_index,
        bindable=c["nuclease.pam.bindable"],
        vector_contigs=set(c.get("reference.vector_contigs", [])),
        tss_index=tss_index)

    rows = []
    for cid, seq in sorted(idx.items()):
        h = hits[cid]
        bad = offtarget.apply_gates(
            seq, h, rs,
            pam_agnostic_max_mm=c["gates.pam_agnostic_max_mm"],
            pam_compat_region_mm=c["gates.pam_compat_region_mm"],
            fail_on_vector=c["gates.fail_on_vector_hit"])
        p1, p2 = phase1[seq], phase2[cid]
        rows.append(dict(
            cand_id=cid, spacer=seq, fail_reasons="; ".join(bad),
            verdict="FAIL" if bad else "PASS", gc_pct=p1["gc_pct"],
            worst_junction_ddg=float(p1["worst_junction_ddg"]),
            region_min_total_mm=int(p2["min_total_mm"]),
            region_n_le_max=int(p2["n_le_max"]),
            genome_hits=len(h),
            hits_compat=sum(1 for x in h
                            if x["mm"] == c["gates.pam_compat_region_mm"] and x["compat"]),
            hits_in_region=sum(1 for x in h if x["zone"] == "in_region")))

    print(f"passed all gates: {sum(r['verdict'] == 'PASS' for r in rows)} / {len(rows)}")
    final = design.select(
        rows, n_final=args.n or c["select.n_final"],
        gc_quota={str(k): v for k, v in c["select.gc_quota"].items()},
        weights=c["select.weights"],
        require_zero_hits=c["select.require_zero_genome_hits"])

    dself = min(hamming(a["spacer"], b["spacer"])
                for i, a in enumerate(final) for b in final[i + 1:])
    print(f"final n={len(final)}, mutual Hamming min {dself}")
    write_csv(args.out, final,
              ["ntc_id", "cand_id", "spacer", "gc_pct", "rank_score",
               "region_min_total_mm", "region_n_le_max", "genome_hits",
               "hits_compat", "hits_in_region", "worst_junction_ddg"])
    if args.all_out:
        write_csv(args.all_out, rows)


# ---- screen -----------------------------------------------------------------
def cmd_screen(args):
    c = cfg.load(args.config)
    rs = c.ruleset()
    entries = screen.read_spacers(args.spacers)
    rows = screen.screen(
        entries, rs, library=load_library(c, rs),
        ddg_min=c["rules.junction_ddg_min"],
        min_mutual=c["distance.min_mutual"],
        position_map=c.get("architecture.positions"),
        rnafold=c.get("tools.rnafold", "RNAfold"))
    write_csv(args.out, rows)


# ---- entry point ------------------------------------------------------------
def main(argv=None):
    p = argparse.ArgumentParser(
        prog="ntc",
        description="Design and screen non-targeting control spacers for "
                    "CRISPR activation screens.",
        epilog="design builds a new control set; screen judges spacers you "
               "already have. Both use the same rules and gates.")
    p.add_argument("-c", "--config", required=True, help="YAML config")
    sub = p.add_subparsers(dest="cmd", required=True)

    r = sub.add_parser("regions", help="build the TSS U cCRE search region")
    r.add_argument("-o", "--out")
    r.set_defaults(func=cmd_regions)

    d = sub.add_parser("design", help="design a new control set")
    ds = d.add_subparsers(dest="step", required=True)

    g = ds.add_parser("generate", help="phase 1: sequence rules and folding")
    g.add_argument("-o", "--out", required=True)
    g.add_argument("-n", type=int)
    g.add_argument("--seed", type=int)
    g.set_defaults(func=cmd_design_generate)

    s = ds.add_parser("scan-input", help="write Cas-OFFinder input files")
    s.add_argument("--mode", choices=("seed", "full"), required=True)
    s.add_argument("--candidates", required=True)
    s.add_argument("--prefix", required=True)
    s.add_argument("--target", help="override the reference the scan runs on")
    s.set_defaults(func=cmd_design_scan_input)

    sc = ds.add_parser("score-seed", help="phase 2: rank by seed-scan background")
    sc.add_argument("--candidates", required=True)
    sc.add_argument("--outputs", nargs="+", required=True)
    sc.add_argument("--whole-genome", action="store_true",
                    help="scan ran on whole contigs, not extracted windows")
    sc.add_argument("-o", "--out", required=True)
    sc.add_argument("--pass-out", help="write only the candidates above the floor")
    sc.add_argument("--min-mm", type=int,
                    help="override phase2.min_region_total_mm; set it from the "
                         "distribution this step prints, not from a fixed value")
    sc.set_defaults(func=cmd_design_score_seed)

    f = ds.add_parser("finalize", help="phase 3: apply gates and select")
    f.add_argument("--candidates", required=True)
    f.add_argument("--seed-scores", required=True)
    f.add_argument("--index", required=True)
    f.add_argument("--scan", required=True, help="PAM-agnostic full-scan output")
    f.add_argument("--regions", required=True)
    f.add_argument("-n", type=int)
    f.add_argument("-o", "--out", required=True)
    f.add_argument("--all-out")
    f.set_defaults(func=cmd_design_finalize)

    w = sub.add_parser("screen", help="judge spacers you already have")
    w.add_argument("spacers")
    w.add_argument("-o", "--out", required=True)
    w.set_defaults(func=cmd_screen)

    args = p.parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    sys.exit(main())
