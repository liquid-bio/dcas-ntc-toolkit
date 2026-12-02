"""Command line interface.

Two workflows: `design` builds a new control set, `screen` judges one you
already have. `design` is split into steps because the off-target scans are
long cluster jobs that run between them -- the steps exchange plain CSV, so any
scheduler can drive them.

A Cas-OFFinder run fixes one PAM pattern and one spacer length, so `scan-input`
writes one input file per combination plus a manifest. Later steps read the
manifest rather than guessing how each output should be parsed.
"""
import argparse
import csv
import sys
from collections import Counter
from pathlib import Path

from . import config as cfg
from . import design, offtarget, regions, screen
from .constraints import hamming

MANIFEST_COLUMNS = ["mode", "pam", "spacer_length", "input", "output"]


def write_csv(path, rows, columns=None):
    if not rows:
        print(f"nothing to write to {path}")
        return
    columns = columns or list(rows[0])
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path} ({len(rows)} rows)")


def read_csv(path):
    """Read a CSV, normalising whatever the sequence column is called."""
    with open(path, encoding="utf-8-sig") as fh:
        rows = list(csv.DictReader(fh))
    if rows and "spacer" not in rows[0]:
        found = next((c for c in rows[0]
                      if c.lower() in screen.SEQUENCE_COLUMNS), None)
        if found:
            for row in rows:
                row["spacer"] = row[found]
    return rows


def _mapping(pairs, path):
    """Build id -> spacer, refusing to let a repeated id swallow a candidate."""
    mapping = {}
    for name, spacer in pairs:
        if name in mapping and mapping[name] != spacer:
            raise SystemExit(
                f"{path}: id {name!r} appears twice with different spacers. "
                f"Identifiers have to be unique, or candidates disappear "
                f"silently when they are keyed by id.")
        mapping[name] = spacer
    if len(mapping) != len(pairs):
        print(f"   note: {len(pairs) - len(mapping)} duplicate rows in {path}")
    return mapping


def read_spacer_map(path):
    """candidate_id -> spacer, from a CSV or a two-column TSV."""
    if str(path).endswith((".tsv", ".txt")):
        pairs = []
        with open(path, encoding="utf-8-sig") as fh:
            for number, line in enumerate(fh, 1):
                if not line.strip():
                    continue
                fields = line.split()
                if len(fields) < 2:
                    raise SystemExit(
                        f"{path}:{number}: expected 'id<TAB>spacer', got {line!r}")
                pairs.append((fields[0], fields[1]))
        return _mapping(pairs, path)
    rows = read_csv(path)
    if not rows:
        raise SystemExit(
            f"{path} has no rows. An earlier step may have filtered everything "
            f"out -- check the counts it printed.")
    key = next((c for c in rows[0] if c.lower() in screen.ID_COLUMNS),
               list(rows[0])[0])
    if "spacer" not in rows[0]:
        raise SystemExit(
            f"no sequence column in {path}; expected one of "
            f"{', '.join(screen.SEQUENCE_COLUMNS)}, found "
            f"{', '.join(rows[0])}")
    return _mapping([(r[key], r["spacer"]) for r in rows], path)


def load_library(config):
    path = config.path("reference.library_spacers")
    if not path or not Path(path).exists():
        print("no library_spacers configured -- skipping the library-distance rule")
        return None
    spacers = [l.strip().upper() for l in open(path) if l.strip()]
    library = design.LibraryDistance(spacers, config["distance.min_to_library"])
    print(f"library spacers: {len(library)}")
    return library


def write_manifest(path, rows):
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=MANIFEST_COLUMNS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    print(f"wrote {path} ({len(rows)} scans)")


def read_manifest(path, mode=None):
    with open(path) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t")]
    return [r for r in rows if mode is None or r["mode"] == mode]


def layouts_from_manifest(nuclease, rows, require_output=True, mode=""):
    """-> [(output path, ScanLayout)] for the rows whose output exists.

    An empty result is refused rather than returned. Scoring nothing looks like
    scoring everything and finding no off-target at all: every candidate comes
    back with the no-hit sentinel and passes.
    """
    if not rows:
        raise SystemExit(
            f"the manifest has no {mode or 'matching'} rows. Scoring zero scans "
            f"would report every candidate as having no off-target at all. "
            f"Check that --manifest points at the file scan-input wrote for "
            f"this step.")
    out = []
    for row in rows:
        path = Path(row["output"])
        if not path.exists():
            if require_output:
                raise SystemExit(
                    f"missing scan output {path}\n"
                    f"run: cas-offinder {row['input']} C {row['output']}")
            continue
        out.append((path, nuclease.scan(row["pam"], int(row["spacer_length"]))))
    if not out:
        raise SystemExit("none of the manifest's scan outputs exist yet")
    return out


# ---- config -----------------------------------------------------------------
def cmd_config(args):
    """Print a bundled config, so an installed copy can be edited without the
    repository checked out."""
    if args.name is None:
        print("configs that ship with the package:")
        for name in cfg.bundled():
            print(f"  {name}")
        print("\nntc config <name> > my.yaml   # then edit and pass with -c")
        return
    print(cfg.resolve(args.name).read_text(), end="")


# ---- regions ----------------------------------------------------------------
def cmd_regions(args):
    config = cfg.load(args.config)
    region_bed = config.path("reference.region_bed")
    if region_bed:
        built = regions.merge(regions.read_bed(region_bed))
        print(f"using reference.region_bed directly: {region_bed}")
    else:
        built = regions.build_search_regions(
            fai=config.require("reference.fasta_index", "needed for contig lengths"),
            annotation=config.path("reference.annotation"),
            ccre_bed=config.path("reference.ccre_bed"),
            upstream=config["search_region.tss_upstream"],
            downstream=config["search_region.tss_downstream"],
            ccre_pad=config["search_region.ccre_pad"],
            gene_features=config.gene_features())
    total = regions.write_regions(built, args.out)
    print(f"merged intervals: {len(built)}\ntotal bases     : {total / 1e6:.1f} Mb")


# ---- design -----------------------------------------------------------------
def cmd_generate(args):
    config = cfg.load(args.config)
    # --length has to reach the rules too, or every spacer of the new length is
    # rejected for having the wrong one and the run silently produces nothing.
    ruleset = config.ruleset(spacer_lengths=args.length or None)
    rows, _ = design.generate(
        ruleset,
        n_target=args.n or config["generate.target_candidates"],
        seed=args.seed if args.seed is not None else config["generate.random_seed"],
        library=load_library(config),
        min_mutual=config["distance.min_mutual"],
        ddg_min=config["rules.junction_ddg_min"],
        lengths=args.length or None,
        rnafold=config.get("tools.rnafold", "RNAfold"))
    if not rows:
        raise SystemExit(
            "no candidate survived generation, so nothing was written. Loosen "
            "the sequence rules, widen rules.gc, or raise generate."
            "target_candidates.")
    write_csv(args.out, rows, ["candidate_id", "spacer", "length", "gc_percent",
                               "worst_junction_ddg", "worst_junction"])


def cmd_scan_input(args):
    config = cfg.load(args.config)
    nuclease = config.nuclease()
    spacers = read_spacer_map(args.candidates)
    target = args.target or str(config.require(
        "reference.fasta", "the sequence Cas-OFFinder scans"))
    prefix = Path(args.prefix)
    by_length = offtarget.group_by_length(spacers)
    print(f"candidates {len(spacers)}, lengths "
          f"{ {n: len(v) for n, v in sorted(by_length.items())} }")

    pams = nuclease.bindable_pams if args.mode == "seed" else nuclease.all_pams
    mismatch = (config["seed_scan.seed_mismatch"] if args.mode == "seed"
                else config["genome_scan.max_mismatch"])

    manifest = []
    for pam in pams:
        for length, here in sorted(by_length.items()):
            layout = nuclease.scan(pam, length)
            if args.mode == "seed":
                queries = [(layout.seed_query(s), mismatch) for s in
                           sorted({layout.seed_of(x) for x in here.values()})]
            else:
                queries = [(layout.full_query(s), mismatch)
                           for s in sorted(set(here.values()))]
            infile = f"{prefix}_{args.mode}_{pam}_{length}.in"
            outfile = f"{prefix}_{args.mode}_{pam}_{length}.tsv"
            offtarget.write_input(infile, target, layout.pattern, queries)
            manifest.append(dict(mode=args.mode, pam=pam, spacer_length=length,
                                 input=infile, output=outfile))

    if not manifest:
        raise SystemExit("no scans to write -- check that the candidate file "
                         "has spacers and the config lists PAM patterns")
    write_manifest(f"{prefix}_{args.mode}_manifest.tsv", manifest)
    with open(f"{prefix}_{args.mode}_index.tsv", "w") as fh:
        for name, spacer in spacers.items():
            fh.write(f"{name}\t{spacer}\n")
    print(f"\nrun each scan, for example:\n"
          f"  cas-offinder {manifest[0]['input']} C {manifest[0]['output']}")


def cmd_run_scans(args):
    config = cfg.load(args.config)
    binary = config.get("tools.cas_offinder", "cas-offinder")
    for row in read_manifest(args.manifest, mode=args.mode):
        if Path(row["output"]).exists() and not args.force:
            print(f"skip {row['output']} (exists)")
            continue
        print(f"cas-offinder {row['input']} {args.device} {row['output']}")
        offtarget.run(row["input"], row["output"], device=args.device,
                      binary=binary)


def cmd_score_seed(args):
    config = cfg.load(args.config)
    nuclease = config.nuclease()
    spacers = read_spacer_map(args.candidates)
    outputs = layouts_from_manifest(
        nuclease, read_manifest(args.manifest, mode="seed"), mode="seed")
    print(f"scoring {len(outputs)} scan outputs")

    scored = offtarget.score_seed_scan(
        outputs, spacers, windowed=not args.whole_genome,
        max_total_mismatch=config["seed_scan.max_total_mismatch"])
    rows = [dict(candidate_id=name, spacer=spacers[name], **values)
            for name, values in scored.items()]
    rows.sort(key=lambda r: (-r["min_total_mismatch"], r["n_hits_within_mismatch"]))
    write_csv(args.out, rows)

    floor = args.min_mismatch if args.min_mismatch is not None \
        else config["seed_scan.min_total_mismatch"]
    kept = [r for r in rows if r["min_total_mismatch"] >= floor]
    print("distribution:",
          dict(sorted(Counter(r["min_total_mismatch"] for r in rows).items())))
    print(f"at >= {floor} mismatches: {len(kept)} of {len(rows)} candidates")
    if args.pass_out:
        write_csv(args.pass_out, kept)


def cmd_finalize(args):
    config = cfg.load(args.config)
    ruleset, nuclease = config.ruleset(), config.nuclease()
    phase1 = {r["spacer"]: r for r in read_csv(args.candidates)}
    seed_scores = {r["candidate_id"]: r for r in read_csv(args.seed_scores)}
    spacers = read_spacer_map(args.index)

    rows = read_manifest(args.manifest, mode="full")
    agnostic = [r for r in rows if set(r["pam"]) == {"N"}]
    outputs = layouts_from_manifest(nuclease, agnostic or rows, mode="full")
    print(f"gating on {len(outputs)} PAM-agnostic scan outputs")

    region_index = regions.RegionIndex(regions.read_regions(args.regions))
    annotation = config.path("reference.annotation")
    tss_index = regions.TssIndex(
        regions.read_tss(annotation, features=config.gene_features())) \
        if annotation else None
    print(f"search region: {region_index.n_intervals()} intervals, "
          f"{region_index.n_bases() / 1e6:.1f} Mb")

    hits = offtarget.collect_hits(
        outputs, nuclease, spacers, region_index,
        vector_contigs=set(config.get("reference.vector_contigs") or []),
        tss_index=tss_index, windowed=args.windowed)

    regulatory_mm = config["gates.regulatory_mismatch"]
    results = []
    for name, spacer in sorted(spacers.items()):
        here = hits[name]
        reasons = offtarget.apply_gates(
            spacer, here, ruleset,
            any_pam_max_mismatch=config["gates.any_pam_max_mismatch"],
            regulatory_mismatch=regulatory_mm,
            reject_vector_hits=config["gates.reject_vector_hits"])
        first, second = phase1[spacer], seed_scores[name]
        results.append(dict(
            candidate_id=name, spacer=spacer,
            verdict="FAIL" if reasons else "PASS",
            fail_reasons="; ".join(reasons),
            gc_percent=first["gc_percent"],
            worst_junction_ddg=float(first["worst_junction_ddg"]),
            min_total_mismatch=int(second["min_total_mismatch"]),
            n_hits_within_mismatch=int(second["n_hits_within_mismatch"]),
            **offtarget.summarise_hits(here, regulatory_mm)))

    print(f"passed all gates: "
          f"{sum(r['verdict'] == 'PASS' for r in results)} / {len(results)}")
    final = design.select(
        results, n_final=args.n or config["select.n_final"],
        gc_quota=config.gc_quota(), weights=config["select.weights"],
        require_zero_hits=config["select.require_zero_genome_hits"])

    same_length = [(a, b) for i, a in enumerate(final) for b in final[i + 1:]
                   if len(a["spacer"]) == len(b["spacer"])]
    if same_length:
        print("final n=%d, mutual Hamming min %d" % (
            len(final), min(hamming(a["spacer"], b["spacer"])
                            for a, b in same_length)))
    write_csv(args.out, final,
              ["control_id", "candidate_id", "spacer", "gc_percent", "rank_score",
               "min_total_mismatch", "n_hits_within_mismatch", "n_genome_hits",
               "n_hits_bindable_pam", "n_hits_regulatory", "worst_junction_ddg"])
    if args.all_out:
        write_csv(args.all_out, results)


# ---- screen -----------------------------------------------------------------
def cmd_screen(args):
    config = cfg.load(args.config)
    ruleset = config.ruleset()
    rows = screen.screen(
        screen.read_spacers(args.spacers), ruleset,
        library=load_library(config),
        ddg_min=config["rules.junction_ddg_min"],
        position_map=config.get("architecture.positions"),
        rnafold=config.get("tools.rnafold", "RNAfold"))
    write_csv(args.out, rows)


# ---- entry point ------------------------------------------------------------
def main(argv=None):
    # -c is accepted before or after the subcommand. The copy on each
    # subparser suppresses its default, so an absent flag there does not
    # overwrite the one given at the top level.
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("-c", "--config", default=argparse.SUPPRESS,
                        help="YAML config: a path, or the name of one bundled "
                             "with the package (see `ntc config`)")

    parser = argparse.ArgumentParser(
        prog="ntc",
        description="Design and screen non-targeting control spacers for "
                    "dCas effector screens (CRISPRa, CRISPRi).",
        epilog="design builds a new control set; screen judges spacers you "
               "already have. Both use the same rules and gates.")
    parser.add_argument("-c", "--config", default=None,
                        help="YAML config: a path, or the name of one bundled "
                             "with the package (see `ntc config`)")
    sub = parser.add_subparsers(dest="command", required=True)

    p = sub.add_parser("config", help="list or print the bundled configs")
    p.add_argument("name", nargs="?")
    p.set_defaults(func=cmd_config)

    p = sub.add_parser("regions", parents=[common], help="build the regulatory search region")
    p.add_argument("-o", "--out", default="search_regions.txt")
    p.set_defaults(func=cmd_regions)

    d = sub.add_parser("design", parents=[common], help="design a new control set")
    steps = d.add_subparsers(dest="step", required=True)

    p = steps.add_parser("generate", parents=[common], help="sequence rules and junction folding")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("-n", type=int, help="override generate.target_candidates")
    p.add_argument("--seed", type=int)
    p.add_argument("--length", type=int, nargs="+",
                   help="override architecture.spacer_lengths")
    p.set_defaults(func=cmd_generate)

    p = steps.add_parser("scan-input", parents=[common], help="write Cas-OFFinder inputs")
    p.add_argument("--mode", choices=("seed", "full"), required=True)
    p.add_argument("--candidates", required=True)
    p.add_argument("--prefix", required=True)
    p.add_argument("--target", help="override the sequence the scan runs on")
    p.set_defaults(func=cmd_scan_input)

    p = steps.add_parser("run-scans", parents=[common], help="run Cas-OFFinder over a manifest")
    p.add_argument("--manifest", required=True)
    p.add_argument("--mode", choices=("seed", "full"))
    p.add_argument("--device", default="C", help="C, G or A")
    p.add_argument("--force", action="store_true")
    p.set_defaults(func=cmd_run_scans)

    p = steps.add_parser("score-seed", parents=[common], help="rank by seed-scan background")
    p.add_argument("--candidates", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--whole-genome", action="store_true",
                   help="the scan ran on whole contigs, not extracted windows")
    p.add_argument("--min-mismatch", type=int,
                   help="override the floor; set it from the printed "
                        "distribution, not from a fixed value")
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--pass-out", help="write only the candidates above the floor")
    p.set_defaults(func=cmd_score_seed)

    p = steps.add_parser("finalize", parents=[common], help="apply gates and select")
    p.add_argument("--candidates", required=True)
    p.add_argument("--seed-scores", required=True)
    p.add_argument("--index", required=True)
    p.add_argument("--manifest", required=True)
    p.add_argument("--regions", required=True)
    p.add_argument("--windowed", action="store_true",
                   help="the scan ran on extracted windows, not whole contigs")
    p.add_argument("-n", type=int)
    p.add_argument("-o", "--out", required=True)
    p.add_argument("--all-out")
    p.set_defaults(func=cmd_finalize)

    p = sub.add_parser("screen", parents=[common], help="judge spacers you already have")
    p.add_argument("spacers", help="FASTA, CSV, TSV, or one spacer per line")
    p.add_argument("-o", "--out", required=True)
    p.set_defaults(func=cmd_screen)

    args = parser.parse_args(argv)
    if not hasattr(args, "config"):
        args.config = None
    if args.command != "config" and not args.config:
        parser.error("-c/--config is required; `ntc config` lists the "
                     "bundled ones")
    args.func(args)


if __name__ == "__main__":
    sys.exit(main())
