"""Command-line interface: `l2c assign | compare | null | replicate | tables`."""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from . import __version__
from .config import load_config
from .io import read_table, write_table


def _peak_columns(cfg: dict, types: list[str] | None = None) -> list[str]:
    """Peak-table columns needed for the given cell types (default: all)."""
    cts = cfg["cell_types"] if types is None else types
    return ["chr", "start", "end"] + [f"{p}_{c}" for c in cts for p in ["open", "spec_score"]]


def _read_peaks(path: str, cols: list[str]) -> pd.DataFrame:
    """Read only the needed peak-table columns."""
    return read_table(path, columns=cols) if str(path).lower().endswith(".parquet") else read_table(path)[cols]


def _pairs(items: list[str] | None, what: str) -> dict[str, str]:
    """Parse repeated NAME=PATH options."""
    out = {}
    for it in items or []:
        if "=" not in it:
            raise SystemExit(f"{what}: expected NAME=PATH, got {it}")
        k, v = it.split("=", 1); out[k] = v
    return out


def cmd_assign(args, cfg):
    """Run `l2c assign`."""
    from .assign import counts, prepare_loci, run_assign
    loci = read_table(args.loci)
    fm = read_table(args.finemap) if args.finemap else None
    loci = prepare_loci(loci, args.trait, cfg, finemap=fm, tier=args.tier)
    cs = read_table(args.credible_sets)
    coloc = pd.concat([read_table(p) for p in args.coloc], ignore_index=True)
    peaks = _read_peaks(args.peaks, _peak_columns(cfg))
    thr = cfg["pph4_threshold"] if args.threshold is None else args.threshold
    out = run_assign(loci, cs, coloc, peaks, args.trait, cfg, thr)
    write_table(out, args.out)
    cnt = counts(out, args.trait, thr, cfg["cell_types"])
    if args.counts:
        write_table(cnt, args.counts)
    print(f"{args.trait}: {len(out)} loci, {int(out['primary'].sum())} primary")
    print(cnt[["score", "primary_loci", "specific", "shared", "unassigned"]].to_string(index=False))


def cmd_compare(args, cfg):
    """Run `l2c compare`."""
    from .compare import run_compare
    tables = {k: read_table(v) for k, v in _pairs(args.assignment, "--assignment").items()}
    contrasts = []
    for c in args.contrast:
        parts = c.split(":")
        if len(parts) != 4:
            raise SystemExit(f"--contrast: expected ID:TRAIT:REFERENCE:CELLTYPE, got {c}")
        contrasts.append(tuple(parts))
    res = run_compare(tables, contrasts, cfg, args.score)
    od = Path(args.out_dir)
    for k, df in res.items():
        write_table(df, od / f"compare_{k}.csv")
    print(res["contrasts"][["contrast", "trait", "reference", "cell_type", "difference", "p_one_sided", "q_bh"]].to_string(index=False))


def cmd_null(args, cfg):
    """Run `l2c null`."""
    from .null import run_null
    a = read_table(args.assignment)
    cs = read_table(args.credible_sets)
    peaks = _read_peaks(args.peaks, _peak_columns(cfg))
    anchors = read_table(args.anchors)
    tss = read_table(args.tss)
    res = run_null(a, cs, peaks, anchors, tss, args.trait, cfg, args.draws)
    od = Path(args.out_dir)
    write_table(res["summary"], od / f"null_summary_{args.trait}.csv")
    write_table(res["draws"], od / f"null_draws_{args.trait}.parquet")
    if len(res["failed"]):
        write_table(res["failed"], od / f"null_failed_{args.trait}.csv")
    print(res["summary"].to_string(index=False))


def cmd_replicate(args, cfg):
    """Run `l2c replicate intervals | snatac | bootstrap`."""
    from . import replicate as R
    a = read_table(args.assignment)
    cs = read_table(args.credible_sets)
    if args.test == "intervals":
        res = R.run_intervals(a, cs, read_table(args.intervals), args.trait, cfg, args.position_column)
    elif args.test == "snatac":
        types = list(cfg["replicate"]["snatac_types"])
        res = R.run_snatac(a, cs, _read_peaks(args.external_peaks, _peak_columns(cfg, types)), args.trait, cfg)
    else:
        peaks = read_table(args.peaks)
        cols = [c for c in ["peak_id", "chr", "start", "end", "summit_celltype"] if c in peaks.columns]
        res = R.run_bootstrap(a, cs, peaks[cols], read_table(args.pseudobulk), args.trait, cfg)
    od = Path(args.out_dir)
    write_table(res["summary"], od / f"{args.test}_summary_{args.trait}.csv")
    write_table(res["per_locus"], od / f"{args.test}_per_locus_{args.trait}.csv")
    print(res["summary"].to_string(index=False))


def cmd_tables(args, cfg):
    """Run `l2c tables`."""
    from .tables import build_table
    a = read_table(args.assignment)
    coloc = pd.concat([read_table(p) for p in args.coloc], ignore_index=True) if args.coloc else None
    opt = lambda p: read_table(p) if p else None  # noqa: E731
    paired = {k: read_table(v) for k, v in _pairs(args.paired, "--paired").items()}
    t = build_table(a, args.trait, cfg, coloc=coloc, genes=opt(args.genes), intervals=opt(args.intervals),
                    snatac=opt(args.snatac), stability=opt(args.stability), paired=paired, loci=args.loci)
    write_table(t, args.out)
    print(f"{args.trait}: {len(t)} loci written to {args.out}")


def build_parser() -> argparse.ArgumentParser:
    """The argument parser of `l2c` and its subcommands."""
    p = argparse.ArgumentParser(prog="l2c", description="Assign GWAS loci to brain cell types and test the assignment.")
    p.add_argument("--version", action="version", version=f"l2c (Locus2Cell) {__version__}")
    p.add_argument("--config", help="YAML file whose keys replace the default settings")
    sub = p.add_subparsers(dest="command", required=True)

    s = sub.add_parser("assign", help="C, E, A, shares and class per locus and cell type")
    s.add_argument("--trait", required=True, help="trait name as written in the colocalisation table")
    s.add_argument("--loci", required=True, help="loci table (locus_id, chr, lead_snp, lead_pos_hg38, window_start, window_end)")
    s.add_argument("--credible-sets", required=True, help="credible-set variants (locus_id, chr, pos_hg38, pip, cs_id)")
    s.add_argument("--coloc", required=True, nargs="+", help="colocalisation table(s) (trait, cell_type, chr, PP_H4, top_snp_pos_hg38)")
    s.add_argument("--peaks", required=True, help="peak table (chr, start, end, open_<type>, spec_score_<type>)")
    s.add_argument("--finemap", help="per-locus fine-mapping flags (locus_id, converged[, ld_mismatch, n_cs, s_hat])")
    s.add_argument("--tier", help="keep only loci of this tier (column 'tier'), for example gws")
    s.add_argument("--threshold", type=float, help="PP.H4 threshold (default from config: 0.5)")
    s.add_argument("--out", required=True, help="output table (.csv, .tsv or .parquet)")
    s.add_argument("--counts", help="optional table of assignment counts per map")
    s.set_defaults(func=cmd_assign)

    s = sub.add_parser("compare", help="between-trait permutation test of cell-type shares")
    s.add_argument("--assignment", required=True, action="append", metavar="TRAIT=PATH", help="assignment table of a trait; repeat")
    s.add_argument("--contrast", required=True, action="append", metavar="ID:TRAIT:REFERENCE:CELLTYPE",
                   help="one contrast (cell type or group from config); repeat")
    s.add_argument("--score", choices=["C", "A"], default="C", help="C: chromatin only (default); A: combined")
    s.add_argument("--out-dir", required=True, help="folder for the output tables")
    s.set_defaults(func=cmd_compare)

    s = sub.add_parser("null", help="locus-level matched null for the chromatin-only shares")
    s.add_argument("--trait", required=True, help="trait name, used in the output file names")
    s.add_argument("--assignment", required=True, help="output of l2c assign for the trait")
    s.add_argument("--credible-sets", required=True, help="credible-set variants, as for l2c assign")
    s.add_argument("--peaks", required=True, help="peak table, as for l2c assign")
    s.add_argument("--anchors", required=True, help="SNP table of the trait's GWAS (chr, pos_hg38, maf)")
    s.add_argument("--tss", required=True, help="TSS table (chr, tss) or transcripts (chr, strand, txStart, txEnd)")
    s.add_argument("--draws", type=int, help="number of null draws (default from config: 1000)")
    s.add_argument("--out-dir", required=True, help="folder for the output tables")
    s.set_defaults(func=cmd_null)

    s = sub.add_parser("replicate", help="agreement with an external interval set or snATAC data set; donor bootstrap")
    rs = s.add_subparsers(dest="test", required=True)
    for name, helptext in [("intervals", "different assay: own-minus-other share in external intervals"),
                           ("snatac", "different cohort: Cohen's kappa against a reassignment with external peaks"),
                           ("bootstrap", "donor bootstrap of the combined assignment")]:
        r = rs.add_parser(name, help=helptext)
        r.add_argument("--trait", required=True, help="trait name, used in the output file names")
        r.add_argument("--assignment", required=True, help="output of l2c assign for the trait")
        r.add_argument("--credible-sets", required=True, help="credible-set variants, as for l2c assign")
        r.add_argument("--out-dir", required=True, help="folder for the output tables")
        if name == "intervals":
            r.add_argument("--intervals", required=True, help="interval table (chr, start, end, cell_type)")
            r.add_argument("--position-column", default="pos_hg38",
                           help="credible-set position column in the intervals' genome build (default pos_hg38)")
        elif name == "snatac":
            r.add_argument("--external-peaks", required=True, help="external peak table (chr, start, end, open_<type>, spec_score_<type>)")
        else:
            r.add_argument("--peaks", required=True, help="peak table (peak_id, chr, start, end[, summit_celltype])")
            r.add_argument("--pseudobulk", required=True, help="counts per peak (peak_id, '<type>|<donor>' columns)")
        r.set_defaults(func=cmd_replicate)

    s = sub.add_parser("tables", help="per-locus evidence table")
    s.add_argument("--trait", required=True, help="trait name as written in the colocalisation table")
    s.add_argument("--assignment", required=True, help="output of l2c assign for the trait")
    s.add_argument("--coloc", nargs="+", help="colocalisation table(s), for the top colocalised gene")
    s.add_argument("--genes", help="gene TSS table (gene, chr, tss[, gene_type]) for the nearest gene")
    s.add_argument("--intervals", help="per-locus output of l2c replicate intervals")
    s.add_argument("--snatac", help="per-locus output of l2c replicate snatac")
    s.add_argument("--stability", help="per-locus output of l2c replicate bootstrap")
    s.add_argument("--paired", action="append", metavar="NAME=PATH", help="assigned type of the matching locus in another GWAS (locus_id, assigned); repeat")
    s.add_argument("--loci", choices=["primary", "assigned", "all"], default="primary",
                   help="primary loci (default), primary and assigned loci, or all loci")
    s.add_argument("--out", required=True, help="output table (.csv, .tsv or .parquet)")
    s.set_defaults(func=cmd_tables)
    return p


def main(argv: list[str] | None = None) -> int:
    """Entry point of the `l2c` and `locus2cell` commands."""
    args = build_parser().parse_args(argv)
    cfg = load_config(args.config)
    args.func(args, cfg)
    return 0


if __name__ == "__main__":
    sys.exit(main())
