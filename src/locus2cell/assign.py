"""`l2c assign`: per-locus C, E, A, shares, assigned type and class, for four maps.

Maps: combined (A = C + E), chromatin only (C), colocalisation only (E) and equal scale (C and E each divided by
their largest value over the trait's loci, then added). Primary loci: outside the MHC and APOE regions and with a
converged fine-mapping.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .io import require
from .scores import assign, chromatin_scores, coloc_scores

LOCUS_COLS = ["locus_id", "chr", "lead_snp", "lead_pos_hg38", "window_start", "window_end"]
CS_COLS = ["locus_id", "chr", "pos_hg38", "pip", "cs_id"]
COLOC_COLS = ["trait", "cell_type", "chr", "PP_H4", "top_snp_pos_hg38"]
MAPS = ["combined", "chromatin_only", "coloc_only", "equal_scale"]


def _flag_region(loci: pd.DataFrame, region: dict) -> pd.Series:
    """True where the locus window overlaps the region (as in the study's locus definition)."""
    ch = loci["chr"].astype(str).str.replace("chr", "", regex=False)
    return (ch == str(region["chr"])) & (loci["window_end"] >= region["start"]) & (loci["window_start"] <= region["end"])


def prepare_loci(loci: pd.DataFrame, trait: str, cfg: dict, finemap: pd.DataFrame | None = None, tier: str | None = None) -> pd.DataFrame:
    """Check the loci table, keep one tier if asked, add missing optional columns, set the MHC and APOE flags from the
    settings when absent and join the fine-mapping flags (without them every locus counts as converged)."""
    require(loci, LOCUS_COLS, "loci table")
    loci = loci.copy()
    if tier is not None and "tier" in loci.columns:
        loci = loci[loci["tier"] == tier]
    loci = loci.reset_index(drop=True)
    if "trait" not in loci.columns:
        loci["trait"] = trait
    for col in ["tier", "lead_p"]:
        if col not in loci.columns:
            loci[col] = np.nan
    for name in ["mhc", "apoe_region"]:
        if name not in loci.columns:
            loci[name] = _flag_region(loci, cfg["excluded_regions"][name])
    fm_cols = ["converged", "ld_mismatch", "n_cs", "s_hat"]
    if finemap is not None:
        require(finemap, ["locus_id", "converged"], "fine-mapping table")
        fm = finemap[["locus_id"] + [c for c in fm_cols if c in finemap.columns]]
        loci = loci.drop(columns=[c for c in fm_cols if c in loci.columns]).merge(fm, on="locus_id", how="left")
    for c in fm_cols:
        if c not in loci.columns:
            loci[c] = True if c == "converged" else np.nan
    return loci


def run_assign(loci: pd.DataFrame, cs: pd.DataFrame, coloc: pd.DataFrame, peaks: pd.DataFrame, trait: str, cfg: dict,
               threshold: float | None = None) -> pd.DataFrame:
    """Return one row per locus with C_, E_, A_ and share_ per type and the assignment for each map."""
    cts = cfg["cell_types"]
    thr = cfg["pph4_threshold"] if threshold is None else threshold
    require(cs, CS_COLS, "credible-set table")
    require(coloc, COLOC_COLS, "colocalisation table")
    require(peaks, ["chr", "start", "end"] + [f"{p}_{c}" for c in cts for p in ["open", "spec_score"]], "peak table")
    cs = cs[cs["cs_id"] > 0]
    C = chromatin_scores(cs, peaks, cts).reindex(loci["locus_id"]).fillna(0.0)
    E = coloc_scores(loci, coloc, trait, cts, cfg["coloc_cell_types"]).reindex(loci["locus_id"]).fillna(0.0)
    E = E.where(E >= thr, 0.0)
    A = C + E
    cmax = C.to_numpy().max(); emax = E.to_numpy().max()
    EQ = (C / cmax if cmax > 0 else C * 0) + (E / emax if emax > 0 else E * 0)
    out = loci[["trait", "tier", "locus_id", "chr", "lead_snp", "lead_pos_hg38", "lead_p", "window_start", "window_end",
                "mhc", "apoe_region", "converged", "ld_mismatch", "n_cs", "s_hat"]].copy()
    out = out.set_index("locus_id")
    out["n_cs_variants"] = cs.groupby("locus_id").size().reindex(out.index).fillna(0).astype(int)
    for name, M in [("C", C), ("E", E), ("A", A)]:
        for c in cts:
            out[f"{name}_{c}"] = M[c]
    for v, M in [("combined", A), ("chromatin_only", C), ("coloc_only", E), ("equal_scale", EQ)]:
        r = assign(M, cts, cfg["specific_share"])
        tot = M[cts].sum(axis=1)
        if v == "combined":
            for c in cts:
                out[f"share_{c}"] = np.where(tot > 0, M[c] / tot.where(tot > 0, 1), 0.0)
        out[f"assigned_{v}"] = r["assigned"]; out[f"class_{v}"] = r["class"]
        out[f"top_share_{v}"] = r["top_share"]; out[f"tie_{v}"] = r["tie"]
    out["primary"] = ~out["mhc"].astype(bool) & ~out["apoe_region"].astype(bool) & out["converged"].fillna(False).astype(bool)
    return out.reset_index()


def counts(out: pd.DataFrame, trait: str, threshold: float, cts: list[str]) -> pd.DataFrame:
    """Number of primary loci per map: unassigned, specific, shared and assigned to each cell type."""
    rows = []
    p = out[out["primary"]]
    for v in MAPS:
        vc = p[f"assigned_{v}"].value_counts()
        row = {"trait": trait, "threshold": threshold, "score": v, "primary_loci": len(p),
               "unassigned": int((p[f"class_{v}"] == "unassigned").sum()),
               "specific": int((p[f"class_{v}"] == "specific").sum()), "shared": int((p[f"class_{v}"] == "shared").sum())}
        for c in cts:
            row[f"n_{c}"] = int(vc.get(c, 0))
        rows.append(row)
    return pd.DataFrame(rows)
