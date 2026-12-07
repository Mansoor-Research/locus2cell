"""`l2c tables`: per-locus evidence table. Descriptive: no statistical tests.

One row per locus: lead SNP, nearest protein-coding gene, assigned type, class, top share, C and E of the assigned type,
the top colocalised gene (PP.H4 at least the threshold) and, when given, the per-locus results of `l2c replicate`:
- intervals: own-minus-other share of the combined map, counted as support when above 0;
- snatac: the external data set gives the same type, counted as support when true;
- bootstrap: donor stability, counted as support when at least `bootstrap.stable_at`;
- paired: the assigned type of the matching locus in another GWAS of the same trait, counted as support when equal.
`support` = supporting checks / checks available. `suggested_cell_model` comes from config `cell_models` if set.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .io import require


def _chr(s: pd.Series) -> pd.Series:
    """Chromosome names without the 'chr' prefix."""
    return s.astype(str).str.replace("chr", "", regex=False)


def _for_trait(df: pd.DataFrame | None, trait: str) -> pd.DataFrame | None:
    """Rows of `df` for the trait, when it has a trait column."""
    if df is None:
        return None
    return df[df["trait"] == trait] if "trait" in df.columns else df


def build_table(a: pd.DataFrame, trait: str, cfg: dict, coloc: pd.DataFrame | None = None, genes: pd.DataFrame | None = None,
                intervals: pd.DataFrame | None = None, snatac: pd.DataFrame | None = None, stability: pd.DataFrame | None = None,
                paired: dict[str, pd.DataFrame] | None = None, loci: str = "primary") -> pd.DataFrame:
    """One row per locus with its assignment and the available checks, as described above.

    loci: 'primary' (primary loci), 'assigned' (primary and assigned) or 'all'.
    """
    cts = cfg["cell_types"]; thr = cfg["pph4_threshold"]; stable_at = float(cfg["bootstrap"]["stable_at"])
    to_iv = cfg["replicate"]["interval_types"]; shared = set(cfg["replicate"]["snatac_types"])
    models = cfg.get("cell_models") or {}
    require(a, ["locus_id", "lead_snp", "chr", "lead_pos_hg38", "window_start", "window_end", "assigned_combined",
                "class_combined", "top_share_combined", "primary"], "assignment table")
    if loci in ("primary", "assigned"):
        a = a[a["primary"].astype(bool)]
    if loci == "assigned":
        a = a[a["class_combined"] != "unassigned"]
    if coloc is not None:
        co = coloc[(coloc["trait"] == trait) & coloc["cell_type"].isin(cfg["coloc_cell_types"])].copy()
        co["ct"] = co["cell_type"].map(cfg["coloc_cell_types"]); co["c"] = _chr(co["chr"])
    if genes is not None:
        require(genes, ["gene", "chr", "tss"], "gene table")
        g = genes
        if "gene_type" in g.columns:
            g = g[g["gene_type"] == "protein_coding"]
        g = g.drop_duplicates("gene").assign(c=lambda d: _chr(d["chr"]))
    iv = _for_trait(intervals, trait)
    if iv is not None and "map" in iv.columns:
        iv = iv[iv["map"] == "combined"]
    sn = _for_trait(snatac, trait); sb = _for_trait(stability, trait)

    def nearest(ch, pos):
        t = g[g["c"] == str(ch)]
        if t.empty:
            return ""
        i = (t["tss"] - pos).abs().idxmin()
        return f"{t.loc[i, 'gene']} ({abs(int(t.loc[i, 'tss']) - int(pos)) / 1000:.0f} kb)"

    rows = []
    for _, l in a.iterrows():
        ct = l["assigned_combined"]; ch = str(l["chr"]).replace("chr", "")
        r = {"trait": trait, "locus_id": l["locus_id"], "lead_snp": l["lead_snp"], "chr": l["chr"],
             "lead_pos_hg38": int(l["lead_pos_hg38"]), "assigned": ct, "class": l["class_combined"],
             "top_share": round(l["top_share_combined"], 3)}
        if genes is not None:
            r["nearest_gene"] = nearest(ch, l["lead_pos_hg38"])
        if ct in cts:
            r["C_assigned"] = round(l[f"C_{ct}"], 3); r["E_assigned"] = round(l[f"E_{ct}"], 3)
            if coloc is not None:
                h = co[(co["ct"] == ct) & (co["c"] == ch) & co["top_snp_pos_hg38"].between(l["window_start"], l["window_end"])
                       & (co["PP_H4"] >= thr)]
                name = "gene_symbol" if "gene_symbol" in h.columns else ("gene" if "gene" in h.columns else None)
                r["top_coloc_gene"] = (f"{h.loc[h['PP_H4'].idxmax(), name]} ({h['PP_H4'].max():.2f})" if len(h) and name else "")
        checks, agree = 0, 0
        if iv is not None:
            n = iv[iv["locus_id"] == l["locus_id"]]
            if ct not in cts:
                r["interval_own_minus_other"] = "not assigned"
            elif ct in to_iv and len(n):
                v = float(n["own_minus_other"].iloc[0]); r["interval_own_minus_other"] = round(v, 3); checks += 1; agree += v > 0
            else:
                r["interval_own_minus_other"] = "no interval type" if ct not in to_iv else "not evaluable"
        if sn is not None:
            m = sn[sn["locus_id"] == l["locus_id"]]
            if ct not in cts:
                r["snatac_same_type"] = "not assigned"
            elif ct in shared and len(m):
                same = m["external"].iloc[0] == ct; r["snatac_same_type"] = bool(same); checks += 1; agree += same
            else:
                r["snatac_same_type"] = "not shared"
        if sb is not None:
            s = sb[sb["locus_id"] == l["locus_id"]]
            if len(s):
                v = float(s["stability"].iloc[0]); r["donor_stability"] = round(v, 3); checks += 1; agree += v >= stable_at
        for name, p in (paired or {}).items():
            require(p, ["locus_id", "assigned"], f"paired table {name}")
            q = p[p["locus_id"] == l["locus_id"]]
            if len(q):
                u = q["assigned"].iloc[0]; r[f"{name}_assignment"] = u; checks += 1; agree += u == ct
            else:
                r[f"{name}_assignment"] = "no paired primary locus"
        r["support"] = f"{int(agree)}/{checks}"
        if models:
            r["suggested_cell_model"] = models.get(ct, "")
        rows.append(r)
    return pd.DataFrame(rows)
