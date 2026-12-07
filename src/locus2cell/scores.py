"""Per-locus scores and assignment, as defined in the Methods of the accompanying article.

- C(L,c) = sum over credible-set variants v (cs_id > 0) of PIP(v) x 1[v in a peak open in c] x S(peak(v), c).
- E(L,c) = largest PP.H4 over genes whose top colocalisation SNP lies inside the locus window; 0 if none.
  E counts only when it is at least the PP.H4 threshold.
- A = C + E; share = A / sum over cell types of A.
- Assigned type = largest share; "specific" if share >= 0.5, "shared" otherwise, "unassigned" if all A = 0.
  Ties for the largest share are flagged and resolved by the fixed cell-type order.
"""
from __future__ import annotations

import numpy as np
import pandas as pd


def peak_index(chr_num, pos, peaks: pd.DataFrame) -> np.ndarray:
    """Row of `peaks` containing each position (start < pos <= end), -1 if none. Peaks must not overlap.
    `peaks` needs chr ('chr1' style or integer), start and end."""
    chr_num = np.asarray(chr_num); pos = np.asarray(pos, dtype=np.int64)
    pchr = peaks["chr"].astype(str).str.replace("chr", "", regex=False).to_numpy()
    out = np.full(len(pos), -1, dtype=np.int64)
    for c in np.unique(chr_num):
        sel = np.where(pchr == str(c))[0]
        if len(sel) == 0:
            continue
        o = np.argsort(peaks["start"].to_numpy()[sel])
        sel = sel[o]
        s = peaks["start"].to_numpy()[sel]; e = peaks["end"].to_numpy()[sel]
        m = chr_num == c
        p = pos[m]
        j = np.searchsorted(s, p, side="left") - 1
        ok = j >= 0
        jj = np.where(ok, j, 0)
        inside = ok & (p > s[jj]) & (p <= e[jj])
        r = np.full(len(p), -1, dtype=np.int64)
        r[inside] = sel[jj[inside]]
        out[m] = r
    return out


def chromatin_scores(cs: pd.DataFrame, peaks: pd.DataFrame, cts: list[str], pidx=None) -> pd.DataFrame:
    """cs: credible-set variants (locus_id, chr, pos_hg38, pip). Returns a locus x cell-type table of C."""
    if pidx is None:
        pidx = peak_index(cs["chr"].to_numpy(), cs["pos_hg38"].to_numpy(), peaks)
    inp = pidx >= 0
    out = {}
    for c in cts:
        w = np.zeros(len(cs))
        op = peaks[f"open_{c}"].to_numpy(bool); sp = peaks[f"spec_score_{c}"].to_numpy(np.float64)
        w[inp] = op[pidx[inp]] * sp[pidx[inp]]
        out[c] = cs["pip"].to_numpy(np.float64) * w
    d = pd.DataFrame(out); d["locus_id"] = cs["locus_id"].to_numpy()
    return d.groupby("locus_id", sort=False)[cts].sum()


def coloc_scores(loci: pd.DataFrame, coloc: pd.DataFrame, trait: str, cts: list[str], type_map: dict) -> pd.DataFrame:
    """E(L,c): largest PP.H4 over genes whose top colocalisation SNP is inside the locus window, per cell type."""
    co = coloc[(coloc["trait"] == trait) & coloc["cell_type"].isin(type_map)].copy()
    co["ct"] = co["cell_type"].map(type_map)
    E = pd.DataFrame(0.0, index=loci["locus_id"].to_numpy(), columns=cts)
    for _, l in loci.iterrows():
        g = co[(co["chr"] == l["chr"]) & co["top_snp_pos_hg38"].between(l["window_start"], l["window_end"])]
        if len(g):
            mx = g.groupby("ct")["PP_H4"].max()
            for c in cts:
                if c in mx.index:
                    E.loc[l["locus_id"], c] = float(mx[c])
    E.index.name = "locus_id"
    return E


def assign(A: pd.DataFrame, cts: list[str], specific_share: float = 0.5) -> pd.DataFrame:
    """A: locus x cell-type scores. Returns assigned type, top share, class and tie flag."""
    a = A[cts].to_numpy(np.float64)
    tot = a.sum(axis=1)
    share = np.divide(a, tot[:, None], out=np.zeros_like(a), where=tot[:, None] > 0)
    best = share.argmax(axis=1)
    top = share.max(axis=1)
    tie = (np.isclose(share, top[:, None]) & (tot[:, None] > 0)).sum(axis=1) > 1
    assigned = np.where(tot > 0, np.array(cts)[best], "none")
    cls = np.where(tot <= 0, "unassigned", np.where(top >= specific_share, "specific", "shared"))
    return pd.DataFrame({"assigned": assigned, "top_share": top, "class": cls, "tie": tie}, index=A.index)


def bh(p) -> np.ndarray:
    """Benjamini-Hochberg q-values."""
    p = np.asarray(p, float); n = len(p); o = np.argsort(p)
    q = np.empty(n); q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.minimum(q, 1)
