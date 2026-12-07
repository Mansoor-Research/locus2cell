"""`l2c replicate`: agreement of the assignment with independent data, and its stability across donors.

intervals  Different assay (the study used Nott 2019 H3K27ac). Loci assigned to a cell type that has an interval set
           (config `replicate.interval_types`). For each locus and interval type k, share_k = PIP of credible-set
           variants inside k's intervals / total credible-set PIP. Locus statistic = share of the assigned type minus
           the mean share of the other interval types; trait statistic = mean over loci. Null: permutations of the
           assigned labels across the same loci. Maps combined, chromatin_only and coloc_only, in that order, from one
           default_rng(seed).
snatac     Different cohort (the study used Morabito 2021 snATAC). C is recomputed with the external peaks' openness
           and specificity over the shared types; E is the assignment's E for the same types; the locus is reassigned
           over the shared types and compared with the original combined score restricted to the same types
           (categories: the shared types or "unassigned"). Cohen's kappa against permutations of the external labels.
bootstrap  Donor bootstrap (stability). Donors are resampled with replacement; per replicate, CPM per column, mean CPM
           and detection over drawn donors, open = summit call or (CPM >= cpm_min and detection >= detection_min),
           specificity = CPM share over the cell types; C recomputed, E unchanged, combined assignment. Stability =
           share of replicates that give the observed assigned type.

Reproducibility: the study ran several traits (and, for intervals, both tests) from one random generator. Running one
trait at a time reproduces the study exactly for the donor bootstrap and, for intervals, for the first trait the study
ran (AD Bellenguez); other permutation p-values can differ in the last digits.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .io import require
from .scores import assign, chromatin_scores, peak_index

MAPS = ["combined", "chromatin_only", "coloc_only"]


def in_intervals(chr_num, pos, iv: pd.DataFrame) -> np.ndarray:
    """True for positions inside an interval of `iv` (start < pos <= end). Intervals must not overlap."""
    chr_num = np.asarray(chr_num).astype(str); chr_num = np.char.replace(chr_num, "chr", "")
    pos = np.asarray(pos, dtype=np.int64)
    out = np.zeros(len(pos), bool)
    ivc = iv["chr"].astype(str).str.replace("chr", "", regex=False).to_numpy()
    for c in np.unique(chr_num):
        s = iv.loc[ivc == str(c)].sort_values("start")
        if s.empty:
            continue
        st, en = s["start"].to_numpy(), s["end"].to_numpy()
        m = chr_num == c
        p = pos[m]
        j = np.searchsorted(st, p, side="left") - 1
        ok = j >= 0; jj = np.where(ok, j, 0)
        out[m] = ok & (p > st[jj]) & (p <= en[jj])
    return out


def kappa(x, y) -> float:
    """Cohen's kappa between two label vectors; NaN when chance agreement is 1."""
    cats = sorted(set(x) | set(y)); ix = {c: i for i, c in enumerate(cats)}
    M = np.zeros((len(cats), len(cats)))
    for a, b in zip(x, y):
        M[ix[a], ix[b]] += 1
    n = M.sum(); po = np.trace(M) / n; pe = (M.sum(1) * M.sum(0)).sum() / n**2
    return (po - pe) / (1 - pe) if pe < 1 else np.nan


def _primary(a: pd.DataFrame) -> pd.DataFrame:
    """The primary loci of an assignment table."""
    return a[a["primary"].astype(bool)].reset_index(drop=True)


def run_intervals(a: pd.DataFrame, cs: pd.DataFrame, intervals: pd.DataFrame, trait: str, cfg: dict,
                  position_column: str = "pos_hg38") -> dict[str, pd.DataFrame]:
    """Different assay: own-minus-other share of credible-set PIP in an external interval set, for each map.

    `position_column` names the credible-set position in the intervals' genome build. Returns "summary" and "per_locus".
    """
    rc = cfg["replicate"]; to_iv = rc["interval_types"]; n_perm = int(rc["interval_permutations"]); seed = int(cfg["seed"])
    require(intervals, ["chr", "start", "end", "cell_type"], "interval table")
    require(cs, ["locus_id", "chr", position_column, "pip", "cs_id"], "credible-set table")
    kinds = list(dict.fromkeys(to_iv.values()))
    a = _primary(a)
    cs = cs[(cs["cs_id"] > 0) & cs["locus_id"].isin(a["locus_id"])].reset_index(drop=True)
    rng = np.random.default_rng(seed)
    tot = cs.groupby("locus_id")["pip"].sum()
    share = pd.DataFrame(index=a["locus_id"])
    for k in kinds:
        hit = in_intervals(cs["chr"].to_numpy(), cs[position_column].to_numpy(np.int64), intervals[intervals["cell_type"] == k])
        share[k] = (cs["pip"] * hit).groupby(cs["locus_id"]).sum().reindex(share.index).fillna(0.0) / tot.reindex(share.index)
    col = {k: i for i, k in enumerate(kinds)}
    rows, per_locus = [], []
    for m in MAPS:
        lab = a.set_index("locus_id")[f"assigned_{m}"].map(to_iv)
        ev = lab.dropna().index.intersection(tot.index[tot > 0])
        S = share.loc[ev, kinds].to_numpy(); L = lab.loc[ev].to_numpy()

        def stat(labels):
            li = np.array([col[x] for x in labels])
            own = S[np.arange(len(li)), li]
            other = (S.sum(axis=1) - own) / (len(kinds) - 1)
            return own - other
        if len(ev) == 0:
            rows.append({"trait": trait, "map": m, "loci_evaluated": 0}); continue
        per = stat(L)
        for lid, v, lb in zip(ev, per, L):
            per_locus.append({"trait": trait, "map": m, "locus_id": lid, "assigned_interval_type": lb, "own_minus_other": v})
        obs = per.mean()
        null = np.array([stat(L[rng.permutation(len(L))]).mean() for _ in range(n_perm)])
        rows.append({"trait": trait, "map": m, "loci_evaluated": len(ev),
                     "loci_by_type": ";".join(f"{k}={int((L == k).sum())}" for k in kinds),
                     "mean_own_minus_other": obs, "null_mean": null.mean(), "null_q95": float(np.quantile(null, 0.95)),
                     "empirical_p": (1 + int((null >= obs).sum())) / (1 + n_perm), "n_perm": n_perm, "seed": seed})
    return {"summary": pd.DataFrame(rows), "per_locus": pd.DataFrame(per_locus)}


def run_snatac(a: pd.DataFrame, cs: pd.DataFrame, ext_peaks: pd.DataFrame, trait: str, cfg: dict) -> dict[str, pd.DataFrame]:
    """Different cohort: reassignment with external peaks over the shared types, compared by Cohen's kappa.

    Returns "summary" and "per_locus" (reference and external label of each locus).
    """
    rc = cfg["replicate"]; shared = list(rc["snatac_types"]); n_perm = int(rc["kappa_permutations"]); seed = int(cfg["seed"])
    require(ext_peaks, ["chr", "start", "end"] + [f"{p}_{c}" for c in shared for p in ["open", "spec_score"]], "external peak table")
    a = _primary(a)
    cs = cs[(cs["cs_id"] > 0) & cs["locus_id"].isin(a["locus_id"])].reset_index(drop=True)
    E5 = a.set_index("locus_id")[[f"E_{c}" for c in shared]]; E5.columns = shared
    C5 = a.set_index("locus_id")[[f"C_{c}" for c in shared]]; C5.columns = shared
    ref = assign(C5 + E5, shared, cfg["specific_share"])
    ref_lab = np.where(ref["class"] == "unassigned", "unassigned", ref["assigned"])
    Cm = chromatin_scores(cs, ext_peaks, shared).reindex(a["locus_id"]).fillna(0.0)
    r = assign(Cm + E5, shared, cfg["specific_share"])
    xlab = np.where(r["class"] == "unassigned", "unassigned", r["assigned"])
    k = kappa(ref_lab, xlab)
    rng = np.random.default_rng(seed)
    null = np.array([kappa(ref_lab, xlab[rng.permutation(len(xlab))]) for _ in range(n_perm)])
    summary = pd.DataFrame([{"trait": trait, "loci": len(a), "agreement": float(np.mean(ref_lab == xlab)), "kappa": k,
                             "null_mean": float(np.nanmean(null)), "null_q95": float(np.nanquantile(null, 0.95)),
                             "empirical_p": (1 + int((null >= k).sum())) / (1 + n_perm), "n_perm": n_perm, "seed": seed}])
    per = pd.DataFrame({"trait": trait, "locus_id": a["locus_id"], "reference": ref_lab, "external": xlab})
    return {"summary": summary, "per_locus": per}


def run_bootstrap(a: pd.DataFrame, cs: pd.DataFrame, peaks: pd.DataFrame, pseudobulk: pd.DataFrame, trait: str, cfg: dict,
                  log=print) -> dict[str, pd.DataFrame]:
    """Donor bootstrap: share of replicates in which each locus keeps its combined assignment.

    pseudobulk: peak_id plus one count column per cell type and donor, named '<cell type>|<donor>'.
    Returns "summary" and "per_locus".
    """
    cts = cfg["cell_types"]; bc = cfg["bootstrap"]; seed = int(cfg["seed"])
    n_boot = int(bc["replicates"]); labels = bc.get("summit_labels") or {}
    require(peaks, ["peak_id", "chr", "start", "end"], "peak table")
    require(pseudobulk, ["peak_id"], "pseudobulk table")
    a = _primary(a)
    cs = cs[(cs["cs_id"] > 0) & cs["locus_id"].isin(a["locus_id"])].reset_index(drop=True)
    cs["pidx"] = peak_index(cs["chr"].to_numpy(), cs["pos_hg38"].to_numpy(), peaks)
    cs = cs[cs["pidx"] >= 0]
    need = np.array(sorted(set(cs["pidx"])), dtype=np.int64)
    pid = peaks["peak_id"].to_numpy()[need]
    tb = pseudobulk.set_index("peak_id")
    lib = tb.sum(axis=0)
    tb = tb.reindex(pid).fillna(0.0)
    donors = sorted({c.split("|", 1)[1] for c in tb.columns})
    cpm_all = tb / lib[tb.columns] * 1e6
    summit = peaks["summit_celltype"].to_numpy()[need] if "summit_celltype" in peaks.columns else np.full(len(need), None)
    macs = np.column_stack([(summit == labels.get(c)) if labels.get(c) else np.zeros(len(need), bool) for c in cts])
    loc_in_need = {p: i for i, p in enumerate(need)}
    rows_idx = [loc_in_need[p] for p in cs["pidx"]]
    E = a.set_index("locus_id")[[f"E_{c}" for c in cts]]; E.columns = cts
    log(f"{trait}: {len(a)} loci, {len(need)} peaks, {len(donors)} donors, {n_boot} replicates")

    def recompute(dlist):
        cpm = np.zeros((len(need), len(cts))); det = np.zeros((len(need), len(cts)))
        for j, c in enumerate(cts):
            cols = [f"{c}|{d}" for d in dlist if f"{c}|{d}" in tb.columns]
            if cols:
                cpm[:, j] = cpm_all[cols].to_numpy().mean(axis=1)
                det[:, j] = (tb[cols].to_numpy() > 0).mean(axis=1)
        op = macs | ((cpm >= bc["cpm_min"]) & (det >= bc["detection_min"]))
        tot = cpm.sum(axis=1, keepdims=True)
        spec = np.divide(cpm, tot, out=np.zeros_like(cpm), where=tot > 0)
        return op * spec

    rng = np.random.default_rng(seed)
    same = np.zeros(len(a))
    for _ in range(n_boot):
        W = recompute(list(rng.choice(donors, size=len(donors), replace=True)))
        w = W[rows_idx] * cs["pip"].to_numpy()[:, None]
        C = pd.DataFrame(w, columns=cts).assign(locus_id=cs["locus_id"].to_numpy()).groupby("locus_id")[cts].sum()
        C = C.reindex(a["locus_id"]).fillna(0.0)
        r = assign(C + E, cts, cfg["specific_share"])
        same += (r["assigned"].to_numpy() == a["assigned_combined"].to_numpy())
    s = same / n_boot
    per = pd.DataFrame({"trait": trait, "locus_id": a["locus_id"], "assigned_combined": a["assigned_combined"],
                        "class_combined": a["class_combined"], "stability": s})
    asg = a["class_combined"].to_numpy() != "unassigned"
    st = float(bc["stable_at"])
    summ = pd.DataFrame([{"trait": trait, "loci": len(a), "assigned_loci": int(asg.sum()),
                          "median_stability_assigned": float(np.median(s[asg])) if asg.any() else np.nan,
                          f"share_stability_ge_{st}_assigned": float((s[asg] >= st).mean()) if asg.any() else np.nan,
                          "median_stability_all": float(np.median(s)), f"share_stability_ge_{st}_all": float((s >= st).mean()),
                          "replicates": n_boot, "donors": len(donors), "seed": seed}])
    return {"summary": summ, "per_locus": per}
