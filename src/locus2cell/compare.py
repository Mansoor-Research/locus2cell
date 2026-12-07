"""`l2c compare`: between-trait permutation test of per-locus cell-type shares.

- Loci: the primary loci of each trait's assignment table. Score "C" (chromatin only, the study's primary score) or
  "A" (combined). Loci whose score is 0 in every cell type are left out and counted.
- Share s(L,c) = score(L,c) / sum over cell types. Groups (for example Neurons) are sums of their members' shares.
- Statistic for trait T against reference R in cell type c: mean share over T's loci minus mean share over R's loci.
- Null: permutations of the trait labels over the pooled loci, a fresh numpy default_rng(seed) per contrast, so that
  each contrast is reproducible on its own. One-sided p = (1 + #{null >= observed}) / (1 + permutations).
- Benjamini-Hochberg q-values over the contrasts given.
- Hard assignments: one-sided Fisher's exact test (T assigned to c more often than R), with the map that matches
  the score (chromatin_only for C, combined for A); a group counts loci assigned to any of its members.
- Mean share per trait and cell type with a bootstrap 95% CI over loci (one default_rng(seed) for all traits, in the
  order given).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.stats import fisher_exact

from .io import require
from .scores import bh


def shares(a: pd.DataFrame, cfg: dict, score: str = "C") -> tuple[pd.DataFrame, int, int]:
    """Shares of the primary loci with a score above 0, with group sums and hard assignments.

    Returns the share table, the number of primary loci and the number left out because their score is 0 in every type.
    """
    cts = cfg["cell_types"]; groups = cfg.get("groups", {}) or {}
    require(a, ["locus_id", "primary"] + [f"{score}_{c}" for c in cts], "assignment table")
    a = a[a["primary"].astype(bool)].reset_index(drop=True)
    M = a[[f"{score}_{c}" for c in cts]].to_numpy(np.float64)
    tot = M.sum(axis=1)
    keep = tot > 0
    S = pd.DataFrame(M[keep] / tot[keep, None], columns=cts)
    for g, members in groups.items():
        S[g] = S[members].sum(axis=1)
    S["locus_id"] = a.loc[keep, "locus_id"].to_numpy()
    amap = "chromatin_only" if score == "C" else "combined"
    asg = a.loc[keep, f"assigned_{amap}"].to_numpy()
    S["hard"] = asg
    for g, members in groups.items():
        S[f"hard_{g}"] = np.isin(asg, members)
    return S, int(len(a)), int((~keep).sum())


def perm_test(x: np.ndarray, y: np.ndarray, n_perm: int, seed: int) -> tuple[float, float, float, float]:
    """Difference in means of x and y against label permutations: observed, null mean, null 95th percentile, one-sided p."""
    obs = x.mean() - y.mean()
    pool = np.concatenate([x, y]); nx = len(x)
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    for i in range(n_perm):
        p = rng.permutation(pool)
        null[i] = p[:nx].mean() - p[nx:].mean()
    return obs, float(null.mean()), float(np.quantile(null, 0.95)), (1 + int((null >= obs).sum())) / (1 + n_perm)


def _hard(S: pd.DataFrame, c: str, groups: dict) -> np.ndarray:
    """True for loci assigned to cell type `c` (or to any member of group `c`)."""
    return S[f"hard_{c}"].to_numpy() if c in groups else S["hard"].to_numpy() == c


def run_compare(tables: dict[str, pd.DataFrame], contrasts: list[tuple[str, str, str, str]], cfg: dict,
                score: str = "C") -> dict[str, pd.DataFrame]:
    """tables: trait -> assignment table. contrasts: (id, trait, reference, cell type or group)."""
    cts = cfg["cell_types"]; groups = cfg.get("groups", {}) or {}
    n_perm = int(cfg["compare"]["permutations"]); n_boot = int(cfg["compare"]["bootstrap"]); seed = int(cfg["seed"])
    SH, used = {}, []
    for t, a in tables.items():
        SH[t], n, z = shares(a, cfg, score)
        used.append({"trait": t, "score": score, "primary_loci": n, "excluded_all_zero": z, "used": n - z})
    rows, fish = [], []
    for cid, T, R, c in contrasts:
        for x in (T, R):
            if x not in SH:
                raise ValueError(f"contrast {cid}: no assignment table for trait {x}")
        if c not in SH[T].columns:
            raise ValueError(f"contrast {cid}: unknown cell type or group {c}")
        obs, nm, nq, p = perm_test(SH[T][c].to_numpy(), SH[R][c].to_numpy(), n_perm, seed)
        rows.append({"contrast": cid, "trait": T, "reference": R, "cell_type": c, "score": score,
                     "loci_trait": len(SH[T]), "loci_reference": len(SH[R]), "mean_share_trait": SH[T][c].mean(),
                     "mean_share_reference": SH[R][c].mean(), "difference": obs, "null_mean": nm, "null_q95": nq,
                     "p_one_sided": p, "n_perm": n_perm, "seed": seed})
        x, y = _hard(SH[T], c, groups), _hard(SH[R], c, groups)
        tab = [[int(x.sum()), int((~x).sum())], [int(y.sum()), int((~y).sum())]]
        orr, pf = fisher_exact(tab, alternative="greater")
        fish.append({"contrast": cid, "trait": T, "reference": R, "cell_type": c, "score": score,
                     "loci_trait": len(x), "loci_reference": len(y), "share_assigned_trait": x.mean(),
                     "share_assigned_reference": y.mean(), "difference": x.mean() - y.mean(), "odds_ratio": orr,
                     "p_one_sided": pf})
    C = pd.DataFrame(rows); F = pd.DataFrame(fish)
    if len(C):
        C["q_bh"] = bh(C["p_one_sided"]); F["q_bh"] = bh(F["p_one_sided"])
    rng = np.random.default_rng(seed)
    ms = []
    cols = cts + list(groups)
    for t in tables:
        X = SH[t][cols].to_numpy()
        if len(X) == 0:
            continue
        idx = rng.integers(0, len(X), size=(n_boot, len(X)))
        B = X[idx].mean(axis=1)
        for j, c in enumerate(cols):
            ms.append({"trait": t, "cell_type": c, "score": score, "loci": len(X), "mean_share": X[:, j].mean(),
                       "ci_low": np.quantile(B[:, j], 0.025), "ci_high": np.quantile(B[:, j], 0.975)})
    return {"contrasts": C, "fisher": F, "mean_shares": pd.DataFrame(ms), "loci_used": pd.DataFrame(used)}
