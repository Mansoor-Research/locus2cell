"""`l2c null`: locus-level matched null for the chromatin-only shares.

For each primary locus with a chromatin-only score above 0 in some cell type:
- its credible set (cs_id > 0; positions relative to the top-PIP variant; PIPs) is moved as a block to a random anchor
  SNP from the trait's SNP table (chr, pos_hg38, maf);
- a draw is accepted only if the moved block matches the real locus on (i) the share of credible-set PIP in any open
  peak (bins 0, (0, .25], (.25, .5], (.5, .75], (.75, 1]); (ii) the stratum of the distance from the top-PIP variant to
  the nearest TSS (config `matched_null.tss_distance_edges`); (iii) the anchor's MAF bin (0-0.1, ..., 0.4-0.5);
- anchors are autosomal and exclude the configured regions (MHC, APOE) and `lead_exclusion_bp` either side of every
  locus lead in the assignment table; anchors are drawn from those matching (ii) and (iii), and a locus fails if
  `max_tries` consecutive tries do not match (i); failed loci are counted and left out;
- statistic per draw: the trait's mean share in the cell type (or group) over its loci;
- `draws` draws, numpy default_rng(seed) for the trait. One-sided p = (1 + #{null >= observed}) / (1 + draws).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from .io import require
from .scores import peak_index


def tss_table(tx: pd.DataFrame) -> dict[int, np.ndarray]:
    """chr -> sorted TSS positions. Accepts (chr, tss) or transcripts (chr, strand, txStart [0-based], txEnd)."""
    tx = tx.copy()
    if "tss" not in tx.columns:
        require(tx, ["chr", "strand", "txStart", "txEnd"], "TSS table")
        tx["tss"] = np.where(tx["strand"] == "+", tx["txStart"] + 1, tx["txEnd"])
    ch = tx["chr"].astype(str).str.replace("chr", "", regex=False)
    tx["c"] = ch
    return {int(c): np.sort(g["tss"].to_numpy(np.int64)) for c, g in tx.groupby("c") if c.isdigit()}


def dist_tss(tss: dict, ch: np.ndarray, pos: np.ndarray) -> np.ndarray:
    """Distance from each position to the nearest TSS on its chromosome; 10**9 where the chromosome has none."""
    out = np.full(len(pos), 10**9, dtype=np.int64)
    for c in np.unique(ch):
        t = tss.get(int(c))
        if t is None:
            continue
        m = ch == c; p = pos[m]; j = np.searchsorted(t, p)
        lo = np.abs(p - t[np.clip(j - 1, 0, len(t) - 1)]); hi = np.abs(t[np.clip(j, 0, len(t) - 1)] - p)
        out[m] = np.minimum(lo, hi)
    return out


def run_null(asg_all: pd.DataFrame, cs: pd.DataFrame, peaks: pd.DataFrame, anchors: pd.DataFrame, tss: pd.DataFrame,
             trait: str, cfg: dict, n_draws: int | None = None, log=print) -> dict[str, pd.DataFrame]:
    """Matched null for one trait, as described above.

    asg_all: the trait's `l2c assign` output; anchors: the trait's SNP table; tss: TSS or transcript table.
    Returns "summary" (one row per statistic), "draws" (one column per statistic) and "failed" (loci without draws).
    """
    cts = cfg["cell_types"]; nc = cfg["matched_null"]; seed = int(cfg["seed"])
    NDRAW = int(nc["draws"] if n_draws is None else n_draws)
    DIST_EDGES = np.array(nc["tss_distance_edges"]); OPEN_EDGES = list(nc["open_share_edges"]); MAX_TRIES = int(nc["max_tries"])
    STATS = list(nc["statistics"].items())
    for alias, name in [("chr_num", "chr"), ("MAF", "maf")]:
        if name not in anchors.columns and alias in anchors.columns:
            anchors = anchors.rename(columns={alias: name})
    require(anchors, ["chr", "pos_hg38", "maf"], "anchor SNP table")
    require(cs, ["locus_id", "chr", "pos_hg38", "pip", "cs_id"], "credible-set table")
    OPEN = np.column_stack([peaks[f"open_{c}"].to_numpy(bool) for c in cts])
    SPEC = np.column_stack([peaks[f"spec_score_{c}"].to_numpy(np.float64) for c in cts])
    W = OPEN * SPEC
    ANYOPEN = OPEN.any(axis=1)
    TSS = tss_table(tss)

    def open_bin(share):
        return np.digitize(share, OPEN_EDGES, right=True)

    asg = asg_all[asg_all["primary"].astype(bool)]
    Ccols = [f"C_{c}" for c in cts]
    asg = asg[asg[Ccols].sum(axis=1) > 0].reset_index(drop=True)
    cs = cs[(cs["cs_id"] > 0) & cs["locus_id"].isin(asg["locus_id"])]
    cs = cs.groupby(["locus_id", "chr", "pos_hg38"], as_index=False)["pip"].max()

    a0 = anchors.rename(columns={"chr": "chr_num", "maf": "MAF"})
    a0 = a0.assign(chr_num=pd.to_numeric(a0["chr_num"].astype(str).str.replace("chr", "", regex=False), errors="coerce"))
    g = a0[a0["chr_num"].between(1, 22)][["chr_num", "pos_hg38", "MAF"]].copy()
    g["chr_num"] = g["chr_num"].astype(int); g["pos_hg38"] = g["pos_hg38"].astype(np.int64)
    excl = np.zeros(len(g), bool)
    for r in cfg["excluded_regions"].values():
        excl |= ((g["chr_num"] == int(r["chr"])) & g["pos_hg38"].between(int(r["start"]), int(r["end"]))).to_numpy()
    lb = int(nc["lead_exclusion_bp"])
    for _, l in asg_all.iterrows():
        lc = int(str(l["chr"]).replace("chr", ""))
        excl |= ((g["chr_num"] == lc) & g["pos_hg38"].between(int(l["lead_pos_hg38"]) - lb, int(l["lead_pos_hg38"]) + lb)).to_numpy()
    g = g[~excl].reset_index(drop=True)
    g["dbin"] = np.digitize(dist_tss(TSS, g["chr_num"].to_numpy(), g["pos_hg38"].to_numpy()), DIST_EDGES) - 1
    g["mbin"] = np.clip((g["MAF"].to_numpy() * 10).astype(int), 0, 4)
    groups = {k: v.to_numpy() for k, v in g.groupby(["dbin", "mbin"]).groups.items()}
    G_CHR = g["chr_num"].to_numpy(); G_POS = g["pos_hg38"].to_numpy()
    maf = a0[["chr_num", "pos_hg38", "MAF"]].drop_duplicates(["chr_num", "pos_hg38"]).set_index(["chr_num", "pos_hg38"])["MAF"]
    log(f"{trait}: {len(asg)} loci, anchors {len(g):,} after exclusions")

    rng = np.random.default_rng(seed)
    obs_share = asg[Ccols].to_numpy() / asg[Ccols].to_numpy().sum(axis=1, keepdims=True)
    null_shares = np.zeros((NDRAW, len(asg), len(cts)))
    failed = []
    for li, l in asg.iterrows():
        v = cs[cs["locus_id"] == l["locus_id"]]
        top = v.loc[v["pip"].idxmax()]
        off = v["pos_hg38"].to_numpy(np.int64) - int(top["pos_hg38"]); pip = v["pip"].to_numpy(np.float64)
        tch = int(str(top["chr"]).replace("chr", ""))
        ch = np.full(len(v), tch)
        pi = peak_index(ch, v["pos_hg38"].to_numpy(), peaks)
        real_open = pip[(pi >= 0)].dot(ANYOPEN[pi[pi >= 0]]) / pip.sum() if (pi >= 0).any() else 0.0
        ob = int(open_bin(np.array([real_open]))[0])
        db = int(np.digitize(dist_tss(TSS, np.array([tch]), np.array([int(top["pos_hg38"])])), DIST_EDGES)[0] - 1)
        mb = int(np.clip(int(maf.get((tch, int(top["pos_hg38"])), 0.2) * 10), 0, 4))
        cand = groups.get((db, mb))
        if cand is None or len(cand) == 0:
            failed.append((l["locus_id"], "no anchor in stratum")); continue
        acc = []; streak = 0
        while len(acc) < NDRAW:
            b = rng.choice(cand, size=4000)
            ach = G_CHR[b]; apos = G_POS[b]
            P = apos[:, None] + off[None, :]
            CH = np.repeat(ach, len(off))
            pidx = peak_index(CH, P.ravel(), peaks).reshape(P.shape)
            inside = pidx >= 0
            ao = np.where(inside, ANYOPEN[np.where(inside, pidx, 0)], False)
            share = (ao * pip[None, :]).sum(axis=1) / pip.sum()
            ok = open_bin(share) == ob
            for k in range(len(b)):
                if ok[k]:
                    acc.append(pidx[k]); streak = 0
                    if len(acc) == NDRAW:
                        break
                else:
                    streak += 1
                    if streak >= MAX_TRIES:
                        break
            if streak >= MAX_TRIES:
                break
        if len(acc) < NDRAW:
            failed.append((l["locus_id"], f"draw failed after {MAX_TRIES} tries")); continue
        PI = np.array(acc)
        ins = PI >= 0
        Wd = np.where(ins[:, :, None], W[np.where(ins, PI, 0)], 0.0)
        C = (Wd * pip[None, :, None]).sum(axis=1)
        tot = C.sum(axis=1, keepdims=True)
        null_shares[:, li, :] = np.divide(C, tot, out=np.zeros_like(C), where=tot > 0)

    keep = np.array([lid not in {f[0] for f in failed} for lid in asg["locus_id"]], dtype=bool)
    log(f"{trait}: matched {int(keep.sum())} of {len(asg)} loci; failed {len(failed)}")
    rows, draws = [], {}
    for name, cols in STATS:
        j = [cts.index(c) for c in cols]
        if not keep.any():
            rows.append({"trait": trait, "statistic": f"mean {name} share", "loci_used": 0, "loci_failed": len(failed),
                         "observed": np.nan, "null_mean": np.nan, "null_q95": np.nan, "p_one_sided": np.nan,
                         "n_draws": NDRAW, "seed": seed})
            draws[name] = np.full(NDRAW, np.nan)
            continue
        obs = obs_share[keep][:, j].sum(axis=1).mean()
        nul = null_shares[:, keep][:, :, j].sum(axis=2).mean(axis=1)
        draws[name] = nul
        rows.append({"trait": trait, "statistic": f"mean {name} share", "loci_used": int(keep.sum()), "loci_failed": len(failed),
                     "observed": obs, "null_mean": nul.mean(), "null_q95": np.quantile(nul, 0.95),
                     "p_one_sided": (1 + int((nul >= obs).sum())) / (1 + NDRAW), "n_draws": NDRAW, "seed": seed})
    return {"summary": pd.DataFrame(rows), "draws": pd.DataFrame(draws),
            "failed": pd.DataFrame(failed, columns=["locus_id", "reason"])}
