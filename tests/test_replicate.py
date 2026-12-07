"""Tests of `l2c replicate`: intervals, Cohen's kappa against external peaks and the donor bootstrap."""
import numpy as np
import pandas as pd
import pytest

from locus2cell.replicate import in_intervals, kappa, run_bootstrap, run_intervals, run_snatac

from .conftest import CTS, make_peaks


def assignment(labels, C=None, E=None):
    n = len(labels)
    a = pd.DataFrame({"locus_id": [f"L{i}" for i in range(n)], "primary": True,
                      "assigned_combined": labels, "assigned_chromatin_only": labels, "assigned_coloc_only": labels,
                      "class_combined": ["specific" if x != "none" else "unassigned" for x in labels]})
    for c in CTS:
        a[f"C_{c}"] = 0.0 if C is None else C[c]
        a[f"E_{c}"] = 0.0 if E is None else E[c]
    return a


def test_in_intervals_half_open():
    iv = pd.DataFrame({"chr": ["chr1"], "start": [100], "end": [200]})
    assert in_intervals(np.array([1, 1, 1, 2]), np.array([100, 101, 200, 150]), iv).tolist() == [False, True, True, False]


def test_kappa_values():
    assert kappa(["a", "b", "a", "b"], ["a", "b", "a", "b"]) == pytest.approx(1.0)
    assert kappa(["a", "a", "b", "b"], ["a", "b", "a", "b"]) == pytest.approx(0.0)


def test_intervals_perfect_agreement(cfg):
    cfg["replicate"]["interval_permutations"] = 199
    labels = ["Microglia", "Excitatory_Neurons", "Astrocytes", "Oligodendrocytes"] * 5
    a = assignment(labels)
    kind = {"Microglia": "Microglia", "Excitatory_Neurons": "Neurons", "Astrocytes": "Astrocytes", "Oligodendrocytes": "Oligodendrocytes"}
    cs = pd.DataFrame({"locus_id": a["locus_id"], "chr": 1, "pos_hg38": np.arange(len(a)) * 1000 + 500, "pip": 1.0, "cs_id": 1})
    iv = pd.DataFrame({"chr": "chr1", "start": cs["pos_hg38"] - 10, "end": cs["pos_hg38"] + 10, "cell_type": [kind[x] for x in labels]})
    res = run_intervals(a, cs, iv, "T", cfg)
    s = res["summary"].set_index("map")
    assert s.loc["combined", "loci_evaluated"] == 20
    assert s.loc["combined", "mean_own_minus_other"] == pytest.approx(1.0)
    assert s.loc["combined", "empirical_p"] == pytest.approx(1 / 200)
    assert (res["per_locus"]["own_minus_other"] == 1.0).all()


def test_snatac_same_peaks_gives_kappa_one(cfg):
    cfg["replicate"]["kappa_permutations"] = 199
    types = cfg["replicate"]["snatac_types"]
    rows, C, labels = [], {c: [] for c in CTS}, []
    for i in range(20):
        t = types[i % len(types)]
        rows.append((1, i * 1000, i * 1000 + 100, {t: 1.0}))
        labels.append(t)
        for c in CTS:
            C[c].append(1.0 if c == t else 0.0)
    peaks = make_peaks(rows)
    a = assignment(labels, C=C)
    cs = pd.DataFrame({"locus_id": a["locus_id"], "chr": 1, "pos_hg38": np.arange(20) * 1000 + 50, "pip": 1.0, "cs_id": 1})
    res = run_snatac(a, cs, peaks, "T", cfg)
    assert res["summary"]["kappa"].iloc[0] == pytest.approx(1.0)
    assert (res["per_locus"]["reference"] == res["per_locus"]["external"]).all()


def test_bootstrap_stable_when_every_donor_agrees(cfg):
    cfg["bootstrap"]["replicates"] = 20
    peaks = make_peaks([(1, 0, 100, {}), (1, 1000, 1100, {})])
    labels = ["Microglia", "Oligodendrocytes"]
    C = {c: [1.0 if c == "Microglia" else 0.0, 1.0 if c == "Oligodendrocytes" else 0.0] for c in CTS}
    a = assignment(labels, C=C)
    cs = pd.DataFrame({"locus_id": ["L0", "L1"], "chr": 1, "pos_hg38": [50, 1050], "pip": 1.0, "cs_id": 1})
    pb = {"peak_id": ["p0", "p1", "other"]}
    for d in ["d1", "d2", "d3"]:
        for c in CTS:
            pb[f"{c}|{d}"] = [100.0 if c == "Microglia" else 0.0, 100.0 if c == "Oligodendrocytes" else 0.0, 1e5]
    res = run_bootstrap(a, cs, peaks, pd.DataFrame(pb), "T", cfg, log=lambda *_: None)
    assert (res["per_locus"]["stability"] == 1.0).all()
    assert res["summary"]["donors"].iloc[0] == 3
