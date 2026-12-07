"""Tests of the per-locus scores and the assignment rule, checked by hand."""
import numpy as np
import pandas as pd
import pytest

from locus2cell.scores import assign, bh, chromatin_scores, coloc_scores, peak_index

from .conftest import CTS


def test_peak_index_half_open(toy):
    pk = toy["peaks"]
    idx = peak_index(np.array([1, 1, 1, 1, 2]), np.array([1000, 1001, 2000, 2001, 1500]), pk)
    assert idx.tolist() == [-1, 0, 0, -1, -1]       # start < pos <= end; no peaks on chr2


def test_chromatin_scores_by_hand(toy):
    cs = toy["cs"][toy["cs"]["cs_id"] > 0]
    C = chromatin_scores(cs, toy["peaks"], CTS)
    assert C.loc["L1", "Microglia"] == pytest.approx(0.6 * 0.8 + 0.3 * 0.5)
    assert C.loc["L1", "Astrocytes"] == pytest.approx(0.6 * 0.2)
    assert C.loc["L1", "Excitatory_Neurons"] == pytest.approx(0.3 * 0.5)
    assert C.loc["L2"].sum() == 0
    assert C.loc["L3", "Oligodendrocytes"] == pytest.approx(1.0)


def test_coloc_scores_window_and_cell_type(toy, cfg):
    E = coloc_scores(toy["loci"], toy["coloc"], "T", CTS, cfg["coloc_cell_types"])
    assert E.loc["L1", "Microglia"] == 0.7           # the chr2 gene with PP.H4 0.99 is outside the window
    assert E.loc["L1", "Astrocytes"] == 0.4
    assert E.loc["L2", "Excitatory_Neurons"] == 0.9
    assert E.loc["L3"].sum() == 0
    assert coloc_scores(toy["loci"], toy["coloc"], "other trait", CTS, cfg["coloc_cell_types"]).to_numpy().sum() == 0


def test_assign_classes_and_ties():
    A = pd.DataFrame([[0, 0, 0, 0, 3, 1, 0],      # specific (0.75)
                      [1, 0, 1, 0, 1, 0, 0],      # shared, tie resolved by order
                      [0] * 7], columns=CTS, index=["a", "b", "c"])
    r = assign(A, CTS)
    assert r.loc["a", "assigned"] == "Microglia" and r.loc["a", "class"] == "specific"
    assert r.loc["a", "top_share"] == pytest.approx(0.75) and not r.loc["a", "tie"]
    assert r.loc["b", "assigned"] == "Astrocytes" and r.loc["b", "class"] == "shared" and r.loc["b", "tie"]
    assert r.loc["c", "assigned"] == "none" and r.loc["c", "class"] == "unassigned"


def test_bh_known_values():
    q = bh([0.01, 0.04, 0.03, 0.5])
    assert q.tolist() == pytest.approx([0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.5])
