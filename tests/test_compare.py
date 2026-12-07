"""Tests of `l2c compare`: differences, permutation p-values, reproducibility and left-out loci."""
import numpy as np
import pytest

from locus2cell.compare import run_compare

from .conftest import share_table


@pytest.fixture
def fast(cfg):
    cfg["compare"]["permutations"] = 999
    cfg["compare"]["bootstrap"] = 200
    return cfg


def tables():
    rng = np.random.default_rng(1)
    return {"X": share_table(rng, 30, "Microglia", 3.0), "Y": share_table(rng, 30, "Excitatory_Neurons", 3.0),
            "Z": share_table(rng, 30, "Astrocytes", 0.0)}


def test_difference_and_p(fast):
    t = tables()
    res = run_compare(t, [("a", "X", "Z", "Microglia"), ("b", "Y", "Z", "Neurons"), ("n", "Z", "X", "Microglia")], fast)
    C = res["contrasts"].set_index("contrast")
    a = t["X"][[c for c in t["X"].columns if c.startswith("C_")]].to_numpy()
    sx = (a / a.sum(axis=1, keepdims=True))[:, 4].mean()
    assert C.loc["a", "mean_share_trait"] == pytest.approx(sx)
    assert C.loc["a", "p_one_sided"] == pytest.approx(1 / 1000)
    assert C.loc["b", "p_one_sided"] == pytest.approx(1 / 1000)
    assert C.loc["n", "p_one_sided"] > 0.5
    assert (C["q_bh"] >= C["p_one_sided"]).all()
    F = res["fisher"].set_index("contrast")
    assert F.loc["a", "p_one_sided"] < 0.01


def test_each_contrast_reproducible_on_its_own(fast):
    t = tables()
    one = run_compare(t, [("a", "X", "Z", "Microglia")], fast)["contrasts"]
    two = run_compare(t, [("n", "Z", "X", "Microglia"), ("a", "X", "Z", "Microglia")], fast)["contrasts"]
    assert one.loc[0, "null_mean"] == two.loc[1, "null_mean"]
    assert one.loc[0, "p_one_sided"] == two.loc[1, "p_one_sided"]


def test_all_zero_loci_are_left_out(fast):
    t = tables()
    t["X"].loc[0, [c for c in t["X"].columns if c.startswith("C_")]] = 0.0
    used = run_compare(t, [("a", "X", "Z", "Microglia")], fast)["loci_used"].set_index("trait")
    assert used.loc["X", "excluded_all_zero"] == 1 and used.loc["X", "used"] == 29


def test_mean_share_ci_contains_mean(fast):
    ms = run_compare(tables(), [("a", "X", "Z", "Microglia")], fast)["mean_shares"]
    assert ((ms["ci_low"] <= ms["mean_share"]) & (ms["mean_share"] <= ms["ci_high"])).all()


def test_unknown_trait(fast):
    with pytest.raises(ValueError, match="no assignment table"):
        run_compare(tables(), [("a", "X", "W", "Microglia")], fast)
