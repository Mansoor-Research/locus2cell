"""Tests of `l2c assign`: scores, threshold, primary flags and counts."""
import pytest

from locus2cell.assign import MAPS, counts, prepare_loci, run_assign


def run(toy, cfg, thr=None, finemap=True):
    loci = prepare_loci(toy["loci"], "T", cfg, finemap=toy["finemap"] if finemap else None, tier="gws")
    return run_assign(loci, toy["cs"], toy["coloc"], toy["peaks"], "T", cfg, thr).set_index("locus_id")


def test_scores_and_threshold(toy, cfg):
    out = run(toy, cfg)
    assert out.loc["L1", "C_Microglia"] == pytest.approx(0.63)
    assert out.loc["L1", "E_Microglia"] == 0.7
    assert out.loc["L1", "E_Astrocytes"] == 0.0                  # PP.H4 0.4 is below 0.5
    assert out.loc["L1", "A_Microglia"] == pytest.approx(1.33)
    assert out.loc["L1", "n_cs_variants"] == 3                   # the cs_id 0 variant is not counted
    assert out.loc["L1", "assigned_combined"] == "Microglia"
    assert out.loc["L1", "class_combined"] == "specific"
    assert out.loc["L2", "assigned_combined"] == "Excitatory_Neurons"
    assert out.loc["L2", "class_chromatin_only"] == "unassigned"
    shares = out.loc["L1", [c for c in out.columns if c.startswith("share_")]]
    assert shares.sum() == pytest.approx(1.0)


def test_lower_threshold_counts_weaker_coloc(toy, cfg):
    out = run(toy, cfg, thr=0.3)
    assert out.loc["L1", "E_Astrocytes"] == 0.4


def test_primary_flags_from_config_regions(toy, cfg):
    out = run(toy, cfg)
    assert bool(out.loc["L3", "mhc"]) and not bool(out.loc["L3", "primary"])
    assert out.loc[["L1", "L2"], "primary"].all()


def test_without_finemap_table_loci_count_as_converged(toy, cfg):
    out = run(toy, cfg, finemap=False)
    assert out.loc[["L1", "L2"], "primary"].all()


def test_counts(toy, cfg):
    out = run(toy, cfg).reset_index()
    cnt = counts(out, "T", 0.5, cfg["cell_types"]).set_index("score")
    assert cnt.index.tolist() == MAPS
    assert cnt.loc["combined", "primary_loci"] == 2
    assert cnt.loc["combined", "n_Microglia"] == 1 and cnt.loc["combined", "n_Excitatory_Neurons"] == 1
    assert cnt.loc["chromatin_only", "unassigned"] == 1


def test_missing_column_is_reported(toy, cfg):
    loci = prepare_loci(toy["loci"], "T", cfg)
    with pytest.raises(ValueError, match="pip"):
        run_assign(loci, toy["cs"].drop(columns="pip"), toy["coloc"], toy["peaks"], "T", cfg)
