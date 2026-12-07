"""Tests of `l2c tables` and of the command-line interface."""
import pandas as pd

from locus2cell.assign import prepare_loci, run_assign
from locus2cell.cli import main
from locus2cell.tables import build_table


def toy_assignment(toy, cfg):
    return run_assign(prepare_loci(toy["loci"], "T", cfg, finemap=toy["finemap"]), toy["cs"], toy["coloc"], toy["peaks"], "T", cfg)


def test_table_support(toy, cfg):
    a = toy_assignment(toy, cfg)
    genes = pd.DataFrame({"gene": ["G1", "G2"], "chr": ["chr1", "chr1"], "tss": [4000, 26_000], "gene_type": "protein_coding"})
    iv = pd.DataFrame({"map": "combined", "locus_id": ["L1", "L2"], "own_minus_other": [0.4, -0.1]})
    sn = pd.DataFrame({"locus_id": ["L1", "L2"], "reference": ["Microglia", "Excitatory_Neurons"], "external": ["Microglia", "Microglia"]})
    st = pd.DataFrame({"locus_id": ["L1", "L2"], "stability": [0.95, 0.5]})
    paired = {"other_gwas": pd.DataFrame({"locus_id": ["L1"], "assigned": ["Microglia"]})}
    t = build_table(a, "T", cfg, coloc=toy["coloc"], genes=genes, intervals=iv, snatac=sn, stability=st, paired=paired).set_index("locus_id")
    assert t.index.tolist() == ["L1", "L2"]                       # L3 is not primary
    assert t.loc["L1", "support"] == "4/4" and t.loc["L2", "support"] == "0/3"
    assert t.loc["L1", "nearest_gene"] == "G1 (1 kb)"
    assert t.loc["L1", "top_coloc_gene"] == "GA (0.70)"
    assert t.loc["L2", "other_gwas_assignment"] == "no paired primary locus"
    assert t.loc["L1", "suggested_cell_model"] == "iPSC-derived microglia"


def test_cli_assign_then_tables(toy, tmp_path, capsys):
    paths = {}
    for k in ["loci", "finemap", "cs", "coloc", "peaks"]:
        paths[k] = tmp_path / f"{k}.csv"
        toy[k].to_csv(paths[k], index=False)
    out = tmp_path / "out" / "assignment_T.csv"
    rc = main(["assign", "--trait", "T", "--loci", str(paths["loci"]), "--finemap", str(paths["finemap"]),
               "--credible-sets", str(paths["cs"]), "--coloc", str(paths["coloc"]), "--peaks", str(paths["peaks"]),
               "--tier", "gws", "--out", str(out), "--counts", str(tmp_path / "out" / "counts.csv")])
    assert rc == 0
    a = pd.read_csv(out).set_index("locus_id")
    assert a.loc["L1", "assigned_combined"] == "Microglia"
    tab = tmp_path / "out" / "table.csv"
    main(["tables", "--trait", "T", "--assignment", str(out), "--coloc", str(paths["coloc"]), "--out", str(tab)])
    assert len(pd.read_csv(tab)) == 2


def test_cli_config_override(toy, tmp_path):
    paths = {}
    for k in ["loci", "cs", "coloc", "peaks"]:
        paths[k] = tmp_path / f"{k}.csv"
        toy[k].to_csv(paths[k], index=False)
    y = tmp_path / "c.yaml"
    y.write_text("pph4_threshold: 0.3\n", encoding="utf-8")
    out = tmp_path / "a.csv"
    main(["--config", str(y), "assign", "--trait", "T", "--loci", str(paths["loci"]), "--credible-sets", str(paths["cs"]),
          "--coloc", str(paths["coloc"]), "--peaks", str(paths["peaks"]), "--out", str(out)])
    assert pd.read_csv(out).set_index("locus_id").loc["L1", "E_Astrocytes"] == 0.4
