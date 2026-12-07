"""Reproduces the study's assignment table for AD (Bellenguez 2022) byte for byte.

The test needs intermediate files of the study, which are not part of this repository, and is skipped unless these
environment variables are set:

- L2C_STUDY_INPUTS: one or more folders, separated by the system path separator, holding
  loci_AD_Bellenguez2022.csv, locus_finemap_AD_Bellenguez2022.csv, credible_sets_AD_Bellenguez2022.parquet,
  coloc_all_traits_celltypes.parquet, coloc_scz_ibd.parquet, coloc_AD_Uffelmann2026.parquet and
  peaks_v5_annotated.parquet (the file names used in the study);
- L2C_STUDY_EXPECTED: the study's assignment_AD_Bellenguez2022.csv.

The same scores can be rebuilt for every trait from the study's Zenodo data files D1 (credible sets with peak
overlap) and D2 (colocalisation), as described in that deposit's README.
"""
import os
from pathlib import Path

import pandas as pd
import pytest

from locus2cell.assign import prepare_loci, run_assign
from locus2cell.config import load_config
from locus2cell.io import read_table

IN = os.environ.get("L2C_STUDY_INPUTS")
EXP = os.environ.get("L2C_STUDY_EXPECTED")


@pytest.mark.skipif(not (IN and EXP), reason="study inputs not available (set L2C_STUDY_INPUTS and L2C_STUDY_EXPECTED)")
def test_ad_bellenguez_assignment_is_reproduced(tmp_path):
    dirs = [Path(x) for x in IN.split(os.pathsep)]; t = "AD_Bellenguez2022"

    def find(name):
        hits = [d / name for d in dirs if (d / name).exists()]
        assert hits, f"{name} not found in L2C_STUDY_INPUTS"
        return hits[0]
    cfg = load_config()
    loci = prepare_loci(read_table(find(f"loci_{t}.csv")), t, cfg, finemap=read_table(find(f"locus_finemap_{t}.csv")), tier="gws")
    coloc = pd.concat([read_table(find(f)) for f in ["coloc_all_traits_celltypes.parquet", "coloc_scz_ibd.parquet",
                                                   "coloc_AD_Uffelmann2026.parquet"]], ignore_index=True)
    cols = ["chr", "start", "end"] + [f"{p}_{c}" for c in cfg["cell_types"] for p in ["open", "spec_score"]]
    peaks = read_table(find("peaks_v5_annotated.parquet"), columns=cols)
    out = run_assign(loci, read_table(find(f"credible_sets_{t}.parquet")), coloc, peaks, t, cfg)
    f = tmp_path / f"assignment_{t}.csv"
    out.to_csv(f, index=False)
    assert f.read_bytes() == Path(EXP).read_bytes()
    # the MHC and APOE flags computed from the config equal the study's flags
    raw = read_table(find(f"loci_{t}.csv"))
    flags = prepare_loci(raw.drop(columns=["mhc", "apoe_region"]), t, cfg)
    assert (flags["mhc"].to_numpy() == raw["mhc"].to_numpy()).all()
    assert (flags["apoe_region"].to_numpy() == raw["apoe_region"].to_numpy()).all()
