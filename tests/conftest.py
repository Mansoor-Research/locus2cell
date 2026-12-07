"""Synthetic data for the tests. Small enough to check every score by hand."""
from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from locus2cell.config import load_config

CTS = ["Astrocytes", "Endothelial", "Excitatory_Neurons", "Inhibitory_Neurons", "Microglia", "Oligodendrocytes", "Pericytes"]


@pytest.fixture
def cfg():
    return load_config()


def make_peaks(rows):
    """rows: (chr, start, end, {type: spec}) with the listed types open."""
    out = []
    for i, (ch, s, e, spec) in enumerate(rows):
        r = {"peak_id": f"p{i}", "chr": f"chr{ch}", "start": s, "end": e}
        for c in CTS:
            r[f"open_{c}"] = c in spec
            r[f"spec_score_{c}"] = float(spec.get(c, 0.0))
        out.append(r)
    return pd.DataFrame(out)


@pytest.fixture
def toy():
    """Three loci. L1 (chr1): microglia chromatin plus microglia colocalisation. L2 (chr1): neuron colocalisation only.
    L3: inside the MHC, so not primary."""
    peaks = make_peaks([
        (1, 1000, 2000, {"Microglia": 0.8, "Astrocytes": 0.2}),
        (1, 3000, 4000, {"Excitatory_Neurons": 0.5, "Microglia": 0.5}),
        (1, 6000, 7000, {}),
        (6, 30_000_000, 30_001_000, {"Oligodendrocytes": 1.0}),
    ])
    loci = pd.DataFrame({
        "locus_id": ["L1", "L2", "L3"], "chr": [1, 1, 6], "lead_snp": ["rs1", "rs2", "rs3"],
        "lead_pos_hg38": [5000, 25_000, 30_000_500], "window_start": [0, 20_000, 29_990_000],
        "window_end": [10_000, 30_000, 30_010_000], "tier": "gws", "lead_p": [1e-10, 1e-9, 1e-12]})
    finemap = pd.DataFrame({"locus_id": ["L1", "L2", "L3"], "converged": [True, True, True]})
    cs = pd.DataFrame({
        "locus_id": ["L1", "L1", "L1", "L1", "L2", "L3"],
        "chr": [1, 1, 1, 1, 1, 6],
        "pos_hg38": [1500, 3500, 9000, 2000, 25_000, 30_000_500],
        "pos_hg19": [1500, 3500, 9000, 2000, 25_000, 30_000_500],
        "pip": [0.6, 0.3, 0.05, 0.05, 1.0, 1.0],
        "cs_id": [1, 1, 1, 0, 1, 1]})            # the variant at 2000 is outside the credible set (cs_id 0)
    coloc = pd.DataFrame({
        "trait": "T", "gene_symbol": ["GA", "GB", "GC", "GD"],
        "cell_type": ["Microglia", "Astrocytes", "Excitatory.neurons", "Microglia"],
        "chr": [1, 1, 1, 2], "PP_H4": [0.7, 0.4, 0.9, 0.99], "top_snp_pos_hg38": [2500, 4000, 25_000, 2500]})
    return {"peaks": peaks, "loci": loci, "finemap": finemap, "cs": cs, "coloc": coloc}


def share_table(rng, n, main, weight, prefix="C"):
    """n primary loci whose score is concentrated on `main` with the given weight."""
    M = rng.random((n, len(CTS)))
    M[:, CTS.index(main)] += weight
    a = pd.DataFrame(M, columns=[f"{prefix}_{c}" for c in CTS])
    a["locus_id"] = [f"{main}_{i}" for i in range(n)]
    a["primary"] = True
    a["assigned_chromatin_only"] = np.array(CTS)[M.argmax(axis=1)]
    a["assigned_combined"] = a["assigned_chromatin_only"]
    return a
