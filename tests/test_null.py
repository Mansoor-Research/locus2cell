"""Tests of `l2c null` on a synthetic genome: TSS distances, reproducibility and anchor exclusion."""
import numpy as np
import pandas as pd
import pytest

from locus2cell.assign import prepare_loci, run_assign
from locus2cell.null import dist_tss, run_null, tss_table

from .conftest import CTS, make_peaks


@pytest.fixture
def genome(cfg):
    """Five chromosomes of 2 Mb with a peak every 10 kb (alternately microglia or neuron), loci on chr1, anchors on
    chr2 to chr5."""
    rng = np.random.default_rng(7)
    rows = []
    for ch in range(1, 6):
        for k, s in enumerate(range(5_000, 2_000_000, 10_000)):
            rows.append((ch, s, s + 1_000, {"Microglia": 0.9, "Astrocytes": 0.1} if k % 2 else {"Excitatory_Neurons": 0.7, "Inhibitory_Neurons": 0.3}))
    peaks = make_peaks(rows)
    leads = [105_500, 505_500, 905_500]
    loci = pd.DataFrame({"locus_id": ["A", "B", "C"], "chr": 1, "lead_snp": ["a", "b", "c"], "lead_pos_hg38": leads,
                         "window_start": [p - 50_000 for p in leads], "window_end": [p + 50_000 for p in leads]})
    cs = pd.DataFrame({"locus_id": ["A", "A", "B", "C", "C"], "chr": 1,
                       "pos_hg38": [105_500, 107_000, 505_500, 905_500, 915_500], "pip": [0.7, 0.3, 1.0, 0.5, 0.5], "cs_id": 1})
    coloc = pd.DataFrame(columns=["trait", "cell_type", "chr", "PP_H4", "top_snp_pos_hg38"])
    asg = run_assign(prepare_loci(loci, "T", cfg), cs, coloc, peaks, "T", cfg)
    n = 4000
    anchors = pd.DataFrame({"chr_num": rng.integers(2, 6, n), "pos_hg38": rng.integers(10_000, 1_990_000, n),
                            "MAF": rng.uniform(0.01, 0.5, n)})
    anchors = pd.concat([anchors, pd.DataFrame({"chr_num": 1, "pos_hg38": cs["pos_hg38"], "MAF": 0.25})], ignore_index=True)
    tss = pd.DataFrame({"chr": [f"chr{c}" for c in range(1, 6) for _ in range(40)],
                        "tss": [p for _ in range(1, 6) for p in range(20_000, 2_000_000, 50_000)]})
    cfg["matched_null"]["draws"] = 40
    cfg["matched_null"]["max_tries"] = 2_000
    cfg["matched_null"]["tss_distance_edges"] = [0, 10_000, 1_000_005]
    return asg, cs, peaks, anchors, tss, cfg


def test_tss_distance():
    t = tss_table(pd.DataFrame({"chr": ["chr1", "chr1"], "strand": ["+", "-"], "txStart": [99, 500], "txEnd": [300, 700]}))
    assert t[1].tolist() == [100, 700]
    assert dist_tss(t, np.array([1, 1, 2]), np.array([150, 650, 5])).tolist() == [50, 50, 10**9]


def test_null_runs_and_is_reproducible(genome):
    asg, cs, peaks, anchors, tss, cfg = genome
    r1 = run_null(asg, cs, peaks, anchors, tss, "T", cfg, log=lambda *_: None)
    r2 = run_null(asg, cs, peaks, anchors, tss, "T", cfg, log=lambda *_: None)
    s = r1["summary"].set_index("statistic")
    assert list(s.index) == ["mean Microglia share", "mean Neurons share"]
    assert r1["draws"].shape == (40, 2)
    assert r1["draws"].equals(r2["draws"])
    assert ((s["p_one_sided"] > 0) & (s["p_one_sided"] <= 1)).all()
    assert s["loci_used"].iloc[0] + s["loci_failed"].iloc[0] == 3
    # the null shares are proper shares: microglia plus neurons plus astrocytes cannot exceed 1
    assert (r1["draws"].sum(axis=1) <= 1 + 1e-9).all()


def test_anchors_near_leads_are_excluded(genome):
    asg, cs, peaks, anchors, tss, cfg = genome
    only_chr1 = anchors[anchors["chr_num"] == 1]
    r = run_null(asg, cs, peaks, only_chr1, tss, "T", cfg, log=lambda *_: None)
    assert r["summary"]["loci_failed"].iloc[0] == 3     # every chr1 anchor lies within 1 Mb of a lead
