"""Scrublet runs per sample and skips samples below the cell threshold instead of pooling the cohort.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -m pytest -s tests/test_scrublet_per_sample.py
"""
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd

BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin")
sys.path.insert(0, BIN)
import scanpy as sc  # noqa: E402
from qc_utils import run_scrublet_per_sample  # noqa: E402


def make_adata(sizes, n_genes=300, seed=0):
    rng = np.random.default_rng(seed)
    X = rng.negative_binomial(2, 0.3, size=(sum(sizes.values()), n_genes)).astype(np.float32)
    samples = np.repeat(list(sizes), list(sizes.values()))
    obs = pd.DataFrame({"sample_id": samples}, index=[f"c{i}" for i in range(len(samples))])
    return ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=[f"g{j}" for j in range(n_genes)]))


def test_small_sample_skipped_others_per_sample(capsys):
    sizes = {"A": 200, "B": 150, "tiny": 5}
    adata = make_adata(sizes)
    skipped = run_scrublet_per_sample(adata, min_cells=30)
    assert skipped == ["tiny"]
    assert "tiny (5 cells)" in capsys.readouterr().out

    tiny = adata.obs["sample_id"] == "tiny"
    assert adata.obs.loc[tiny, "doublet_score"].isna().all()
    assert not adata.obs.loc[tiny, "predicted_doublet"].any()
    assert adata.obs.loc[~tiny, "doublet_score"].notna().all()
    assert adata.obs["predicted_doublet"].dtype == bool

    # scores for the large samples match a per-sample run without the tiny sample (no pooling)
    ref = make_adata(sizes)
    ref = ref[ref.obs["sample_id"] != "tiny"].copy()
    sc.pp.scrublet(ref, batch_key="sample_id")
    np.testing.assert_allclose(adata.obs.loc[~tiny, "doublet_score"].to_numpy(), ref.obs["doublet_score"].to_numpy())


def test_no_small_samples_runs_in_place():
    adata = make_adata({"A": 120, "B": 100})
    assert run_scrublet_per_sample(adata, min_cells=30) == []
    assert adata.obs["doublet_score"].notna().all()


def test_all_samples_small():
    adata = make_adata({"A": 10, "B": 12})
    assert run_scrublet_per_sample(adata, min_cells=30) == ["A", "B"]
    assert adata.obs["doublet_score"].isna().all()
    assert not adata.obs["predicted_doublet"].any()
