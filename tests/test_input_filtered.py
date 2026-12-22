"""input_filtered: true computes QC metrics but flags no MAD outliers; false flags as before; missing is an error.

Run (scanpyenv): python -m pytest -s tests/test_input_filtered.py
Synthetic data only (no files, no Gemma calls).
"""
import os
import subprocess
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest

BIN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin")
sys.path.insert(0, BIN)
from qc_utils import MAD_OUTLIER_COLUMNS, get_lm, get_qc_metrics, is_outlier, parse_input_filtered  # noqa: E402

NMADS = {"umi": 3, "genes": 3.5, "counts": 3, "mito": 10}
QC_METRICS = ["total_counts", "n_genes_by_counts", "log1p_total_counts", "log1p_n_genes_by_counts", "pct_counts_mito"]


def make_query(n_cells=400, n_genes=200, seed=0):
    """Counts with a few low-depth, high-depth and high-mito cells, and some Scrublet doublets already called."""
    rng = np.random.default_rng(seed)
    X = rng.negative_binomial(3, 0.3, size=(n_cells, n_genes)).astype(np.float32)
    X[:8] *= 0.02          # low depth
    X[8:16] *= 20          # high depth
    names = [f"MT-G{j}" for j in range(5)] + [f"G{j}" for j in range(5, n_genes)]
    X[16:24, :5] *= 60     # high mito
    obs = pd.DataFrame({"sample_id": "S1", "cell_id": [f"c{i}" for i in range(n_cells)]},
                       index=[f"c{i}" for i in range(n_cells)])
    obs["predicted_doublet"] = False
    obs.iloc[[30, 31, 32], obs.columns.get_loc("predicted_doublet")] = True
    q = ad.AnnData(X=X, obs=obs, var=pd.DataFrame({"feature_name": names}, index=names))
    q.raw = q.copy()
    return q


def test_false_flags_as_before():
    q = get_qc_metrics(make_query(), nmads=NMADS, input_filtered=False)
    # the same per-metric rules as before the setting existed
    for key, metric in {"umi": "log1p_total_counts", "genes": "log1p_n_genes_by_counts", "mito": "pct_counts_mito"}.items():
        np.testing.assert_array_equal(q.obs[f"{key}_outlier"].to_numpy(), is_outlier(q, metric, NMADS[key]).to_numpy())
    lm = get_lm(q, nmads=NMADS["counts"])
    pred = q.obs["log1p_total_counts"] * lm["slope"] + lm["intercept"]
    resid = q.obs["log1p_n_genes_by_counts"] - pred
    expected_counts = (resid < -lm["intercept_adjustment"]) | (resid > lm["intercept_adjustment"])
    np.testing.assert_array_equal(q.obs["counts_outlier"].to_numpy(), expected_counts.to_numpy())
    assert q.obs[MAD_OUTLIER_COLUMNS].any(axis=None)  # the planted outliers are flagged
    np.testing.assert_array_equal(q.obs["non_outlier"].to_numpy(),
                                  ~q.obs[MAD_OUTLIER_COLUMNS + ["predicted_doublet"]].any(axis=1).to_numpy())


def test_true_metrics_but_no_mad_flags():
    unfilt = get_qc_metrics(make_query(), nmads=NMADS, input_filtered=False)
    filt = get_qc_metrics(make_query(), nmads=NMADS, input_filtered=True)
    # metrics are still computed, identically
    pd.testing.assert_frame_equal(filt.obs[QC_METRICS], unfilt.obs[QC_METRICS])
    # no MAD flags, boolean dtype kept for the CLC writer
    for col in MAD_OUTLIER_COLUMNS:
        assert filt.obs[col].dtype == bool
        assert not filt.obs[col].any()
    # Scrublet doublets are still reported but no longer count as outliers
    np.testing.assert_array_equal(filt.obs["predicted_doublet"].to_numpy(), unfilt.obs["predicted_doublet"].to_numpy())
    assert filt.obs["non_outlier"].all()


def test_true_mask_is_empty_and_clc_keeps_doublets(tmp_path, monkeypatch):
    pytest.importorskip("upsetplot")
    from process_QC import write_clc_files, write_mask_file
    monkeypatch.chdir(tmp_path)
    q = get_qc_metrics(make_query(), nmads=NMADS, input_filtered=True)
    cols = ["non_outlier"] + MAD_OUTLIER_COLUMNS + ["predicted_doublet"]
    mask = write_mask_file(q, "study", metrics=cols, input_filtered=True)
    assert (mask["value"] == "true").sum() == 0
    assert (write_mask_file(get_qc_metrics(make_query(), nmads=NMADS, input_filtered=False), "study", metrics=cols)["value"] == "true").sum() >= 3
    write_clc_files(q, "study", metrics=MAD_OUTLIER_COLUMNS + ["predicted_doublet"])
    clc = pd.read_csv(tmp_path / "study_clc.tsv", sep="\t")
    assert set(clc.loc[clc["category"].isin(MAD_OUTLIER_COLUMNS), "value"]) == {False}
    assert (clc.loc[clc["category"] == "predicted_doublet", "value"]).sum() == 3


def test_missing_is_an_error():
    with pytest.raises(TypeError):
        get_qc_metrics(make_query(), nmads=NMADS)  # no default
    for bad in (None, "", "yes", "1", "filtered"):
        with pytest.raises(ValueError, match="input_filtered"):
            parse_input_filtered(bad)
    assert parse_input_filtered("TRUE") is True and parse_input_filtered("false") is False
    assert parse_input_filtered(True) is True


def test_process_qc_requires_flag():
    pytest.importorskip("upsetplot")
    cmd = [sys.executable, os.path.join(BIN, "process_QC.py"), "--query_path", "x.h5ad",
           "--assigned_celltypes_paths", "a.tsv", "--nmads", "{}", "--sample_meta", "m.tsv"]
    out = subprocess.run(cmd, capture_output=True, text=True)
    assert out.returncode == 2
    assert "--input_filtered" in out.stderr
    out = subprocess.run(cmd + ["--input_filtered", "maybe"], capture_output=True, text=True)
    assert out.returncode == 2 and "invalid choice" in out.stderr
