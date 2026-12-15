"""Sensitivity and specificity of the QC heatmap markers in assets/cell_type_markers.tsv, measured on the
pipeline reference (raw counts, 100 cells per subclass).

For each marker row (organism, level, cell type):
  sensitivity = fraction of cells of that type with at least one marker gene detected (counts > 0)
  specificity = mean over the row's genes of the fraction of all other cells at that level not detecting the gene

References live in MARKER_REF_DIR (default /space/grp/rschwartz/rschwartz/marker-test-refs/<organism>.h5ad,
copies of the whole_cortex reference built by the test_human_local and test_mouse_local profiles).
Types with fewer than MIN_CELLS cells in the reference are skipped. Rows listed in KNOWN_WEAK are expected to
fail and are marked strict xfail, so fixing a row (or breaking a good one) shows up.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -m pytest -s tests/test_marker_performance.py
"""
import os
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "bin"))
from classify_utils import subclassmerged_map  # noqa: E402

REF_DIR = os.environ.get("MARKER_REF_DIR", "/space/grp/rschwartz/rschwartz/marker-test-refs")
MIN_CELLS = 20
MIN_SENSITIVITY = 0.5
MIN_SPECIFICITY = 0.7
# (organism, level, cell_type): measured on the 2024-07-01 reference. Shared deep layer genes (FOXP2, TLE4) and
# low expressed genes (SNCG, PVALB) are the main causes.
KNOWN_WEAK = {
    ("homo_sapiens", "class", "pvalb GABAergic cortical interneuron"): "sensitivity 0.46",
    ("homo_sapiens", "class", "sncg GABAergic cortical interneuron"): "sensitivity 0.07",
    ("homo_sapiens", "subclass", "L6 corticothalamic-projecting glutamatergic cortical neuron"): "specificity 0.67",
    ("homo_sapiens", "subclass", "pvalb GABAergic cortical interneuron"): "sensitivity 0.46",
    ("homo_sapiens", "subclass", "sncg GABAergic cortical interneuron"): "sensitivity 0.07",
    ("homo_sapiens", "subclassmerged", "L6 corticothalamic-projecting glutamatergic cortical neuron"): "specificity 0.67",
    ("homo_sapiens", "subclassmerged", "pvalb GABAergic cortical interneuron"): "sensitivity 0.46",
    ("homo_sapiens", "subclassmerged", "sncg GABAergic cortical interneuron"): "sensitivity 0.07",
    ("mus_musculus", "class", "Cajal-Retzius cell"): "specificity 0.67",
    ("mus_musculus", "class", "deep layer non-IT"): "specificity 0.49",
    ("mus_musculus", "class", "hippocampal neuron"): "sensitivity 0.27",
    ("mus_musculus", "class", "lamp5 GABAergic cortical interneuron"): "specificity 0.61",
    ("mus_musculus", "class", "oligodendrocyte"): "specificity 0.67",
    ("mus_musculus", "subclass", "CA3 hippocampal neuron"): "specificity 0.61",
    ("mus_musculus", "subclass", "Cajal-Retzius cell"): "specificity 0.67",
    ("mus_musculus", "subclass", "L5 extratelencephalic projecting glutamatergic cortical neuron"): "specificity 0.57",
    ("mus_musculus", "subclass", "corticothalamic-projecting glutamatergic cortical neuron"): "specificity 0.28",
    ("mus_musculus", "subclass", "lamp5 GABAergic cortical interneuron"): "specificity 0.61",
    ("mus_musculus", "subclass", "near-projecting glutamatergic cortical neuron"): "specificity 0.47",
}

MARKERS = pd.read_csv(os.path.join(ROOT, "assets", "cell_type_markers.tsv"), sep="\t")
_cache = {}


def _load(organism):
    if organism in _cache:
        return _cache[organism]
    path = os.path.join(REF_DIR, f"{organism}.h5ad")
    if not os.path.exists(path):
        pytest.skip(f"no reference at {path}")
    a = ad.read_h5ad(path)
    a.var_names = a.var["feature_name"].astype(str)
    a = a[:, ~a.var_names.duplicated()].copy()
    rename = pd.read_csv(os.path.join(ROOT, "assets", f"rename_cells_{organism}.tsv"), sep="\t")
    sub = a.obs["subclass_cell_type"].astype(str)
    lab = pd.DataFrame({"subclass": sub.values})
    for level in ("class", "family"):
        m = rename.drop_duplicates("subclass_cell_type").set_index("subclass_cell_type")[f"{level}_cell_type"]
        lab[level] = sub.map(m).values
    if organism == "homo_sapiens":
        m = subclassmerged_map(rename)
        lab["subclassmerged"] = [m[s][0] if s in m else s for s in sub]
    det = (a.X > 0).tocsc()
    _cache[organism] = (a.var_names, det, lab)
    return _cache[organism]


def _rows():
    out = []
    for _, r in MARKERS.iterrows():
        key = (r.organism, r.level, r.cell_type)
        marks = [pytest.mark.xfail(strict=True, reason=KNOWN_WEAK[key])] if key in KNOWN_WEAK else []
        out.append(pytest.param(r.organism, r.level, r.cell_type, r.markers, marks=marks,
                                id=f"{r.organism}|{r.level}|{r.cell_type}"))
    return out


def measure(organism, level, cell_type, markers):
    genes = [g.strip() for g in markers.split(",")]
    names, det, lab = _load(organism)
    idx = {g: i for i, g in enumerate(names)}
    missing = [g for g in genes if g not in idx]
    if missing:
        pytest.skip(f"marker genes not in the reference: {missing}")
    is_type = (lab[level] == cell_type).values
    if is_type.sum() < MIN_CELLS:
        pytest.skip(f"{cell_type} has {is_type.sum()} cells in the {organism} reference")
    cols = np.asarray(det[:, [idx[g] for g in genes]].todense()).astype(bool)
    sens = cols[is_type].any(axis=1).mean()
    spec = float(np.mean(1 - cols[~is_type].mean(axis=0)))
    return sens, spec


@pytest.mark.parametrize("organism,level,cell_type,markers", _rows())
def test_marker_row(organism, level, cell_type, markers):
    sens, spec = measure(organism, level, cell_type, markers)
    print(f"\n{organism} {level} {cell_type} [{markers}] sensitivity={sens:.2f} specificity={spec:.2f}")
    assert sens >= MIN_SENSITIVITY, f"sensitivity {sens:.2f} < {MIN_SENSITIVITY}"
    assert spec >= MIN_SPECIFICITY, f"specificity {spec:.2f} < {MIN_SPECIFICITY}"
