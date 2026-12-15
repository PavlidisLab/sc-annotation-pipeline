"""Sensitivity and specificity of the QC heatmap markers in assets/cell_type_markers.tsv, measured on the
pipeline reference (raw counts, up to 500 cells per subclass).

For each marker row (organism, level, cell type):
  sensitivity = fraction of cells of that type with at least one marker gene detected (counts > 0)
  specificity = mean over the row's genes of the fraction of all other cells at that level not detecting the gene

References live in MARKER_REF_DIR (default /space/grp/rschwartz/rschwartz/marker-test-refs/<organism>.h5ad).
Each is a copy of the AGGREGATED reference (reference/refs/AGGREGATED.h5ad in the run's outdir) that a full
run writes with params.hs.json or params.mm.json, so it holds every collection in that file's ref_collections
(three human, two mouse). Do not use a reference from a test profile. To refresh them:
  nextflow run main.nf -profile singularity -params-file params.hs.json --study_paths <any study> \
      --use_gemma false --upload_gemma false
  cp results/homo_sapiens_*/reference/refs/AGGREGATED.h5ad $MARKER_REF_DIR/homo_sapiens.h5ad
and the same with params.mm.json for mus_musculus.h5ad, then rerun this file and update KNOWN_WEAK.
Types with fewer than MIN_CELLS cells in the reference are skipped, as are rows with a gene missing from the
reference. Rows listed in KNOWN_WEAK are expected to fail and are marked strict xfail, so fixing a row (or
breaking a good one) shows up.

This is an audit to rerun when assets/cell_type_markers.tsv or the references change. It is not a release check.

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
# (organism, level, cell_type): measured on the 2024-07-01 AGGREGATED references built with params.hs.json
# (three collections) and params.mm.json (two collections). Low detection of single genes (SNCG, PVALB, Prox1,
# LSP1/LYZ, Mrc1/Pf4) and shared deep layer genes (Foxp2, Tle4) are the causes.
KNOWN_WEAK = {
    ("homo_sapiens", "class", "pvalb GABAergic cortical interneuron"): "sensitivity 0.49",
    ("homo_sapiens", "class", "sncg GABAergic cortical interneuron"): "sensitivity 0.05",
    ("homo_sapiens", "subclass", "myeloid cell"): "sensitivity 0.42",
    ("homo_sapiens", "subclass", "pvalb GABAergic cortical interneuron"): "sensitivity 0.49",
    ("homo_sapiens", "subclass", "sncg GABAergic cortical interneuron"): "sensitivity 0.05",
    ("homo_sapiens", "subclassmerged", "pvalb GABAergic cortical interneuron"): "sensitivity 0.49",
    ("homo_sapiens", "subclassmerged", "sncg GABAergic cortical interneuron"): "sensitivity 0.05",
    ("mus_musculus", "class", "central nervous system macrophage"): "sensitivity 0.07",
    ("mus_musculus", "class", "hippocampal neuron"): "sensitivity 0.27",
    ("mus_musculus", "subclass", "central nervous system macrophage"): "sensitivity 0.07",
    ("mus_musculus", "subclass", "corticothalamic-projecting glutamatergic cortical neuron"): "specificity 0.69",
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
