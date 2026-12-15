"""The subclassmerged level: vascular subclasses take brain vascular cell (CL:4023072), B cell, T cell,
macrophage and myeloid cell take leukocyte (CL:0000738), all others keep their subclass.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -m pytest -s tests/test_subclassmerged.py
"""
import os
import sys

import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "bin"))
from classify_utils import SUBCLASSMERGED_KEY, add_subclassmerged, subclassmerged_map  # noqa: E402

HS = pd.read_csv(os.path.join(ROOT, "assets", "rename_cells_homo_sapiens.tsv"), sep="\t")
VASC = {"vascular leptomeningeal cell", "endothelial cell", "pericyte", "smooth muscle cell", "erythroid lineage cell"}
IMMUNE = {"B cell", "T cell", "macrophage", "myeloid cell"}
DEEP = {"L6 corticothalamic-projecting glutamatergic cortical neuron", "L5 extratelencephalic projecting glutamatergic cortical neuron",
        "L6b glutamatergic cortical neuron", "L5/6 near-projecting glutamatergic neuron"}


def test_map_human():
    m = subclassmerged_map(HS)
    assert set(m) == set(HS["subclass_cell_type"])
    assert VASC | IMMUNE <= set(m)
    for sub, (label, term) in m.items():
        if sub in VASC:
            assert (label, term) == ("brain vascular cell", "CL:4023072")
        elif sub in IMMUNE:
            assert (label, term) == ("leukocyte", "CL:0000738")
        else:
            row = HS[HS["subclass_cell_type"] == sub].iloc[0]
            assert label == sub
            assert term == row["subclass_cell_type_uri"] or (pd.isna(term) and pd.isna(row["subclass_cell_type_uri"]))


def test_microglia_and_deep_layer_separate():
    m = subclassmerged_map(HS)
    assert m["microglial cell"] == ("microglial cell", "CL:0000129")
    assert len({m[s] for s in DEEP}) == len(DEEP)
    labels = {v[0] for v in m.values()}
    assert not (labels & (VASC | IMMUNE))
    assert {"leukocyte", "brain vascular cell"} <= labels


def test_add_column():
    q = pd.DataFrame({"subclass_cell_type": ["pericyte", "microglial cell", "unknown", "L6b glutamatergic cortical neuron", "T cell"]})
    q = add_subclassmerged(q, HS)
    assert q[SUBCLASSMERGED_KEY].tolist() == ["brain vascular cell", "microglial cell", "unknown", "L6b glutamatergic cortical neuron", "leukocyte"]
    uri = q[f"{SUBCLASSMERGED_KEY}_uri"].tolist()
    assert uri[0] == "http://purl.obolibrary.org/obo/CL_4023072"
    assert uri[1] == "http://purl.obolibrary.org/obo/CL_0000129"
    assert pd.isna(uri[2])
    assert uri[3] == "http://purl.obolibrary.org/obo/CL_4023038"
    assert uri[4] == "http://purl.obolibrary.org/obo/CL_0000738"


def test_level_name_has_no_underscore():
    # load_cta, the classify subworkflow and process_QC read the level as name.split("_")[-3]
    assert f"GSE1_{SUBCLASSMERGED_KEY}.tsv".split("_")[-3] == "subclassmerged"


def test_conflict_raises():
    bad = HS.copy()
    extra = bad[bad["subclass_cell_type"] == "pericyte"].iloc[[0]].copy()
    extra["class_cell_type"], extra["class_cell_type_uri"] = "astrocyte", "CL:0000127"
    with pytest.raises(ValueError):
        subclassmerged_map(pd.concat([bad, extra]))


def test_immune_class_and_family_are_leukocyte():
    imm = HS[HS["subclass_cell_type"].isin(IMMUNE)]
    for col in ("class_cell_type", "family_cell_type"):
        assert set(imm[col]) == {"leukocyte"}
        assert set(imm[col + "_uri"]) == {"CL:0000738"}
    assert "immune" not in set(HS["class_cell_type"]) | set(HS["family_cell_type"])
