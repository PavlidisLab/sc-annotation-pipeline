"""The subclassvasc level: vascular subclasses take brain vascular cell (CL:4023072), all others keep their subclass.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -m pytest -s tests/test_subclassvasc.py
"""
import os
import sys

import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "bin"))
from classify_utils import SUBCLASSVASC_KEY, add_subclassvasc, subclassvasc_map  # noqa: E402

HS = pd.read_csv(os.path.join(ROOT, "assets", "rename_cells_homo_sapiens.tsv"), sep="\t")
VASC = {"vascular leptomeningeal cell", "endothelial cell", "pericyte", "smooth muscle cell", "erythroid lineage cell"}


def test_map_human():
    m = subclassvasc_map(HS)
    assert set(m) == set(HS["subclass_cell_type"])
    for sub, (label, term) in m.items():
        if sub in VASC:
            assert (label, term) == ("brain vascular cell", "CL:4023072")
        else:
            row = HS[HS["subclass_cell_type"] == sub].iloc[0]
            assert label == sub
            assert term == row["subclass_cell_type_uri"] or (pd.isna(term) and pd.isna(row["subclass_cell_type_uri"]))


def test_add_column():
    q = pd.DataFrame({"subclass_cell_type": ["pericyte", "microglial cell", "unknown", "L6b glutamatergic cortical neuron"]})
    q = add_subclassvasc(q, HS)
    assert q[SUBCLASSVASC_KEY].tolist() == ["brain vascular cell", "microglial cell", "unknown", "L6b glutamatergic cortical neuron"]
    uri = q[f"{SUBCLASSVASC_KEY}_uri"].tolist()
    assert uri[0] == "http://purl.obolibrary.org/obo/CL_4023072"
    assert uri[1] == "http://purl.obolibrary.org/obo/CL_0000129"
    assert pd.isna(uri[2])
    assert uri[3] == "http://purl.obolibrary.org/obo/CL_4023038"


def test_level_name_has_no_underscore():
    # load_cta, the classify subworkflow and process_QC read the level as name.split("_")[-3]
    assert f"GSE1_{SUBCLASSVASC_KEY}.tsv".split("_")[-3] == "subclassvasc"


def test_conflict_raises():
    bad = HS.copy()
    extra = bad[bad["subclass_cell_type"] == "pericyte"].iloc[[0]].copy()
    extra["class_cell_type"], extra["class_cell_type_uri"] = "astrocyte", "CL:0000127"
    with pytest.raises(ValueError):
        subclassvasc_map(pd.concat([bad, extra]))
