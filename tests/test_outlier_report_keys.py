"""Outlier tables and marker heatmaps use subclassmerged instead of subclass on human; mouse keeps every level.

Run: /home/rschwartz/anaconda3/envs/scanpyenv/bin/python -m pytest -s tests/test_outlier_report_keys.py
"""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "bin"))
from qc_utils import outlier_report_keys  # noqa: E402

REF_KEYS = ["subclass_cell_type", "class_cell_type", "family_cell_type"]


def test_human_drops_subclass():
    keys = REF_KEYS + ["subclassmerged_cell_type"]
    assert outlier_report_keys(keys) == ["class_cell_type", "family_cell_type", "subclassmerged_cell_type"]


def test_mouse_unchanged():
    assert outlier_report_keys(REF_KEYS) == REF_KEYS
