"""Unit tests: run with `pytest -q`."""
import os
import sys

import numpy as np
import pandas as pd
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))

from biomedtk import ihc, nuclei, pzfx, segmentation_qc, stats  # noqa: E402


def test_pzfx_roundtrip(tmp_path):
    p = pzfx.Project("t", notes="a & b\nline 2")
    p.add(pzfx.Table("col", "column", {"A": [1, 2, 3], "B": [4.5, 5.5]}))
    p.add(pzfx.Table("grp", "grouped", {"G1": [[1, 2], [3, 4]], "G2": [[5, 6], [7, None]]},
                     row_titles=["r1", "r2"], replicates=2))
    p.add(pzfx.Table("xy", "xy", {"Y": [2, 4, 6]}, x=[1, 2, 3]))
    path = pzfx.write(p, str(tmp_path / "t.pzfx"))
    back = pzfx.read(path)
    assert back["col"]["type"] == "OneWay"
    assert back["col"]["columns"]["B"] == [4.5, 5.5, None]  # unequal n padded with blanks
    assert back["grp"]["type"] == "TwoWay"
    assert back["grp"]["columns"]["G2"][1] == [7.0, None]
    assert back["xy"]["columns"]["X"] == [1, 2, 3]


def test_repo_pzfx_files_parse():
    d = os.path.join(ROOT, "prism")
    files = [f for f in os.listdir(d) if f.endswith(".pzfx")]
    assert len(files) == 4
    for f in files:
        assert len(pzfx.read(os.path.join(d, f))) >= 3


def test_matching_perfect_and_shifted():
    gt = np.zeros((50, 50), int)
    gt[5:15, 5:15] = 1
    gt[30:40, 30:40] = 2
    m = segmentation_qc.match(gt, gt.copy())
    assert m["f1"] == 1 and m["mean_matched_iou"] == 1
    pred = np.zeros_like(gt)
    pred[5:15, 9:19] = 7  # IoU = 60/140 = 0.43 -> not matched at 0.5
    m = segmentation_qc.match(gt, pred, 0.5)
    assert m["tp"] == 0 and m["fn"] == 2 and m["fp"] == 1
    assert segmentation_qc.match(gt, pred, 0.4)["tp"] == 1


def test_colour_deconvolution_properties():
    white = np.full((2, 2, 3), 255, np.uint8)
    c1, c2, c3 = ihc.fiji_colour_deconvolution(white)
    assert c1.max() == 255 and c2.max() == 255  # no stain -> full transmittance
    # a pure DAB-coloured pixel must be dark in Colour_2 and light in Colour_1
    od = np.array([0.268, 0.570, 0.776]) / np.linalg.norm([0.268, 0.570, 0.776]) * 0.8
    rgb = np.clip(255 * 10 ** (-od), 0, 255).astype(np.uint8).reshape(1, 1, 3)
    c1, c2, _ = ihc.fiji_colour_deconvolution(rgb)
    assert c2[0, 0] < 120 and c1[0, 0] > 200


def test_nuclei_segmentation_on_synthetic_disks():
    from skimage.draw import disk
    img = np.full((128, 128), 10.0)
    for c in [(30, 30), (30, 90), (90, 60)]:
        rr, cc = disk(c, 12)
        img[rr, cc] = 200
    img += np.random.default_rng(0).normal(0, 3, img.shape)
    lab = nuclei.segment(img, method="otsu", rolling=60, exclude_edges=True)
    assert lab.max() == 3
    df = nuclei.morphometry(lab, img)
    assert (df.circularity > 0.8).all()


def test_dunn_matches_symmetry_and_kw():
    rng = np.random.default_rng(1)
    g = {"a": rng.normal(0, 1, 30), "b": rng.normal(0.2, 1, 30), "c": rng.normal(2, 1, 30)}
    kw, dunn = stats.kruskal_dunn(g)
    assert kw["p"] < 1e-6
    ac = dunn[(dunn.group1 == "a") & (dunn.group2 == "c")].iloc[0]
    ab = dunn[(dunn.group1 == "a") & (dunn.group2 == "b")].iloc[0]
    assert ac.p_adj_dunn < ab.p_adj_dunn


def test_results_exist_and_positive_control():
    res = pd.read_csv(os.path.join(ROOT, "results/tables/deseq2_results_treated_vs_untreated.csv"), index_col=0)
    ps = res.loc["FBgn0261552"]  # pasilla - the knocked-down gene must be strongly down
    assert ps.log2FoldChange < -1 and ps.padj < 1e-10
