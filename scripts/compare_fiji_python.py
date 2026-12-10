#!/usr/bin/env python3
"""Cross-validate the Fiji macro outputs (fiji/results/) against the Python pipeline
(results/) and against ground truth.

Run after:  1) python scripts/run_pipeline.py   2) the four Fiji macros
    python scripts/compare_fiji_python.py

Writes results/tables/fiji_vs_python_agreement.csv and prints a PASS / CHECK report.
Each comparison is skipped (not failed) if the Fiji output has not been produced yet.
"""
from __future__ import annotations

import os
import sys

import numpy as np
import pandas as pd
import tifffile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "src"))
from biomedtk import segmentation_qc  # noqa: E402

FJ = os.path.join(ROOT, "fiji", "results")
PY = os.path.join(ROOT, "results")
rows = []


def add(section, metric, fiji, python, tol_rel=None, tol_abs=None, note=""):
    ok = None
    if fiji is not None and python is not None:
        d = abs(float(fiji) - float(python))
        ok = (tol_abs is not None and d <= tol_abs) or (
            tol_rel is not None and d <= tol_rel * max(abs(float(python)), 1e-9))
    rows.append({"section": section, "metric": metric, "fiji": fiji, "python": python,
                 "tolerance": f"rel {tol_rel}" if tol_rel is not None else f"abs {tol_abs}",
                 "status": "SKIPPED (run Fiji macro)" if fiji is None else ("PASS" if ok else "CHECK"),
                 "note": note})


def f(name):
    p = os.path.join(FJ, name)
    return p if os.path.exists(p) else None


def kv(path):
    d = pd.read_csv(path)
    if "metric" in d.columns:
        return dict(zip(d.metric, d.value))
    d = pd.read_csv(path, index_col=0)
    return d.iloc[:, 0].to_dict()


# ---- 1. nuclei benchmark ------------------------------------------------------------------
gt = tifffile.imread(os.path.join(ROOT, "data/raw/microscopy/stardist_nuclei_mask2d_groundtruth.tif"))
py_mask = tifffile.imread(os.path.join(PY, "python_stardist_countmask.tif"))
py_m = segmentation_qc.match(gt, py_mask)
if f("stardist_countmask.tif"):
    fj_mask = tifffile.imread(f("stardist_countmask.tif")).astype(np.int32)
    fj_m = segmentation_qc.match(gt, fj_mask)
    agree = segmentation_qc.match(py_mask, fj_mask)
    add("nuclei", "objects detected", fj_m["n_pred"], py_m["n_pred"], tol_rel=0.10)
    add("nuclei", "F1 vs ground truth @IoU0.5", round(fj_m["f1"], 3), round(py_m["f1"], 3), tol_abs=0.08)
    add("nuclei", "mean matched IoU vs GT", round(fj_m["mean_matched_iou"], 3), round(py_m["mean_matched_iou"], 3), tol_abs=0.05)
    add("nuclei", "Fiji-vs-Python object F1", round(agree["f1"], 3), 1.0, tol_abs=0.20,
        note="object-level agreement between implementations")
    pd.DataFrame([fj_m | {"implementation": "Fiji"}, py_m | {"implementation": "Python"}]).to_csv(
        os.path.join(PY, "tables", "nuclei_benchmark_fiji_vs_python.csv"), index=False)
else:
    add("nuclei", "objects detected", None, py_m["n_pred"])

morph = pd.read_csv(os.path.join(PY, "tables", "hela_nuclear_morphometry.csv"))
for k in range(1, 5):
    py_f = morph[morph.field == f"Field {k}"]
    p = f(f"hela_field{k}_nuclei.csv")
    if p:
        fj = pd.read_csv(p)
        add("nuclei", f"HeLa field {k}: n nuclei", len(fj), len(py_f), tol_rel=0.15)
        add("nuclei", f"HeLa field {k}: median area", round(fj.Area.median(), 1), round(py_f.area.median(), 1), tol_rel=0.15)
        add("nuclei", f"HeLa field {k}: median circularity", round(fj["Circ."].median(), 3),
            round(py_f.circularity.median(), 3), tol_abs=0.08,
            note="ImageJ perimeter uses a different estimator than scikit-image")
    else:
        add("nuclei", f"HeLa field {k}: n nuclei", None, len(py_f))
nc = pd.read_csv(os.path.join(PY, "tables", "hela_nc_ratio_per_cell.csv"))
fjs = [pd.read_csv(f(f"hela_field{k}_cells_nc.csv")) for k in range(1, 5) if f(f"hela_field{k}_cells_nc.csv")]
if fjs:
    fjnc = pd.concat(fjs)
    add("nuclei", "median N:C ratio (all fields)", round(fjnc.NC_ratio.median(), 3), round(nc.nc_ratio.median(), 3), tol_rel=0.20)

# ---- 2. IHC: deconvolution must match pixel-for-pixel -------------------------------------
for ch, py_name in [("ihc_Colour_1.tif", "ihc_Colour_1_hematoxylin.tif"), ("ihc_Colour_2.tif", "ihc_Colour_2_DAB.tif")]:
    py_img = tifffile.imread(os.path.join(PY, "python_images", py_name)).astype(int)
    if f(ch):
        fj_img = tifffile.imread(f(ch)).astype(int)
        diff = np.abs(fj_img - py_img)
        add("ihc", f"{ch}: % pixels identical", round(100 * np.mean(diff == 0), 3), 100.0, tol_abs=0.5)
        add("ihc", f"{ch}: max abs difference (grey levels)", int(diff.max()), 0, tol_abs=1)
    else:
        add("ihc", f"{ch}: % pixels identical", None, 100.0)
py_ihc = kv(os.path.join(PY, "tables", "ihc_whole_image.csv"))
fj_ihc = kv(f("ihc_summary.csv")) if f("ihc_summary.csv") else {}
for k, tol in [("tissue_area_px", 0.001), ("dab_positive_area_pct", 0.01), ("h_score", 0.01), ("n_nuclei", 0.15)]:
    add("ihc", k, round(fj_ihc[k], 3) if k in fj_ihc else None, round(float(py_ihc[k]), 3), tol_rel=tol)

# ---- 3. fundus --------------------------------------------------------------------------
py_fd = kv(os.path.join(PY, "tables", "fundus_vessel_summary.csv"))
fj_fd = kv(f("fundus_summary.csv")) if f("fundus_summary.csv") else {}
for fk, pk, tol in [("fov_area_px", "fov_area_px", 0.03), ("vessel_density_pct", "vessel_density_pct", 0.25),
                    ("optic_disc_x", "optic_disc_x", None),
                    ("optic_disc_y", "optic_disc_y", None)]:
    add("fundus", fk, round(fj_fd[fk], 2) if fk in fj_fd else None, round(float(py_fd[pk]), 2),
        tol_rel=tol, tol_abs=15 if tol is None else None,
        note="Tubeness (Fiji) vs Sato multiscale (Python): moderate tolerance by design" if fk == "vessel_density_pct" else "")

# Same-mask test: run the Python skeleton counter on Fiji's own vessel mask. This separates
# the counting method (AnalyzeSkeleton vs biomedtk) from the segmentation method.
if f("fundus_vessels_mask.tif") and f("fundus_summary.csv"):
    from biomedtk import fundus as _fd
    _, same = _fd.skeleton_stats(tifffile.imread(f("fundus_vessels_mask.tif")) > 0)
    add("fundus", "junctions, same Fiji mask (counting method only)", fj_fd["junctions"], same["junctions"], tol_rel=0.10)
    add("fundus", "branches, same Fiji mask (counting method only)", fj_fd["branches"], same["branches_est"], tol_rel=0.10)

if fj_fd:
    rows.append({"section": "fundus", "metric": "junctions (different segmentations; informational)",
                 "fiji": fj_fd.get("junctions"), "python": py_fd["junctions"], "tolerance": "n/a", "status": "INFO",
                 "note": "Tubeness vs multiscale Sato masks differ in small vessels; see same-mask rows"})

# ---- 4. microaneurysms: same locations --------------------------------------------------
py_ma = pd.read_csv(os.path.join(PY, "tables", "microaneurysm_candidates.csv"))
py_acc = py_ma[py_ma.accepted]
if f("microaneurysm_candidates.csv"):
    fj_ma = pd.read_csv(f("microaneurysm_candidates.csv"))
    fj_acc = fj_ma[fj_ma.accepted.astype(bool)]
    hits = sum(any(np.hypot(r.x - q.x, r.y - q.y) <= 3 for _, q in fj_acc.iterrows()) for _, r in py_acc.iterrows())
    add("microaneurysm", "accepted detections", len(fj_acc), len(py_acc), tol_abs=0)
    add("microaneurysm", "Python detections matched by Fiji (<=3 px)", hits, len(py_acc), tol_abs=0)
else:
    add("microaneurysm", "accepted detections", None, len(py_acc))

out = pd.DataFrame(rows)
out.to_csv(os.path.join(PY, "tables", "fiji_vs_python_agreement.csv"), index=False)
pd.set_option("display.width", 200)
pd.set_option("display.max_colwidth", 48)
print(out[["section", "metric", "fiji", "python", "tolerance", "status"]].to_string(index=False))
print("\nSummary:", out.status.value_counts().to_dict())
