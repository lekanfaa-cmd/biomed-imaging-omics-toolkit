"""Object-level segmentation validation (the metric set used by the Cell Tracking /
Data Science Bowl challenges and the StarDist paper).

Predicted and ground-truth label images are matched one-to-one by IoU using the
Hungarian algorithm; a match counts as a true positive when IoU >= threshold.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment


def iou_matrix(gt: np.ndarray, pred: np.ndarray) -> np.ndarray:
    gt_ids = np.unique(gt)[1:]
    pr_ids = np.unique(pred)[1:]
    g_index = {g: i for i, g in enumerate(gt_ids)}
    p_index = {p: j for j, p in enumerate(pr_ids)}
    inter = np.zeros((len(gt_ids), len(pr_ids)))
    m = (gt > 0) & (pred > 0)
    pairs, counts = np.unique(np.stack([gt[m], pred[m]]), axis=1, return_counts=True)
    for (g, p), c in zip(pairs.T, counts):
        inter[g_index[g], p_index[p]] = c
    a_g = np.array([(gt == g).sum() for g in gt_ids])[:, None]
    a_p = np.array([(pred == p).sum() for p in pr_ids])[None, :]
    return inter / (a_g + a_p - inter)


def match(gt, pred, thresh=0.5) -> dict:
    iou = iou_matrix(gt, pred)
    n_gt, n_pred = iou.shape
    if n_gt == 0 or n_pred == 0:
        return {"thresh": thresh, "tp": 0, "fp": n_pred, "fn": n_gt}
    r, c = linear_sum_assignment(-iou)
    ok = iou[r, c] >= thresh
    tp = int(ok.sum())
    fp, fn = n_pred - tp, n_gt - tp
    return {
        "thresh": thresh, "n_gt": n_gt, "n_pred": n_pred, "tp": tp, "fp": fp, "fn": fn,
        "precision": tp / n_pred, "recall": tp / n_gt,
        "f1": 2 * tp / (2 * tp + fp + fn),
        "accuracy_AP": tp / (tp + fp + fn),  # 'average precision' as defined in DSB2018/StarDist
        "mean_matched_iou": float(iou[r, c][ok].mean()) if tp else 0.0,
        "panoptic_quality": float(iou[r, c][ok].sum() / (tp + fp / 2 + fn / 2)) if tp else 0.0,
    }


def pixel_dice(gt, pred) -> float:
    a, b = gt > 0, pred > 0
    return float(2 * (a & b).sum() / (a.sum() + b.sum()))


def sweep(gt, pred, thresholds=(0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9)) -> pd.DataFrame:
    return pd.DataFrame([match(gt, pred, t) for t in thresholds])
