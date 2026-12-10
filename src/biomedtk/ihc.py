"""IHC (DAB + hematoxylin) quantification by colour deconvolution.

Python mirror of ``fiji/macros/02_ihc_colour_deconvolution.ijm``.

``fiji_colour_deconvolution`` is a line-by-line port of Fiji's *Colour Deconvolution*
plugin (G. Landini, v3, StainMatrix.java; Ruifrok & Johnston 2001 "H DAB" vectors),
including its 8-bit transmittance output. Running the macro in Fiji and this module in
Python therefore produces the same Colour_1/Colour_2 images, which
``scripts/compare_fiji_python.py`` verifies pixel by pixel.

Scoring uses the published IHC Profiler intensity zones on the 8-bit DAB image
(Varghese et al. 2014, PLoS ONE 9:e96801):
    high positive 0-60 | positive 61-120 | low positive 121-180 | negative 181-255
Pixel H-score = 1 x %low + 2 x %positive + 3 x %high (0-300) over tissue pixels.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, segmentation

H_DAB = np.array([[0.650, 0.704, 0.286], [0.268, 0.570, 0.776], [0.0, 0.0, 0.0]])
ZONES = {"high_positive": (0, 60), "positive": (61, 120), "low_positive": (121, 180), "negative": (181, 255)}
TISSUE_MAX_GREY = 220  # ImageJ 8-bit (unweighted RGB mean); glass/lumen is brighter
DAB_POSITIVE_MAX = 180  # IHC Profiler: <=180 is at least 'low positive'


def _q_matrix(mod):
    mod = np.asarray(mod, float)
    cosx, cosy, cosz = np.zeros(3), np.zeros(3), np.zeros(3)
    for i in range(3):
        ln = np.sqrt((mod[i] ** 2).sum())
        if ln != 0:
            cosx[i], cosy[i], cosz[i] = mod[i] / ln
    if cosx[1] == 0 and cosy[1] == 0 and cosz[1] == 0:
        cosx[1], cosy[1], cosz[1] = cosz[0], cosx[0], cosy[0]
    if cosx[2] == 0 and cosy[2] == 0 and cosz[2] == 0:
        cosx[2] = 0.0 if cosx[0] ** 2 + cosx[1] ** 2 > 1 else np.sqrt(1 - cosx[0] ** 2 - cosx[1] ** 2)
        cosy[2] = 0.0 if cosy[0] ** 2 + cosy[1] ** 2 > 1 else np.sqrt(1 - cosy[0] ** 2 - cosy[1] ** 2)
        cosz[2] = 0.0 if cosz[0] ** 2 + cosz[1] ** 2 > 1 else np.sqrt(1 - cosz[0] ** 2 - cosz[1] ** 2)
    leng = np.sqrt(cosx[2] ** 2 + cosy[2] ** 2 + cosz[2] ** 2)
    cosx[2], cosy[2], cosz[2] = cosx[2] / leng, cosy[2] / leng, cosz[2] / leng
    for a in (cosx, cosy, cosz):
        a[a == 0] = 0.001
    q = np.zeros(9)
    A = cosy[1] - cosx[1] * cosy[0] / cosx[0]
    V = cosz[1] - cosx[1] * cosz[0] / cosx[0]
    C = cosz[2] - cosy[2] * V / A + cosx[2] * (V / A * cosy[0] / cosx[0] - cosz[0] / cosx[0])
    q[2] = (-cosx[2] / cosx[0] - cosx[2] / A * cosx[1] / cosx[0] * cosy[0] / cosx[0] + cosy[2] / A * cosx[1] / cosx[0]) / C
    q[1] = -q[2] * V / A - cosx[1] / (cosx[0] * A)
    q[0] = 1.0 / cosx[0] - q[1] * cosy[0] / cosx[0] - q[2] * cosz[0] / cosx[0]
    q[5] = (-cosy[2] / A + cosx[2] / A * cosy[0] / cosx[0]) / C
    q[4] = -q[5] * V / A + 1.0 / A
    q[3] = -q[4] * cosy[0] / cosx[0] - q[5] * cosz[0] / cosx[0]
    q[8] = 1.0 / C
    q[7] = -q[8] * V / A
    q[6] = -q[7] * cosy[0] / cosx[0] - q[8] * cosz[0] / cosx[0]
    return q.reshape(3, 3)


def fiji_colour_deconvolution(rgb: np.ndarray, vectors=H_DAB):
    """Return Colour_1, Colour_2, Colour_3 as uint8 images, matching Fiji's output."""
    q = _q_matrix(vectors)
    log255 = np.log(255.0)
    od = -(255.0 * np.log((rgb[..., :3].astype(float) + 1) / 255.0)) / log255  # Rlog, Glog, Blog
    out = []
    for i in range(3):
        s = od @ q[i]
        o = np.minimum(np.exp(-(s - 255.0) * log255 / 255.0), 255)
        out.append((np.floor(o + 0.5).astype(np.int64) & 0xFF).astype(np.uint8))
    return out


def imagej_8bit(rgb):
    """ImageJ RGB -> 8-bit with 'Weighted RGB conversions' off: (int)((R+G+B)/3 + 0.5)."""
    return np.floor(rgb[..., :3].astype(np.int32).sum(-1) / 3 + 0.5).astype(np.uint8)


def nuclei_from_hematoxylin(h8: np.ndarray, sigma=1.5, min_area=30) -> np.ndarray:
    """Fiji: Invert -> Gaussian 1.5 -> Otsu dark -> Fill Holes -> Open -> Watershed -> particles >= 30 px."""
    inv = 255 - h8.astype(float)
    sm = filters.gaussian(inv, sigma, preserve_range=True)
    mask = ndi.binary_fill_holes(sm > filters.threshold_otsu(sm))
    mask = morphology.binary_opening(mask, morphology.disk(1))
    dist = ndi.distance_transform_edt(mask)
    seeds = measure.label(morphology.h_maxima(ndi.gaussian_filter(dist, 1), 0.5))
    lab = segmentation.watershed(-dist, seeds, mask=mask)
    return morphology.remove_small_objects(lab, max_size=min_area - 1)


def zone_fractions(dab8, sel):
    v = dab8[sel]
    if v.size == 0:
        return {k: np.nan for k in ZONES} | {"h_score": np.nan}
    fr = {k: 100 * np.mean((v >= lo) & (v <= hi)) for k, (lo, hi) in ZONES.items()}
    fr["h_score"] = fr["low_positive"] + 2 * fr["positive"] + 3 * fr["high_positive"]
    return fr


def quantify(rgb, tiles=4):
    h8, dab8, _res8 = fiji_colour_deconvolution(rgb)
    grey = imagej_8bit(rgb)
    tissue = grey <= TISSUE_MAX_GREY
    dab_pos = tissue & (dab8 <= DAB_POSITIVE_MAX)
    nuc = nuclei_from_hematoxylin(h8)
    props = measure.regionprops_table(nuc, intensity_image=dab8,
                                      properties=("label", "area", "mean_intensity", "centroid"))
    nd = pd.DataFrame(props).rename(columns={"mean_intensity": "mean_dab_8bit"})
    nd["in_dab_positive_compartment"] = nd.mean_dab_8bit <= DAB_POSITIVE_MAX

    z = zone_fractions(dab8, tissue)
    whole = {"tissue_area_px": int(tissue.sum()),
             "dab_positive_area_pct": 100 * dab_pos.sum() / tissue.sum(),
             **{f"pct_{k}": v for k, v in z.items() if k != "h_score"}, "h_score": z["h_score"],
             "n_nuclei": len(nd), "n_nuclei_in_dab_pos": int(nd.in_dab_positive_compartment.sum()),
             "dab_positive_cell_index_pct": 100 * nd.in_dab_positive_compartment.mean() if len(nd) else np.nan,
             "mean_dab_8bit_in_tissue": float(dab8[tissue].mean())}

    rows = []
    ty, tx = rgb.shape[0] // tiles, rgb.shape[1] // tiles
    for i in range(tiles):
        for j in range(tiles):
            sl = (slice(i * ty, (i + 1) * ty), slice(j * tx, (j + 1) * tx))
            tm = tissue[sl]
            sel = np.zeros_like(tissue)
            sel[sl] = tm
            in_tile = nd[(nd["centroid-0"] // ty == i) & (nd["centroid-1"] // tx == j)]
            zt = zone_fractions(dab8, sel)
            rows.append({"tile": f"r{i + 1}c{j + 1}", "row": i + 1, "col": j + 1,
                         "tissue_pct": 100 * tm.mean(),
                         "dab_positive_area_pct": 100 * dab_pos[sl].sum() / max(tm.sum(), 1),
                         "h_score": zt["h_score"], "n_nuclei": len(in_tile),
                         "nuclei_per_10k_px_tissue": 1e4 * len(in_tile) / max(tm.sum(), 1),
                         "dab_positive_cell_index_pct":
                             100 * in_tile.in_dab_positive_compartment.mean() if len(in_tile) else np.nan})
    return whole, pd.DataFrame(rows), nd, (h8, dab8, tissue, dab_pos, nuc)
