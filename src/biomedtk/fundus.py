"""Retinal fundus photograph analysis: vessel segmentation, skeleton morphometry,
optic-disc localisation and microaneurysm candidate detection.

Python mirror of ``fiji/macros/03_retinal_vessel_analysis.ijm`` and
``fiji/macros/04_microaneurysm_detection.ijm``.

  Fiji command                                          Python
  ----------------------------------------------------  -------------------------------------
  Split Channels -> green                               rgb[..., 1]
  Enhance Local Contrast (CLAHE) blocksize=127 max=3    exposure.equalize_adapthist
  Invert; Subtract Background rolling=15                white top-hat (vessels become bright)
  Tubeness sigma=2 (Hessian, Sato et al. 1998)          filters.sato(sigmas=[1,2,3])
  setAutoThreshold("Otsu dark") inside FOV mask         filters.threshold_otsu on FOV pixels
  Skeletonize; Analyze Skeleton (2D/3D)                 morphology.skeletonize + neighbour count
  Top Hat (black) + Find Maxima prominence              morphology.black_tophat + peak_local_max
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import exposure, feature, filters, measure, morphology, transform


def fov_mask(rgb, frac=0.08):
    red = rgb[..., 0].astype(float)
    m = red > frac * red.max()
    m = morphology.binary_erosion(ndi.binary_fill_holes(m), morphology.disk(8))
    return m


def enhance(rgb):
    g = rgb[..., 1]
    return exposure.equalize_adapthist(g, kernel_size=127, clip_limit=0.01)


def vessel_map(rgb, sigmas=(1, 2, 3)):
    g = enhance(rgb)
    inv = 1 - g
    tophat = morphology.white_tophat(inv, morphology.disk(15))
    return filters.sato(tophat, sigmas=sigmas, black_ridges=False), g


def segment_vessels(rgb, min_size=100):
    fov = fov_mask(rgb)
    v, g = vessel_map(rgb)
    v = v * fov
    thr = filters.threshold_otsu(v[fov])
    ves = morphology.remove_small_objects(v > thr, max_size=min_size - 1)
    return ves, v, fov, g


def skeleton_stats(ves):
    sk = morphology.skeletonize(ves)
    k = np.ones((3, 3), int)
    nb = ndi.convolve(sk.astype(int), k, mode="constant") - 1
    nb = nb * sk
    endpoints = (nb == 1).sum()
    junction_px = sk & (nb >= 3)
    junctions = measure.label(junction_px).max()  # cluster adjacent junction voxels like AnalyzeSkeleton
    # length: orthogonal steps = 1, diagonal = sqrt(2)
    hv = (sk[:, 1:] & sk[:, :-1]).sum() + (sk[1:, :] & sk[:-1, :]).sum()
    dg = (sk[1:, 1:] & sk[:-1, :-1]).sum() + (sk[1:, :-1] & sk[:-1, 1:]).sum()
    length = hv + np.sqrt(2) * dg
    dist = ndi.distance_transform_edt(ves)
    return sk, {"skeleton_length_px": float(length), "endpoints": int(endpoints),
                "junctions": int(junctions),
                "mean_vessel_width_px": float(2 * dist[sk].mean()) if sk.any() else np.nan,
                "branches_est": int((endpoints + 3 * junctions) / 2)}  # 2B = E + sum(junction degree)


def optic_disc(g, fov):
    sm = filters.gaussian(g, 25) * fov
    y, x = np.unravel_index(np.argmax(sm), sm.shape)
    return int(y), int(x)


def analyse(rgb, scale=0.5):
    """Run on a down-scaled copy (scale=0.5 -> ~705 px), like Fiji's Image > Scale."""
    small = (transform.rescale(rgb, scale, channel_axis=-1, anti_aliasing=True) * 255).astype(np.uint8)
    ves, v, fov, g = segment_vessels(small)
    sk, st = skeleton_stats(ves)
    od = optic_disc(g, fov)
    st.update({"fov_area_px": int(fov.sum()), "vessel_area_px": int(ves.sum()),
               "vessel_density_pct": 100 * ves.sum() / fov.sum(),
               "skeleton_length_density_px_per_kpx2": 1000 * st["skeleton_length_px"] / fov.sum(),
               "optic_disc_y": od[0], "optic_disc_x": od[1], "scale": scale})
    # quadrant analysis around the FOV centre (superior/inferior x temporal/nasal)
    cy, cx = [int(c) for c in ndi.center_of_mass(fov)]
    quads = {"superior-nasal": (slice(0, cy), slice(0, cx)), "superior-temporal": (slice(0, cy), slice(cx, None)),
             "inferior-nasal": (slice(cy, None), slice(0, cx)), "inferior-temporal": (slice(cy, None), slice(cx, None))}
    # The image is a LEFT eye (optic disc on the viewer's left = nasal side).
    rows = []
    for q, sl in quads.items():
        f = fov[sl]
        sk_q = sk[sl]
        rows.append({"quadrant": q, "fov_px": int(f.sum()),
                     "vessel_density_pct": 100 * ves[sl].sum() / f.sum(),
                     "skeleton_length_px": float(sk_q.sum()),
                     "length_density_px_per_kpx2": 1000 * sk_q.sum() / f.sum()})
    return st, pd.DataFrame(rows), dict(small=small, ves=ves, v=v, fov=fov, sk=sk, g=g, od=od)


def microaneurysms(grey, radius=5, min_sigma=1.5, max_sigma=4, threshold=0.04, z_min=3.5):
    """MA candidates: small, round, dark, isolated -> black top-hat removes background and
    vessels wider than the SE, LoG blob detection keeps round spots, and candidates
    sitting on long vessel segments are rejected by an elongation test, and finally
    a candidate must be a contrast outlier (robust z >= z_min) relative to the other round blobs (background texture)."""
    img = exposure.rescale_intensity(grey.astype(float), out_range=(0, 1))
    bth = morphology.black_tophat(img, morphology.disk(radius))
    blobs = feature.blob_log(bth, min_sigma=min_sigma, max_sigma=max_sigma, num_sigma=10, threshold=threshold)
    ridge = filters.sato(img, sigmas=[1, 2], black_ridges=True)
    rows = []
    for y, x, s in blobs:
        y, x = int(y), int(x)
        r = int(np.ceil(s * np.sqrt(2)))
        patch = bth[max(0, y - 2 * r):y + 2 * r + 1, max(0, x - 2 * r):x + 2 * r + 1]
        pm = patch > 0.5 * bth[y, x]
        lab = measure.label(pm)
        c = lab[min(y, 2 * r), min(x, 2 * r)] if lab.size else 0
        ecc = measure.regionprops((lab == c).astype(int))[0].eccentricity if c else 1.0
        rows.append({"y": y, "x": x, "radius_px": s * np.sqrt(2), "tophat_contrast": float(bth[y, x]),
                     "ridge": float(ridge[y, x]), "eccentricity": float(ecc),
                     "round": bool(ecc < 0.85)})
    df = pd.DataFrame(rows)
    if df.empty:
        return df, bth
    # contrast outlier test: robust z-score (median/MAD) of top-hat contrast among round blobs
    ref = df.loc[df["round"], "tophat_contrast"]
    med = ref.median()
    mad = 1.4826 * np.median(np.abs(ref - med))
    df["contrast_robust_z"] = (df.tophat_contrast - med) / mad
    edge = 4  # px; blobs clipped by the image border cannot be shape-tested (ImageJ: 'exclude edge maxima')
    df["at_border"] = (df.y < edge) | (df.x < edge) | (df.y >= grey.shape[0] - edge) | (df.x >= grey.shape[1] - edge)
    df["accepted"] = df["round"] & (df.contrast_robust_z >= z_min) & ~df.at_border
    return df, bth
