"""Fluorescence nuclear segmentation, morphometry and cell-territory analysis.

This is the Python mirror of ``fiji/macros/01_nuclei_segmentation_morphometry.ijm``.
Every step maps to one ImageJ command so the two implementations can be compared:

  ImageJ / Fiji command                          Python (scikit-image / SciPy)
  ---------------------------------------------  ----------------------------------------
  Subtract Background (rolling=50)               restoration.rolling_ball(radius=50)
  Gaussian Blur (sigma=1.5)                      filters.gaussian(sigma=1.5)
  setAutoThreshold("Li dark")                    filters.threshold_li (Otsu/Triangle/Mean benchmarked)
  Fill Holes                                     ndimage.binary_fill_holes
  Watershed (EDM, binary)                        distance transform + h-maxima seeds + watershed
  Analyze Particles size=40-Inf exclude          measure.regionprops, clear_border, size filter
  Voronoi (Process > Binary) within cell mask    seeded watershed on distance-to-nucleus (SKIZ)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import filters, measure, morphology, restoration, segmentation

MIN_AREA = 40  # px; ImageJ "size=40-Infinity"


def preprocess(img: np.ndarray, rolling=50, sigma=1.5) -> np.ndarray:
    img = img.astype(float)
    bg = restoration.rolling_ball(img, radius=rolling)
    return filters.gaussian(img - bg, sigma=sigma, preserve_range=True)


THRESHOLDS = {"otsu": filters.threshold_otsu, "li": filters.threshold_li,
              "triangle": filters.threshold_triangle, "mean": filters.threshold_mean}


def segment(img: np.ndarray, method="li", rolling=50, sigma=1.5, h=0.5, exclude_edges=True) -> np.ndarray:
    """ImageJ: setAutoThreshold("<Method> dark") -> Convert to Mask -> Fill Holes -> Watershed."""
    sm = preprocess(img, rolling, sigma)
    fn = THRESHOLDS[method] if isinstance(method, str) else method
    mask = sm > fn(sm)
    mask = ndi.binary_fill_holes(mask)
    mask = morphology.remove_small_objects(mask, max_size=10)
    # ImageJ's binary watershed: UEPs of the Euclidean distance map (h-maxima, tolerance ~0.5-1 px)
    dist = ndi.distance_transform_edt(mask)
    seeds = measure.label(morphology.h_maxima(ndi.gaussian_filter(dist, 1), h))
    lab = segmentation.watershed(-dist, seeds, mask=mask)
    if exclude_edges:
        lab = segmentation.clear_border(lab)
    lab = morphology.remove_small_objects(lab, max_size=MIN_AREA - 1)
    lab, _, _ = segmentation.relabel_sequential(lab)
    return lab


def morphometry(lab: np.ndarray, intensity: np.ndarray, px_um: float = 1.0) -> pd.DataFrame:
    props = measure.regionprops_table(
        lab, intensity_image=intensity,
        properties=("label", "area", "perimeter", "eccentricity", "solidity", "major_axis_length",
                    "minor_axis_length", "mean_intensity", "centroid", "feret_diameter_max"))
    df = pd.DataFrame(props)
    df["area_um2"] = df.area * px_um ** 2
    # ImageJ shape descriptors
    df["circularity"] = (4 * np.pi * df.area / df.perimeter ** 2).clip(upper=1)
    df["aspect_ratio"] = df.major_axis_length / df.minor_axis_length.replace(0, np.nan)
    df["roundness"] = 4 * df.area / (np.pi * df.major_axis_length ** 2)
    df["integrated_density"] = df.area * df.mean_intensity
    return df


def cell_territories(nuc_lab: np.ndarray, cell_img: np.ndarray, sigma=2.0) -> np.ndarray:
    """Cells = cytoplasm mask split by Voronoi/SKIZ around each nucleus."""
    sm = filters.gaussian(cell_img.astype(float), sigma=sigma, preserve_range=True)
    cmask = sm > filters.threshold_otsu(sm)
    cmask |= nuc_lab > 0
    dist = ndi.distance_transform_edt(nuc_lab == 0)
    return segmentation.watershed(dist, nuc_lab, mask=cmask)


def nc_ratio(nuc_lab, cell_lab) -> pd.DataFrame:
    rows = []
    for r in measure.regionprops(cell_lab):
        nuc_area = (nuc_lab[r.slice][r.image] == r.label).sum()
        rows.append({"label": r.label, "cell_area": r.area, "nucleus_area": nuc_area,
                     "cytoplasm_area": r.area - nuc_area,
                     "nc_ratio": nuc_area / max(r.area - nuc_area, 1)})
    return pd.DataFrame(rows)
