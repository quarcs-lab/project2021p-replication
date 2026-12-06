"""Pixel-level map of the VIIRS nighttime lights used in the paper (Figure 1, Section 3.5).

Downloads the EOG Annual VNL V2.1 average_masked band for 2013 and 2020 from Google Earth Engine
(the same product as extract_viirs_gee.py), clipped to a box around Java, and draws the two years
stacked, with the 118 district boundaries. Writes results/figs/VIIRS_NTL.png (4.7 in wide, text
7-8.5 pt, 7480 px wide, as the Stata figures in code90-light_dark_decomposition/fig_settings.do).
The downloaded rasters are saved in data/rawData/viirs_rasters/. When both rasters are there, the
script reads them and needs no Earth Engine account; --project is needed only to download a missing one.

Run from the repository root:
    .venv-gee/bin/python code10-transform-data/map_viirs_gee.py [--project <gee-project-id>]
"""

import argparse
import io
import urllib.request
import zipfile
from pathlib import Path

import geopandas as gpd
import matplotlib
import matplotlib.pyplot as plt
import numpy as np
import rasterio

matplotlib.use("Agg")
ROOT = Path(__file__).resolve().parents[1]
ASSET = "NOAA/VIIRS/DNB/ANNUAL_V21"
BAND = "average_masked"
YEARS = [2013, 2020]
BOX = [105.05, -8.95, 114.75, -5.75]  # lon/lat: Java and Madura (west, south, east, north)
CAP = 7  # colour scale capped at 7 nW/cm2/sr, so urban cores saturate
RAST = ROOT / "data/rawData/viirs_rasters"


def fetch(year: int, project: str | None) -> Path:
    out = RAST / f"vnl21_{BAND}_{year}_java.tif"
    if out.exists():
        return out
    if project is None:
        raise SystemExit(f"{out} is missing: rerun with --project <gee-project-id> to download it from Earth Engine.")
    import ee  # only needed to download a missing raster

    ee.Initialize(project=project)
    img = (ee.ImageCollection(ASSET).filterDate(f"{year}-01-01", f"{year + 1}-01-01").first().select(BAND))
    url = img.getDownloadURL({"region": ee.Geometry.Rectangle(BOX), "scale": img.projection().nominalScale(),
                              "crs": "EPSG:4326", "format": "GEO_TIFF"})
    data = urllib.request.urlopen(url, timeout=600).read()
    if data[:2] == b"PK":  # zipped
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            data = z.read([n for n in z.namelist() if n.endswith(".tif")][0])
    RAST.mkdir(parents=True, exist_ok=True)
    out.write_bytes(data)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", default=None,
                    help="Google Cloud project for Earth Engine (needed only if a raster is missing)")
    args = ap.parse_args()

    plt.rcParams.update({"font.family": "Helvetica", "font.size": 7.5})
    shp = gpd.read_file(ROOT / "data/shapefile/java118.shp")
    W = 4.7
    fig, axes = plt.subplots(2, 1, figsize=(W, 3.75), constrained_layout=True)
    for ax, (k, y) in zip(axes, enumerate(YEARS)):
        with rasterio.open(fetch(y, args.project)) as src:
            a = src.read(1).astype(float)
            b = src.bounds
        im = ax.imshow(np.clip(a, 0, CAP), extent=[b.left, b.right, b.bottom, b.top], cmap="magma",
                       vmin=0, vmax=CAP, interpolation="nearest")
        shp.boundary.plot(ax=ax, color="#9ecae1", linewidth=0.15, alpha=0.6)
        ax.set_xlim(BOX[0], BOX[2])
        ax.set_ylim(BOX[1], BOX[3])
        ax.set_aspect("equal")
        ax.set_axis_off()
        ax.set_title(f"({'ab'[k]}) {y}", fontsize=8.5, loc="left")
    cb = fig.colorbar(im, ax=axes, shrink=0.6, pad=0.01, aspect=30, extend="max")
    cb.set_label("Radiance (nW/cm$^2$/sr)", fontsize=8)
    cb.ax.tick_params(labelsize=7.5)
    out = ROOT / "results/figs/VIIRS_NTL.png"
    fig.savefig(out, dpi=7480 / W, facecolor="white")
    print(f"wrote {out}")


if __name__ == "__main__":
    main()
