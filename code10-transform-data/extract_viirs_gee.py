"""Extract annual VIIRS nighttime lights for Java's 118 districts from Google Earth Engine.

Product : EOG Annual VNL V2.1, Earth Engine asset NOAA/VIIRS/DNB/ANNUAL_V21
          (Elvidge et al. 2021, Remote Sensing 13(5):922). In Earth Engine it covers
          2013-2021; it has no 2012 image, so the sample starts in 2013.
Bands   : average_masked (baseline) and median_masked (robustness), in nW/cm2/sr.
          The masked bands set background, fires, flares and other outliers to zero.
Years   : 2013-2020.
Polygons: data/shapefile/java118.shp (118 districts, EPSG:4326). Ciamis (3207) is replaced
          by its union with Pangandaran (3218) from data/java_119.gpkg, because the BPS GDP,
          labour force and population for Ciamis include Pangandaran (audit item A1).
Zonal   : reduceRegions at the product's native scale (15 arc-seconds, about 464 m) in
          EPSG:4326. sum and mean are area-weighted: a pixel on a district border counts
          with the share of the pixel inside the district. count is the weighted number of
          pixels; max is the largest pixel value.

Output  : data/rawData/<YYYYMMDD>_java118-vnl21.csv, one row per district and year, with
          columns districtID, district, province, year, band, sum, mean, max, count, area_km2.
          A sidecar .json records the product, bands, scale, polygons and extraction date.

Run (from the repository root, with an authenticated Earth Engine account):
    uv venv --python 3.12 .venv-gee
    uv pip install --python .venv-gee/bin/python -r code10-transform-data/requirements-gee.txt
    .venv-gee/bin/python code10-transform-data/extract_viirs_gee.py --project <gee-project-id>
"""

import argparse
import datetime as dt
import json
from pathlib import Path

import ee
import geopandas as gpd
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
ASSET = "NOAA/VIIRS/DNB/ANNUAL_V21"
BANDS = ["average_masked", "median_masked"]
YEARS = list(range(2013, 2021))
CIAMIS, PANGANDARAN = "3207", "3218"
BATCH = 15  # features per request, to stay under the Earth Engine payload limit


def district_polygons() -> gpd.GeoDataFrame:
    """java118 polygons, with Ciamis replaced by the union of Ciamis and Pangandaran."""
    g = gpd.read_file(ROOT / "data/shapefile/java118.shp")[["districtID", "district", "province", "geometry"]]
    g["districtID"] = g["districtID"].astype(str)
    j119 = gpd.read_file(ROOT / "data/java_119.gpkg")
    j119["KDJ"] = j119["KDJ"].astype(str)
    pang = j119.loc[j119["KDJ"] == PANGANDARAN, "geometry"].union_all()
    i = g.index[g["districtID"] == CIAMIS][0]
    g.loc[i, "geometry"] = g.loc[i, "geometry"].union(pang).buffer(0)
    g["area_km2"] = g.to_crs("EPSG:23830").area / 1e6  # DGN95 / Indonesia TM-3 zone 49.1
    return g


def annual_stack(scale_proj):
    """One image with a band per (band, year), e.g. average_masked_2013."""
    coll = ee.ImageCollection(ASSET)
    imgs = []
    for y in YEARS:
        img = coll.filterDate(f"{y}-01-01", f"{y + 1}-01-01").first()
        imgs.append(img.select(BANDS, [f"{b}_{y}" for b in BANDS]))
    return ee.Image.cat(imgs).setDefaultProjection(scale_proj)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True, help="Google Cloud project for Earth Engine")
    ap.add_argument("--out", default=None, help="output CSV (default: data/rawData/<today>_java118-vnl21.csv)")
    args = ap.parse_args()
    ee.Initialize(project=args.project)

    coll = ee.ImageCollection(ASSET)
    years_avail = coll.aggregate_array("system:index").getInfo()
    missing = [y for y in YEARS if f"{y}0101" not in years_avail]
    if missing:
        raise SystemExit(f"{ASSET} has no image for {missing}; available: {years_avail}")
    proj = coll.first().projection()
    scale = proj.nominalScale().getInfo()
    stack = annual_stack(proj)

    reducer = (ee.Reducer.sum()
               .combine(ee.Reducer.mean(), sharedInputs=True)
               .combine(ee.Reducer.max(), sharedInputs=True)
               .combine(ee.Reducer.count(), sharedInputs=True))

    g = district_polygons()
    rows = []
    for start in range(0, len(g), BATCH):
        part = g.iloc[start:start + BATCH]
        fc = ee.FeatureCollection(json.loads(part[["districtID", "geometry"]].to_json()))
        res = stack.reduceRegions(collection=fc, reducer=reducer, scale=scale, crs="EPSG:4326").getInfo()
        for f in res["features"]:
            p = f["properties"]
            for b in BANDS:
                for y in YEARS:
                    k = f"{b}_{y}"
                    rows.append({"districtID": p["districtID"], "year": y, "band": b,
                                 "sum": p[f"{k}_sum"], "mean": p[f"{k}_mean"],
                                 "max": p[f"{k}_max"], "count": p[f"{k}_count"]})
        print(f"districts {start + 1}-{start + len(part)} done")

    out = pd.DataFrame(rows).merge(g[["districtID", "district", "province", "area_km2"]], on="districtID")
    out = out[["districtID", "district", "province", "year", "band", "sum", "mean", "max", "count", "area_km2"]]
    out = out.sort_values(["band", "districtID", "year"]).reset_index(drop=True)
    assert len(out) == 118 * len(YEARS) * len(BANDS), len(out)

    today = dt.date.today()
    path = Path(args.out) if args.out else ROOT / f"data/rawData/{today:%Y%m%d}_java118-vnl21.csv"
    out.to_csv(path, index=False)
    meta = {
        "asset": ASSET,
        "product": "EOG Annual VIIRS Nighttime Lights (VNL) V2.1",
        "reference": "Elvidge, C.D., Zhizhin, M., Ghosh, T., Hsu, F.-C., Taneja, J. (2021). Annual time series of global VIIRS nighttime lights derived from monthly averages: 2012 to 2019. Remote Sensing 13(5), 922. doi:10.3390/rs13050922",
        "bands": BANDS,
        "units": "nW/cm2/sr",
        "years": YEARS,
        "images_available": years_avail,
        "scale_m": scale,
        "crs": "EPSG:4326",
        "reducers": "sum, mean (area-weighted), max, count (weighted pixel count)",
        "polygons": "data/shapefile/java118.shp; Ciamis (3207) = union with Pangandaran (3218) from data/java_119.gpkg",
        "area_km2": "polygon area in EPSG:23830",
        "extracted": today.isoformat(),
        "earthengine_api": ee.__version__,
        "script": "code10-transform-data/extract_viirs_gee.py",
    }
    path.with_suffix(".json").write_text(json.dumps(meta, indent=2) + "\n")
    print(f"wrote {path} ({len(out)} rows) and {path.with_suffix('.json').name}")


if __name__ == "__main__":
    main()
