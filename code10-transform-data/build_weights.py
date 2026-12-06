"""Alternative spatial weights and district centroids for the robustness checks (audit C3, A10, D7).

Polygons: data/shapefile/java118.shp with Ciamis (3207) merged with Pangandaran (3218) from
data/java_119.gpkg, as in extract_viirs_gee.py. Rows and columns are ordered by districtID, like
data/WtpQueen.dta (columns _0 ... _117), and the matrices are binary (Stata row-standardizes them).

Writes:
  data/W_queen_borders.dta (+ data/W_queen_borders_WithIds.csv): Queen contiguity of the district
      polygons (shared border or corner, with a 50 m tolerance for slivers). A district with no land
      neighbour (Kepulauan Seribu) is linked to its nearest district by centroid distance.
  data/W_knn6.dta (+ data/W_knn6_WithIds.csv): 6 nearest neighbours by great-circle distance between
      centroids.
  data/java118_centroids.dta: districtID, lon, lat (polygon centroids, computed in EPSG:23830).

Run from the repository root (environment as for extract_viirs_gee.py; no Earth Engine needed):
    .venv-gee/bin/python code10-transform-data/build_weights.py
"""

from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TOL = 50  # metres


def polygons() -> gpd.GeoDataFrame:
    g = gpd.read_file(ROOT / "data/shapefile/java118.shp")[["districtID", "district", "geometry"]]
    g["districtID"] = g["districtID"].astype(int)
    j = gpd.read_file(ROOT / "data/java_119.gpkg")
    pang = j.loc[j["KDJ"].astype(int) == 3218, "geometry"].union_all()
    i = g.index[g["districtID"] == 3207][0]
    g.loc[i, "geometry"] = g.loc[i, "geometry"].union(pang).buffer(0)
    return g.sort_values("districtID").reset_index(drop=True)


def haversine(lon, lat):
    lon, lat = np.radians(lon), np.radians(lat)
    dl, dn = lat[:, None] - lat[None], lon[:, None] - lon[None]
    a = np.sin(dl / 2) ** 2 + np.cos(lat[:, None]) * np.cos(lat[None]) * np.sin(dn / 2) ** 2
    return 2 * 6371 * np.arcsin(np.sqrt(a))


def save(W, ids, name):
    df = pd.DataFrame(W, columns=[f"_{k}" for k in range(len(ids))])
    df.to_stata(ROOT / f"data/{name}.dta", write_index=False, version=118)
    pd.DataFrame(W.astype(int), columns=[str(k) for k in range(len(ids))]).assign(districtID=ids)[
        ["districtID"] + [str(k) for k in range(len(ids))]].to_csv(ROOT / f"data/{name}_WithIds.csv")


def main():
    g = polygons()
    ids = g["districtID"].to_numpy()
    n = len(g)
    m = g.to_crs("EPSG:23830")
    cen = gpd.GeoSeries(m.geometry.centroid, crs="EPSG:23830").to_crs("EPSG:4326")
    lon, lat = cen.x.to_numpy(), cen.y.to_numpy()
    D = haversine(lon, lat)

    # Queen contiguity on the true borders
    buf = m.geometry.buffer(TOL)
    W = np.zeros((n, n))
    for i in range(n):
        hits = buf.index[buf.intersects(m.geometry.iloc[i])]
        for j in hits:
            if j != i:
                W[i, j] = W[j, i] = 1
    for i in np.where(W.sum(1) == 0)[0]:
        j = np.argsort(D[i])[1]
        W[i, j] = W[j, i] = 1
        print(f"{g.district[i]} ({ids[i]}) has no land neighbour: linked to {g.district[j]} ({ids[j]})")
    save(W, ids, "W_queen_borders")
    print(f"Queen (borders): {int(W.sum() / 2)} links, neighbours per district {W.sum(1).min():.0f}-{W.sum(1).max():.0f}")

    # 6 nearest neighbours (not symmetric)
    K = np.zeros((n, n))
    for i in range(n):
        K[i, np.argsort(D[i])[1:7]] = 1
    save(K, ids, "W_knn6")
    print("kNN6: 6 neighbours per district")

    pd.DataFrame({"districtID": ids, "lon": lon, "lat": lat}).to_stata(
        ROOT / "data/java118_centroids.dta", write_index=False, version=118)
    print("wrote data/W_queen_borders.dta, data/W_knn6.dta, data/java118_centroids.dta")


if __name__ == "__main__":
    main()
