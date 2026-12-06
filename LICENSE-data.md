# Data license

The code in this repository is licensed under the MIT License (see `LICENSE`).

The data files in `data/`, `code40-spatial_panel/` and `results/` are licensed under the
[Creative Commons Attribution 4.0 International License (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/),
Copyright (c) 2026 QuaRCS-lab, to the extent that they are the work of the authors: the district
panel and the files built from it, the spatial weights, the tables and the figures.

Third-party data keep their own terms, and users should cite the original sources:

- **Nighttime lights:** Annual VIIRS Nighttime Lights (VNL) V2.1, Earth Observation Group, Payne
  Institute for Public Policy, Colorado School of Mines, accessed through Google Earth Engine
  (`NOAA/VIIRS/DNB/ANNUAL_V21`). The product is distributed under CC BY 4.0. Cite Elvidge, C. D.,
  Zhizhin, M., Ghosh, T., Hsu, F.-C., and Taneja, J. (2021), "Annual time series of global VIIRS
  nighttime lights derived from monthly averages: 2012 to 2019", *Remote Sensing* 13(5), 922.
  Files: `data/rawData/20261204_java118-vnl21.csv`, `data/rawData/20220317_java118-viirs.csv`,
  `data/rawData/viirs_rasters/`.
- **District boundaries:** geoBoundaries, Indonesia, second-level units (Runfola, D., et al.
  (2020), "geoBoundaries: A global database of political administrative boundaries", *PLoS ONE*
  15(4), e0231866), with data from BPS, the World Food Programme and OCHA ROAP, distributed under
  CC BY 3.0 IGO. Files: `data/shapefile/java118.*`, `data/java_119.gpkg` and the Stata versions in
  `code40-spatial_panel/`; the Thiessen polygons, centroids and weights are built from them.
- **District statistics:** gross regional domestic product, labour force, investment and education
  of the districts of Java, compiled from the publications of BPS (Statistics Indonesia,
  <https://www.bps.go.id>). BPS statistics are public; cite BPS as the source. File:
  `data/rawData/20210923_dataset.csv` and the files built from it.
