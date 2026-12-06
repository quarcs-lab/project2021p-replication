# Replication package for "Converging lights, persistent gaps: Economic density and regional GDP in Java, Indonesia"

## Overview

The code in this package reproduces every table and figure in the paper. Stata runs the main pipeline, from the raw district data and the nighttime-lights extraction to the tables and figures. Python draws Figure 1 and builds two of the spatial weights matrices. The master file `run_all.do` runs the Stata pipeline in one step. It takes about 7 minutes on a desktop computer.

The paper studies regional convergence across the 118 districts of Java, Indonesia, over 2013–2020. It compares official GDP per worker with VIIRS nighttime lights. It splits log GDP per worker into a "light" part, predicted by luminosity, and a "dark" remainder, and decomposes σ- and β-convergence into the two parts.

## Data availability and provenance statements

### Statement about rights

- [x] I certify that the author(s) of the manuscript have legitimate access to and permission to use the data used in this manuscript.
- [x] I certify that the author(s) of the manuscript have documented permission to redistribute/publish the data contained within this replication package.

The data the authors built are licensed under CC BY 4.0 and the code under the MIT License (see `LICENSE-data.md` and `LICENSE`). Third-party data keep their own terms: the VIIRS lights are distributed under CC BY 4.0, the geoBoundaries district boundaries under CC BY 3.0 IGO, and the BPS statistics are public.

### Summary of availability

- [x] All data **are** publicly available.
- [ ] Some data **cannot be made** publicly available.
- [ ] **No data can be made** publicly available.

All data needed to reproduce the results are in this package.

### Details on each data source

| Data | Files | Source and access | Notes |
|---|---|---|---|
| District statistics: real GRDP (constant 2010 prices, with and without mining), labour force, gross fixed capital formation, tertiary share of the labour force, 2011–2020 | `data/rawData/20210923_dataset.csv` | Compiled from the publications of BPS (Statistics Indonesia, <https://www.bps.go.id>): district GRDP, GRDP by expenditure, and *Keadaan Angkatan Kerja* (labour force). Public. | `build_components.do` splits it into `data/dta_files/java_y`, `java_lf`, `java_tert`, `java_pmtb` and `java_inv`. |
| Labour force 2020 of Kulon Progo and Gunung Kidul | in `code10-transform-data/merge_datasets.do` | BPS D.I. Yogyakarta, *Keadaan Angkatan Kerja D.I. Yogyakarta Agustus 2020* (urban plus rural totals: 269,426 and 398,035) | Replaces the urban-only values in the raw file. |
| Nighttime lights (paper) | `data/rawData/20261204_java118-vnl21.csv` and `.json` | Annual VIIRS Nighttime Lights (VNL) V2.1, Earth Observation Group (Elvidge et al. 2021), Google Earth Engine asset `NOAA/VIIRS/DNB/ANNUAL_V21`. CC BY 4.0. Extracted by `code10-transform-data/extract_viirs_gee.py`. | Sum, mean, maximum and pixel count of the `average_masked` (baseline) and `median_masked` radiance over each district, 2013–2020. The `.json` file records the asset, bands, scale, polygons and extraction date. |
| Nighttime lights (earlier extraction) | `data/rawData/20220317_java118-viirs.csv` | Earth Observation Group VIIRS lights, 2012–2020; the product version and extraction method were not recorded. | Used only in one robustness check (Table B.2). Ciamis excludes Pangandaran. |
| Nighttime-light rasters for Figure 1 | `data/rawData/viirs_rasters/*.tif` | Same VNL V2.1 product, `average_masked` band, 2013 and 2020, clipped to Java; downloaded from Earth Engine by `map_viirs_gee.py`. CC BY 4.0. | |
| Earlier merged district dataset, 2012–2020 | `data/dta_files/java_OLD.dta` | Built by the authors in 2021 from the same BPS sources. | Base of the panel in `merge_datasets.do`. Its labour-force growth variables (`n`, `ngr`) lack the corrections below and are not used. |
| District and province area (km²) | `data/dta_files/java_area_district.dta`, `java_area_prov.dta` | BPS. | Used for economic density. |
| Population | `data/dta_files/java_pop118.dta` | BPS (2015 census and projections for other years). | Merged into the panel; not used in the results. |
| Number of districts per province | `data/dta_files/java_district_number.dta` | Counted from the district list. | |
| District polygon identifiers and centroids | `data/dta_files/java118_POLY_ID.dta` | From the district boundaries below. | |
| Provincial GRDP per worker | `data/dta_files/java_gdppwprov.dta` | Built by the authors from BPS provincial GRDP and labour force (before the labour-force corrections). | Merged into the panel; not used in the results. |
| Spatial lag of an earlier lights series | `data/dta_files/java_Wln_NTLpw10000_usingTPqueen.dta` | Built in Python by the authors (2022). | Merged into the panel; not used in the results. |
| District boundaries | `data/shapefile/java118.*` (118 districts), `data/java_119.gpkg` (119 districts, with Pangandaran), `code40-spatial_panel/java118.dta` and `java118_shp.dta` (Stata versions of `java118.shp`) | geoBoundaries (Runfola et al. 2020), Indonesia, second-level units (regencies and cities), <https://www.geoboundaries.org>; geoBoundaries takes them from BPS, the World Food Programme and OCHA ROAP. CC BY 3.0 IGO. Downloaded and cut to Java by the authors in 2021; the release used was not recorded. | The lights and the weights merge Ciamis with Pangandaran, as in the BPS data. |
| Spatial weights A: queen contiguity of Thiessen polygons | `data/WtpQueen.dta` (`data/WtpQueenWithIds.csv` gives the order) | Built in Python by `code10-transform-data/create_WqueenTP.ipynb` (Deepnote, 2022) from `data/shapefile/java118_thiessen.*`. | Ordered by `districtID`. The notebook is included as a record; its paths refer to the original workspace. |
| Spatial weights B and C, centroids | `data/W_queen_borders.dta`, `data/W_knn6.dta` (with `_WithIds.csv` copies), `data/java118_centroids.dta` | Built by `code10-transform-data/build_weights.py` from the district boundaries. | B: queen contiguity of the district polygons; C: six nearest centroids. |

## Computational requirements

### Software requirements

- **Stata** 18 or later (the figures use the `stcolor` scheme). Tested with StataNow 19.5 SE. User-written packages, with the versions used:
  - `xsmle` 1.4.5 (SSC)
  - `spmap` 1.3.2 (SSC)
  - `ftools` 2.50.0 and `reghdfe` 6.13.1 (SSC)
  - `acreg` 1.1.0 (SSC)
  - `sppack` (`spmat` 1.0.3): `net install st0292, from(http://www.stata-journal.com/software/sj13-2)`
  - `pfilter` 2.2: `net install st0503_1, from(http://www.stata-journal.com/software/sj19-1)`
  - `tsg_schemes` (`gg_tableau`): `net install tsg_schemes, from("https://raw.githubusercontent.com/asjadnaqvi/Stata-schemes/main/schemes/")`

  `run_all.do` lists the installation commands and checks that each package is installed before it runs.
- **Python** 3.12, only for Figure 1, the weights B and C, and the lights extraction. The packages are pinned in `code10-transform-data/requirements-gee.txt`. The lights extraction also needs a Google Earth Engine account.

### Controlled randomness

The two-step bootstrap in `light_dark_extensions.do` and the simulated standard errors of the spatial panel model in `light_dark_panel.do` use the seed 20261204, set in each script.

### Memory, runtime and storage

The Stata pipeline takes about 7 minutes on a desktop computer (Intel Core i9-10910, 10 cores, 128 GB of memory, macOS 26). Figure 1 takes under a minute. The package uses about 60 MB of storage.

## Description of programs and code

| Folder | Content |
|---|---|
| `run_all.do` | Master file: checks the packages, then runs the Stata steps in order. |
| `code10-transform-data/` | Data build: `build_components.do` (BPS components), `reshape-ntl-to-long-form.do` (lights), `merge_datasets.do` (district panel `data/java118_NEW.dta`, with the labour-force corrections). Python: `extract_viirs_gee.py` (lights extraction), `map_viirs_gee.py` (Figure 1), `build_weights.py` (weights B and C, centroids), `create_WqueenTP.ipynb` (weights A, record only). |
| `code30-describe-data/` | `summary_statistics.do`: summary statistics. |
| `code40-spatial_panel/` | District boundaries in Stata format, used by the maps. |
| `code90-light_dark_decomposition/` | Main analysis: `light_dark_decomposition.do` (decomposition, elasticities, spatial Durbin models, maps), `light_dark_checks.do` (cross-sectional robustness checks), `light_dark_panel.do` (panel estimates), `light_dark_extensions.do` (elasticities, density, metropolitan areas, inference, spatial weights). `sample_settings.do` sets the sample period and windows; `fig_settings.do` sets the figure style. |
| `data/` | Raw inputs (`rawData/`), base files (`dta_files/`), boundaries, weights and the built datasets. |
| `results/` | Tables (`tabs/`, LaTeX) and figures (`figs/`, PNG). |

Each Stata script writes a log (`.txt`) next to itself. The logs in the package come from the run that produced the included results; absolute paths in them are replaced with `<root>`.

## Instructions to replicators

1. Install the Stata packages listed above.
2. Start Stata in the root folder of the package (the folder that contains `run_all.do`) and run `do run_all.do`. In batch mode: `stata-se -b do run_all.do`. The run overwrites the built datasets in `data/`, the tables and figures in `results/`, and the logs.
3. Figure 1 (optional, Python):

   ```bash
   python3.12 -m venv .venv-gee
   .venv-gee/bin/pip install -r code10-transform-data/requirements-gee.txt
   .venv-gee/bin/python code10-transform-data/map_viirs_gee.py
   ```

   The script reads the rasters in `data/rawData/viirs_rasters/`; it needs an Earth Engine account (`--project <id>`) only if a raster is missing.
4. Weights B and C (optional): `.venv-gee/bin/python code10-transform-data/build_weights.py`.
5. Lights extraction (optional, needs a Google Earth Engine account): `.venv-gee/bin/python code10-transform-data/extract_viirs_gee.py --project <id>`. It writes a new dated CSV to `data/rawData/`; to use it, change the file name in `reshape-ntl-to-long-form.do`. Values can differ slightly if the product has been reprocessed since the extraction date in the `.json` file.

## List of tables and figures

The numbers refer to the submitted version of the paper. All files are in `results/tabs/` and `results/figs/`.

| Exhibit | Program | Output file |
|---|---|---|
| Figure 1 | `code10-transform-data/map_viirs_gee.py` | `VIIRS_NTL.png` |
| Figure 2 | `code90-light_dark_decomposition/light_dark_decomposition.do` | `ld_levels_growth.png` |
| Figure 3 | `light_dark_decomposition.do` | `ld_headline.png` |
| Figure 4 | `light_dark_decomposition.do` | `ld_scatter.png` |
| Figure 5 | `code90-light_dark_decomposition/light_dark_checks.do` | `ld_coefplot.png` |
| Figure 6 | `light_dark_decomposition.do` | `ld_maps.png` |
| Table 1 | `light_dark_decomposition.do` | `ld_elasticity.tex` |
| Table 2 | `light_dark_decomposition.do` | `ld_beta.tex` |
| Table 3 | `light_dark_decomposition.do` | `ld_sdm.tex` |
| Table 4 | `code90-light_dark_decomposition/light_dark_extensions.do` | `ld_ext_density.tex` |
| Table 5 | `light_dark_extensions.do` | `ld_ext_elasticity.tex` |
| Table A.1 | none (written by hand) | `data-desc.tex` |
| Table A.2 | `code30-describe-data/summary_statistics.do` | `sum-stat.tex` |
| Figure B.1 | `light_dark_decomposition.do` | `ld_variance.png` |
| Figure B.2 | `light_dark_decomposition.do` | `ld_map_levels2013.png` |
| Figure B.3 | `light_dark_checks.do` | `ld_coefplot_full.png` |
| Table B.1 | `light_dark_decomposition.do` | `ld_dark_list.tex` |
| Table B.2 | `light_dark_checks.do` | `ld_checks.tex` |
| Table B.3 | `light_dark_extensions.do` | `ld_ext_grid.tex` |
| Table B.4 | `light_dark_extensions.do` | `ld_ext_sigma.tex` |
| Table B.5 | `light_dark_extensions.do` | `ld_ext_inference.tex` |
| Table B.6 | `light_dark_extensions.do` | `ld_ext_spatial.tex` |
| Table D.1 | `code90-light_dark_decomposition/light_dark_panel.do` | `ld_panel.tex` |

Numbers quoted in the text come from these tables or from the logs of the same scripts.

## Data notes

- **Sample:** 118 districts of Java, 2013–2020 (N = 944). `data/java118_NEW.dta` also holds 2012 rows without lights.
- **Ciamis and Pangandaran:** Pangandaran split from Ciamis in 2012. The BPS data for Ciamis include Pangandaran, so the lights and the weights use the union of the two.
- **GDP:** `GDP2` is real GRDP including mining (the measure used in the paper); `GDP` excludes mining.
- **Corrections** (in `merge_datasets.do`; the files in `data/dta_files/` are unchanged):
  - GDP 2013 of Kota Malang (3573): the raw file repeats the 2017 value; it is replaced with the BPS Kota Malang figure at constant 2010 prices (37,541.66 billion Rp; source in the script).
  - Investment 2019 of Jombang (3517): a transcription error gives an investment share of 30.96; it is corrected to 0.3096.
  - Labour force 2020 of Kulon Progo (3401) and Gunung Kidul (3403): the official urban plus rural totals (see the table above).
  - 2016 values of Kepulauan Seribu and the four Madura districts: the raw-data imputation is wrong there (the labour force is about 1.5 times the mean), so the labour force and the tertiary share are re-imputed with the rule below.
- **Imputations in the raw data:** BPS did not publish district labour-force estimates for 2016, so the labour force and the tertiary share in 2016 are the mean of 2015 and 2017. The 2013 labour force of Kota Bandung is also mean-imputed.

## References

- BPS (Statistics Indonesia). District GRDP and *Keadaan Angkatan Kerja* publications, 2011–2020. <https://www.bps.go.id>
- BPS Provinsi D.I. Yogyakarta (2020). *Keadaan Angkatan Kerja D.I. Yogyakarta Agustus 2020*.
- Runfola, D., Anderson, A., Baier, H., Crittenden, M., Dowker, E., Fuhrig, S., Goodman, S., Grimsley, G., Layko, R., Melville, G., Mulder, M., Oberman, R., Panganiban, J., Peck, A., Seitz, L., Shea, S., Slevin, H., Youngerman, R., and Hobbs, L. (2020). geoBoundaries: A global database of political administrative boundaries. *PLoS ONE*, 15(4), e0231866. <https://doi.org/10.1371/journal.pone.0231866>
- Elvidge, C. D., Zhizhin, M., Ghosh, T., Hsu, F.-C., and Taneja, J. (2021). Annual time series of global VIIRS nighttime lights derived from monthly averages: 2012 to 2019. *Remote Sensing*, 13(5), 922. <https://doi.org/10.3390/rs13050922>
