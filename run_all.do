**=====================================================
** Replication package: run the full Stata pipeline
** --------------------------------------------------------------------------------------------
** Usage: from the root of the replication package (the folder that contains run_all.do),
**    Stata GUI:  cd to that folder, then  do run_all.do
**    batch:      stata-se -b do run_all.do      (or stata-mp / stata, as licensed)
**
** Each script runs from its own folder and writes its own log (.txt) there.
** Requires Stata 18 or later (the figures use the stcolor scheme).
** Required user-written packages (checked below before anything runs):
**    ssc install xsmle
**    ssc install spmap
**    ssc install ftools       (needed by reghdfe)
**    ssc install reghdfe
**    ssc install acreg        (Conley standard errors, light_dark_extensions.do)
**    net install st0292, from(http://www.stata-journal.com/software/sj13-2)      (sppack: spmat)
**    net install st0503_1, from(http://www.stata-journal.com/software/sj19-1)    (pfilter)
**    net install tsg_schemes, from("https://raw.githubusercontent.com/asjadnaqvi/Stata-schemes/main/schemes/") (gg_tableau)
**
** Inputs built outside Stata and included in the package (see README.md):
**    the lights CSV (code10-transform-data/extract_viirs_gee.py, Google Earth Engine),
**    the alternative spatial weights and district centroids (code10-transform-data/build_weights.py),
**    the Thiessen-polygon weights data/WtpQueen.dta (code10-transform-data/create_WqueenTP.ipynb).
** Figure 1 is drawn in Python by code10-transform-data/map_viirs_gee.py.
**=====================================================

version 18
clear all
set more off
local root "`c(pwd)'"
capture confirm file "`root'/run_all.do"
if _rc {
    di as error "Run this file from the root of the replication package (the folder that contains run_all.do)."
    exit 601
}

* Check the Stata version and the user-written packages before running anything
if c(stata_version) < 18 {
    di as error "Stata 18 or later is required (the figures use the stcolor scheme)."
    exit 9
}
local missing ""
foreach cmd in xsmle spmap ftools reghdfe spmat pfilter acreg {
    capture which `cmd'
    if _rc local missing "`missing' `cmd'"
}
capture findfile scheme-gg_tableau.scheme
if _rc local missing "`missing' gg_tableau(tsg_schemes)"
if "`missing'" != "" {
    di as error "Missing user-written commands:`missing'. See the installation lines at the top of run_all.do."
    exit 199
}

* 0. Build the BPS component files (java_y, java_lf, java_tert, java_pmtb, java_inv) from the raw dataset
cd "`root'/code10-transform-data"
do build_components.do

* 0b. Lights: data/dta_files/java_ntl.dta from the Earth Engine extraction (VNL V2.1, 2013-2020) and the
*     earlier extraction (used in a robustness check)
do reshape-ntl-to-long-form.do

* 1. Build the district panel (118 districts, 2012-2020): data/java118_NEW.dta
*    (the lights start in 2013, so NTL is missing in 2012; the paper's sample is 2013-2020)
do merge_datasets.do

* 3. Summary statistics, 2013-2020: results/tabs/sum-stat.tex
cd "`root'/code30-describe-data"
do summary_statistics.do

* 8. Light and dark GDP: decomposition of sigma and beta convergence, spatial models, maps and list:
*    results/tabs/ld_elasticity.tex, ld_beta.tex, ld_sdm.tex, ld_dark_list.tex,
*    results/figs/ld_headline.png, ld_levels_growth.png, ld_scatter.png, ld_maps.png, ld_variance.png, ld_map_levels2013.png,
*    data/java118_light_dark.dta, java118_light_dark_cs.dta, java118_light_dark_coefs.dta
cd "`root'/code90-light_dark_decomposition"
do light_dark_decomposition.do

* 9. Cross-sectional robustness checks and the coefficient plots:
*    results/tabs/ld_checks.tex, results/figs/ld_coefplot.png, ld_coefplot_full.png
do light_dark_checks.do

* 10. Panel estimates (two three-year windows, 2014-17 and 2017-20): results/tabs/ld_panel.tex
do light_dark_panel.do

* 11. Elasticities, density, metropolitan areas, endpoint grid, sigma under noise, Conley and bootstrap
*     standard errors, spatial weights: results/tabs/ld_ext_elasticity.tex, ld_ext_density.tex,
*     ld_ext_grid.tex, ld_ext_sigma.tex, ld_ext_inference.tex, ld_ext_spatial.tex
do light_dark_extensions.do

cd "`root'"
di as result "run_all.do finished"
