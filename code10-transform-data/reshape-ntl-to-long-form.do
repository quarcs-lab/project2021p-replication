capture cls
**=====================================================
** Program Name: Reshape wide to long panel of the viirs dataset
** Date: 2022-03-17 (revised 2026-12-04: VNL V2.1 from Earth Engine as the baseline)
** --------------------------------------------------------------------------------------------
** Inputs/Ouputs:
* Data files used:
    * data/rawData/20261204_java118-vnl21.csv (baseline; built by extract_viirs_gee.py)
    * data/rawData/20220317_java118-viirs.csv (earlier extraction, kept for robustness)
* Data files created as intermediate product:

* Data files created as final product:
    * data/dta_files/java_ntl.dta

**=====================================================

** 1. Setup
clear all
macro drop _all
capture log close
set more off
version 15

** 2. Open log file
log using "reshape-ntl-to-long-form.txt", text replace

** 3. Install modules
*ssc install estout, replace all
*ssc install outreg2, replace all
*ssc install reghdfe, replace all * INFO: http://scorreia.com/software/reghdfe/
*net install gr0009_1, from (http://www.stata-journal.com/software/sj10-1) replace all
*net install tsg_schemes, from("https://raw.githubusercontent.com/asjadnaqvi/Stata-schemes/main/schemes/") replace all
*set scheme white_tableau, permanently
*set scheme gg_tableau, permanently


** 4. Import data
** Baseline (since 2026-12-04): EOG Annual VNL V2.1, average_masked band, 2013-2020, extracted in
** Google Earth Engine by extract_viirs_gee.py (product, bands and polygons in the sidecar .json).
** Earth Engine has no V2.1 image for 2012, so NTL is missing in 2012 and the analysis starts in 2013.
** Robustness: NTL_med (median_masked band, same extraction) and NTL_old (the earlier, undocumented
** extraction in 20220317_java118-viirs.csv, 2012-2020; Ciamis there excludes Pangandaran).

* (a) New extraction, both bands
import delimited "../data/rawData/20261204_java118-vnl21.csv", case(preserve) stringcols(1) clear
destring districtID, replace
keep districtID district year band sum area_km2
replace band = cond(band == "average_masked", "avg", "med")
reshape wide sum, i(districtID year) j(band) string
rename sumavg NTL
rename summed NTL_med
tempfile vnl21
save `vnl21'

* (b) Earlier extraction (wide, 2012-2020)
import delimited "../data/rawData/20220317_java118-viirs.csv", case(preserve) clear
keep viirs2012sum-viirs2020sum districtID
reshape long viirs@sum, i(districtID) j(year)
rename viirssum NTL_old

* (c) Combine: 118 districts x 2012-2020
merge 1:1 districtID year using `vnl21'
assert _merge == 3 if year >= 2013
assert _merge == 1 if year == 2012
drop _merge
bysort districtID (year): replace district = district[_N] if district == ""
bysort districtID (year): replace area_km2 = area_km2[_N] if missing(area_km2)
order districtID district year NTL NTL_med NTL_old
sort districtID year
sum

** Compute long-run trend of ntl (baseline series, 2013-2020)
gen ln_NTL = ln(NTL)
preserve
    keep if year >= 2013
    xtset districtID year
    pfilter ln_NTL, method(hp) trend(trend_ln_NTL) smooth(400)
    keep districtID year trend_ln_NTL
    tempfile trend
    save `trend'
restore
merge 1:1 districtID year using `trend', nogenerate
gen trend_NTL = exp(trend_ln_NTL)
order trend_NTL, after(NTL)
xtset districtID year

** Add labels explaining how the variables were constructed
label variable districtID "District ID (Useful for merging with the map file)"
label variable NTL "Sum of lights, VIIRS VNL V2.1 average_masked (nW/cm2/sr), 2013-2020"
label variable NTL_med "Sum of lights, VIIRS VNL V2.1 median_masked (nW/cm2/sr), 2013-2020"
label variable NTL_old "Sum of lights, earlier extraction (20220317_java118-viirs.csv), 2012-2020"
label variable ln_NTL "Natural log of sum of lights"
label variable trend_ln_NTL "Long-run trend of log NTL; using HP filter 400"
label variable trend_NTL "Trend of NTL"
label variable area_km2 "Area of the district polygon (km2, EPSG:23830; Ciamis with Pangandaran)"

** X. Save dataset
describe
sum NTL NTL_med NTL_old ln_NTL trend_ln_NTL trend_NTL area_km2

save "../data/dta_files/java_ntl.dta", replace

** 99. Close log file
log close

**====================END==============================
