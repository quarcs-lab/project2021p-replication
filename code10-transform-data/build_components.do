capture cls
**=====================================================
** Program Name: Build the BPS component files of the district panel from the raw dataset
** Date: 2026-12-04
** --------------------------------------------------------------------------------------------
** Input:   ../data/rawData/20210923_dataset.csv (the final vintage of the BPS district dataset,
**          118 districts, 2011-2020; earlier vintages in rawData/ contain unit errors and are not used)
** Outputs: ../data/dta_files/java_y.dta     real GRDP, constant 2010 prices (bil. Rp)
**          ../data/dta_files/java_lf.dta    labour force (persons)
**          ../data/dta_files/java_tert.dta  share of tertiary-educated labour force
**          ../data/dta_files/java_pmtb.dta  gross fixed capital formation (mil. Rp)
**          ../data/dta_files/java_inv.dta   gross fixed capital formation (bil. Rp) = pmtb / 1000
**
** These files are the inputs of merge_datasets.do. The raw values are copied unchanged:
** all corrections (2016 imputation, 2020 labour force of Kulon Progo and Gunung Kidul,
** Jombang investment 2019) are applied in merge_datasets.do.
** Files in ../data/dta_files that are not built here are documented in ../data/dta_files/README.md.
**=====================================================

clear all
set more off
version 16

capture log close
log using "build_components.txt", text replace

import delimited "../data/rawData/20210923_dataset.csv", varnames(1) case(preserve) clear
assert _N == 1180
isid bps_code year
rename bps_code districtID
recast int districtID year
label variable districtID    "District ID"
label variable district_name "District Name"
label variable year          "Year"

gen float inv = pmtb / 1000

local labels_y    "Real GRDP Base 2010 (bil. Rp). Source: BPS"
local labels_lf   "Number of Labour Force. Source: BPS"
local labels_tert "Share of Tertiary Educated Labour Force. Source: BPS"
local labels_pmtb "Gross Fixed Capital Formation (GFCF). Source: BPS"
local labels_inv  "Real GFCF (bil. Rp). Source: BPS"

foreach v in y lf tert pmtb inv {
    preserve
    keep districtID district_name year `v'
    recast float `v', force
    label variable `v' "`labels_`v''"
    compress district_name
    if "`v'" == "inv" sort districtID year   // the committed java_inv.dta is sorted; the others keep the CSV order
    save "../data/dta_files/java_`v'.dta", replace
    restore
}

log close
