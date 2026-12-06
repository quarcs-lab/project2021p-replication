capture cls
**=====================================================
** Program Name: Light and dark GDP -- cross-sectional robustness checks of the sigma and beta decompositions
** Date: 2026-12-04
** --------------------------------------------------------------------------------------------
** Approach:
**   Each check rebuilds the light/dark split and the cross-section, then reports
**   (i) beta for GDP, light and dark (growth on initial log GDP per worker) in three specifications:
**       unconditional, province fixed effects, and Solow controls in Y0 (OLS, HC1 standard errors);
**       within each specification the three regressions share the regressors, so
**       beta_GDP = beta_light + beta_dark exactly;
**   (ii) the change in the cross-district variance of GDP, light and dark between the endpoints.
**   Checks:
**     (0) Baseline: pooled b (Y0-2020, year effects), Y0 -> 2020 (T = 2020 - Y0), 118 districts.
**     (1) End in 2019 (before COVID-19): b re-estimated on Y0-2019; Y0 -> 2019.
**     (2) Two-year averages at the endpoints: (Y0 + Y0+1)/2 -> (2019+2020)/2 (T = 2019 - Y0).
**     (3) b from the Y0 cross-section.   (4) b from the 2020 cross-section.
**     (5) Without the six districts of DKI Jakarta (b re-estimated).
**     (6) Without the mining-intensive districts: mining > 10% of GRDP in Y0 (b re-estimated).
**     (7) Without statistical outliers: |studentized residual| > 2.5 in any of the three baseline
**         unconditional regressions (b re-estimated).
**     (8) Lights from the median_masked band of VNL V2.1 instead of average_masked (b re-estimated).
**     (9) Lights from the earlier, undocumented extraction (data/rawData/20220317_java118-viirs.csv),
**         same years (b re-estimated).
**   Coefficient plot: beta for GDP, light and dark (95% CI) for the baseline OLS (unconditional,
**   province FE, Solow controls), the spatial Durbin models 1-4 (total effects, from
**   light_dark_decomposition.do), and checks (1)-(9), unconditional.
**
** Inputs/Ouputs:
* Data files used: ../data/java118_NEW.dta
*                  ../data/java118_light_dark_coefs.dta (OLS and SDM coefficients from light_dark_decomposition.do)
* Tables created:  ../results/tabs/ld_checks.tex
* Figures created: ../results/figs/ld_coefplot.png (main text: baseline and checks, unconditional),
*                  ../results/figs/ld_coefplot_full.png (appendix: OLS, SDM and checks)
**=====================================================

** 0. Working directory
* Run this file from its own folder (code90-light_dark_decomposition), or via run_all.do at the repo root.
* Run light_dark_decomposition.do first (it creates java118_light_dark_coefs.dta).

** 1. Setup
clear all
macro drop _all
capture log close
set more off
version 18   // the stcolor scheme needs Stata 18

** 2. Open log file
log using "light_dark_checks.txt", text replace

global CTRL ln_invSh ln_tert ln_ngr
set scheme stcolor
global cGDP   "0 0 0"
global cLight "230 159 0"
global cDark  "0 114 178"
graph set window fontface "Helvetica"
run fig_settings.do   // figure size, text sizes, export resolution; programs gexport and minuslab
run sample_settings.do   // sample period: $Y0, $Y1, $T, $NY



**=====================================================
** 3. Helper programs
**=====================================================
capture program drop pstars
program define pstars, rclass
    args b se
    local p = 2 * normal(-abs(`b' / `se'))
    local s ""
    if `p' < 0.10 local s "\sym{*}"
    if `p' < 0.05 local s "\sym{**}"
    if `p' < 0.01 local s "\sym{***}"
    return local s "`s'"
end

capture program drop fmtcell
program define fmtcell, rclass
    args b se
    pstars `b' `se'
    local st "`r(s)'"
    return local b  = string(`b', "%7.3f") + "`st'"
    return local se = "(" + string(`se', "%7.3f") + ")"
end

* One check: split with elasticity b, build the cross-section between the start and end years
* (averaged when two years are given), and store beta (3 specifications x GDP/light/dark) and the
* change in variance in globals ck<k>_*. Option outliers saves the districts with
* |studentized residual| > 2.5 in any unconditional regression to the file in outfile().
capture program drop docheck
program define docheck
    syntax, k(integer) b(real) t(real) start(numlist) end(numlist) [ifcond(string) outfile(string)]
    preserve
    if `"`ifcond'"' != "" keep if `ifcond'
    recast double lnGDP   // collapse below keeps the storage type: averaging floats breaks the exact identity
    gen double light = `b' * lnNTL
    gen double dark  = lnGDP - light
    * Solow controls measured in Y0
    foreach c of global CTRL {
        bysort districtID: egen double c_`c' = max(cond(year == $Y0, `c', .))
    }
    gen byte per = .
    foreach y of numlist `start' {
        replace per = 1 if year == `y'
    }
    foreach y of numlist `end' {
        replace per = 2 if year == `y'
    }
    keep if per < .
    collapse (mean) lnGDP light dark (first) provinceID c_*, by(districtID per)
    reshape wide lnGDP light dark, i(districtID) j(per)
    rename c_* *
    gen double y0 = lnGDP1
    rename (lnGDP1 lnGDP2) (GDP1 GDP2)
    foreach v in GDP light dark {
        gen double g_`v' = (`v'2 - `v'1) / `t'
        quietly summarize `v'1
        local v1 = r(Var)
        quietly summarize `v'2
        global ck`k'_dv_`v' = r(Var) - `v1'
        global ck`k'_pv_`v' = 100 * (r(Var) / `v1' - 1)
    }
    global ck`k'_N = _N
    global ck`k'_b = `b'
    if "`outfile'" != "" gen byte out = 0
    forvalues s = 1/3 {
        local X ""
        if `s' == 2 local X "i.provinceID"
        if `s' == 3 local X "$CTRL"
        foreach v in GDP light dark {
            quietly reg g_`v' y0 `X', vce(robust)
            global ck`k'_b_`v'_`s'  = _b[y0]
            global ck`k'_se_`v'_`s' = _se[y0]
            if "`outfile'" != "" & `s' == 1 {
                * studentized residuals (they do not depend on the standard errors)
                quietly reg g_`v' y0
                predict double rs, rstudent
                replace out = 1 if abs(rs) > 2.5
                drop rs
            }
        }
        assert abs(${ck`k'_b_GDP_`s'} - ${ck`k'_b_light_`s'} - ${ck`k'_b_dark_`s'}) < 1e-8
        assert e(N) == _N
    }
    if "`outfile'" != "" {
        di as txt "Statistical outliers (|studentized residual| > 2.5 in any unconditional regression):"
        list districtID if out == 1, noobs clean
        keep districtID out
        save "`outfile'", replace
    }
    di as res "Check `k': b = " %6.3f `b' "  N = " _N "  beta (uncond.) GDP " %7.4f ${ck`k'_b_GDP_1} ///
        "  light " %7.4f ${ck`k'_b_light_1} "  dark " %7.4f ${ck`k'_b_dark_1} ///
        "  dVar GDP " %6.3f ${ck`k'_dv_GDP} " light " %6.3f ${ck`k'_dv_light} " dark " %6.3f ${ck`k'_dv_dark}
    restore
end



**=====================================================
** 4. Data
**=====================================================
use "../data/java118_NEW.dta", clear
keep districtID district provinceID year ln_GDP2pw10000 ln_NTLpw10000 NTL_med NTL_old lf GDP GDP2 $CTRL
keep if year >= $Y0
assert _N == 118 * $NY
rename (ln_GDP2pw10000 ln_NTLpw10000) (lnGDP lnNTL)
* Alternative lights series, per worker (as ln_NTLpw10000 in merge_datasets.do)
gen double lnNTL_med = ln(10000 * NTL_med / lf)
gen double lnNTL_old = ln(10000 * NTL_old / lf)
drop NTL_med NTL_old lf
* Mining share of GRDP in Y0: 1 - GRDP excluding mining / GRDP including mining
bysort districtID: egen double msh = max(cond(year == $Y0, 1 - GDP / GDP2, .))
drop GDP GDP2
gen byte jakarta = floor(districtID / 100) == 31
gen byte mining  = msh > 0.10
tab jakarta if year == $Y0
tab mining if year == $Y0
quietly count if mining & year == $Y0
global nmining = r(N)
list districtID district msh if mining & year == $Y0, noobs clean
sort districtID year



**=====================================================
** 5. The checks
**=====================================================
* (0) Baseline
reg lnGDP lnNTL i.year, vce(cluster districtID)
local b0 = _b[lnNTL]
tempfile outl
docheck, k(0) b(`b0') t($T) start($Y0) end(2020) outfile(`outl')

* Check: the baseline reproduces Table ld_beta and the OLS columns of ld_sdm (models 1-3)
preserve
use "../data/java118_light_dark_coefs.dta", clear
keep if method == "OLS" & model <= 3
forvalues i = 1/`=_N' {
    local m = model[`i']
    local v = var[`i']
    assert abs(b[`i'] - ${ck0_b_`v'_`m'}) < 1e-8
}
restore

* (1) End in 2019
reg lnGDP lnNTL i.year if year <= 2019, vce(cluster districtID)
docheck, k(1) b(`=_b[lnNTL]') t(`=2019 - $Y0') start($Y0) end(2019)

* (2) Two-year averages at the endpoints (same years for b as the baseline)
docheck, k(2) b(`b0') t(`=2019 - $Y0') start($Y0 `=$Y0 + 1') end(2019 2020)

* (3)-(4) b from the Y0 and from the 2020 cross-section
reg lnGDP lnNTL if year == $Y0, vce(robust)
docheck, k(3) b(`=_b[lnNTL]') t($T) start($Y0) end(2020)
reg lnGDP lnNTL if year == 2020, vce(robust)
docheck, k(4) b(`=_b[lnNTL]') t($T) start($Y0) end(2020)

* (5) Without Jakarta
reg lnGDP lnNTL i.year if !jakarta, vce(cluster districtID)
docheck, k(5) b(`=_b[lnNTL]') t($T) start($Y0) end(2020) ifcond(!jakarta)

* (6) Without the mining-intensive districts
reg lnGDP lnNTL i.year if !mining, vce(cluster districtID)
docheck, k(6) b(`=_b[lnNTL]') t($T) start($Y0) end(2020) ifcond(!mining)

* (7) Without the statistical outliers of the baseline
merge m:1 districtID using `outl', assert(match) nogen
reg lnGDP lnNTL i.year if !out, vce(cluster districtID)
docheck, k(7) b(`=_b[lnNTL]') t($T) start($Y0) end(2020) ifcond(!out)
quietly count if out & year == $Y0
global nout = r(N)
levelsof district if out & year == $Y0, local(outnames) clean separate(", ")
local outnames : subinstr local outnames "Kabupaten " "Kab. ", all
di "Outliers: `outnames'"

* (8)-(9) Other lights series: swap lnNTL, re-estimate b, and swap back
local k = 7
foreach alt in med old {
    local ++k
    rename lnNTL lnNTL_base
    gen double lnNTL = lnNTL_`alt'
    reg lnGDP lnNTL i.year, vce(cluster districtID)
    docheck, k(`k') b(`=_b[lnNTL]') t($T) start($Y0) end(2020)
    drop lnNTL
    rename lnNTL_base lnNTL
}
global KMAX = 9



**=====================================================
** 6. Table
**=====================================================
local lab0 "Baseline"
local lab1 "End in 2019"
local lab2 "Two-year averages"
local lab3 "\(b\) from $Y0"
local lab4 "\(b\) from 2020"
local lab5 "Excl. Jakarta"
local lab6 "Excl. mining"
local lab7 "Excl. outliers"
local lab8 "Median lights"
local lab9 "Earlier lights data"

local Sc "S[table-format=-1.3, table-space-text-post=\sym{***}]"
tempname fh
file open `fh' using "../results/tabs/ld_checks.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\footnotesize" _n "\setlength{\tabcolsep}{2.5pt}" _n
file write `fh' "\begin{tabular}{l S[table-format=1.3] S[table-format=3.0] @{\hspace{5pt}} *{9}{`Sc'} *{3}{S[table-format=-2.0]}}" _n "\toprule" _n
file write `fh' " & & & \multicolumn{3}{c}{Unconditional} & \multicolumn{3}{c}{Province FE} & \multicolumn{3}{c}{Solow controls} & \multicolumn{3}{c}{\(\Delta\) variance (\%)} \\" _n
file write `fh' "\cmidrule(lr){4-6}\cmidrule(lr){7-9}\cmidrule(lr){10-12}\cmidrule(lr){13-15}" _n
file write `fh' "Check & {\(b\)} & {\(N\)} & {GDP} & {Light} & {Dark} & {GDP} & {Light} & {Dark} & {GDP} & {Light} & {Dark} & {GDP} & {Light} & {Dark} \\" _n "\midrule" _n
forvalues k = 0/$KMAX {
    local rowb  = "(`k') `lab`k'' & " + string(${ck`k'_b}, "%5.3f") + " & ${ck`k'_N}"
    local rowse " & {} & {}"
    forvalues s = 1/3 {
        foreach v in GDP light dark {
            fmtcell ${ck`k'_b_`v'_`s'} ${ck`k'_se_`v'_`s'}
            local rowb  "`rowb' & `r(b)'"
            local rowse "`rowse' & `r(se)'"
        }
    }
    foreach v in GDP light dark {
        local rowb  = "`rowb' & " + string(round(${ck`k'_pv_`v'}), "%4.0f")
        local rowse = "`rowse' & {}"
    }
    file write `fh' "`rowb' \\" _n "`rowse' \\" _n
    if `k' == 0 file write `fh' "\midrule" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
* counts below ten in words, as in the text
local numw "one two three four five six seven eight nine"
local nminw = cond(inrange(${nmining}, 1, 9), word("`numw'", ${nmining}), string(${nmining}))
local noutw = cond(inrange(${nout}, 1, 9), word("`numw'", ${nout}), string(${nout}))
file write `fh' "\item \textit{Note}: The table reports the convergence coefficient \(\beta\) on initial log GDP per worker for the average annual growth of log GDP per worker (GDP), light GDP and dark GDP. Light GDP \(= b \times\) log NTL per worker, and dark GDP \(=\) log GDP per worker \(-\) light GDP. Estimates are OLS, with heteroskedasticity-robust standard errors in parentheses, for 118 districts unless stated otherwise. In each specification, \(\beta_{\text{GDP}} = \beta_{\text{Light}} + \beta_{\text{Dark}}\). The Solow controls are the log investment share, the log share of tertiary-educated workers and log(1 + labour-force growth), all in $Y0. \(\Delta\) variance is the percentage change in the cross-district variance between the start and the end of the period. \(b\) is the elasticity that defines the split; it is re-estimated on the sample of each check (pooled OLS with year effects), except in (3)--(4). The checks are as follows. (1) Sample period $Y0--2019. (2) Averages of $Y0 and `=$Y0 + 1' and of 2019 and 2020. (3)--(4) \(b\) from the $Y0 or the 2020 cross-section. (5) Without the six districts of DKI Jakarta. (6) Without the `nminw' districts where mining exceeded 10 percent of GRDP in $Y0. (7) Without the `noutw' districts with an absolute studentized residual above 2.5 in at least one of the three baseline unconditional regressions (GDP, light and dark): `outnames'. (8) Lights from the median-masked rather than the average-masked VIIRS VNL V2.1 composites. (9) Lights from an earlier extraction of annual VIIRS composites of undocumented version (Ciamis without Pangandaran). \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'



**=====================================================
** 7. Coefficient plot
**=====================================================
* Rows (top to bottom): baseline OLS (3), SDM (4), checks (1)-(9) unconditional
clear
set obs 0
gen int row = .
gen str5 var = ""
gen double b = .
gen double se = .
tempfile cp
save `cp'

use "../data/java118_light_dark_coefs.dta", clear
keep if (method == "OLS" & model <= 3) | method == "SDM"
gen int row = cond(method == "OLS", model, 3 + model)
keep row var b se
append using `cp'
local N0 = _N
forvalues k = 1/$KMAX {
    foreach v in GDP light dark {
        local ++N0
        set obs `N0'
        replace row = 7 + `k'                 in `N0'
        replace var = "`v'"                   in `N0'
        replace b   = ${ck`k'_b_`v'_1}        in `N0'
        replace se  = ${ck`k'_se_`v'_1}       in `N0'
    }
}
assert _N == (7 + $KMAX) * 3
gen double lo = b - invnormal(0.975) * se
gen double hi = b + invnormal(0.975) * se

* (a) Main text: baseline and the nine checks, unconditional specification
preserve
keep if row == 1 | row >= 8
gen double ypos = cond(row == 1, 0, -(row - 6))
replace ypos = ypos + 0.22 if var == "GDP"
replace ypos = ypos - 0.22 if var == "dark"
foreach v in light dark {
    quietly summarize b if row == 1 & var == "`v'"
    local base_`v' = r(mean)
}
* Row labels as in Table ld_checks
local ylab `"0 "{bf:(0) Baseline}" -2 "(1) End in 2019" -3 "(2) Two-year averages" -4 "(3) {it:b} from $Y0" -5 "(4) {it:b} from 2020" -6 "(5) Excl. Jakarta" -7 "(6) Excl. mining" -8 "(7) Excl. outliers" -9 "(8) Median lights" -10 "(9) Earlier lights data""'
minuslab -0.04 0.01 0.04 %4.2f
local xl `"`r(lab)'"'
twoway (rcap lo hi ypos if var == "GDP",   horizontal lcolor("$cGDP") lwidth(medthin) msize(*0.6)) ///
       (scatter ypos b if var == "GDP",    msymbol(O) msize(*0.6) mcolor("$cGDP")) ///
       (rcap lo hi ypos if var == "light", horizontal lcolor("$cLight") lwidth(medthin) msize(*0.6)) ///
       (scatter ypos b if var == "light",  msymbol(D) msize(*0.6) mcolor("$cLight")) ///
       (rcap lo hi ypos if var == "dark",  horizontal lcolor("$cDark") lwidth(medthin) msize(*0.6)) ///
       (scatter ypos b if var == "dark",   msymbol(S) msize(*0.6) mcolor("$cDark")), ///
    xline(0, lcolor(gs8) lpattern(dash)) ///
    xline(`base_light', lcolor("$cLight%50") lpattern(shortdash)) xline(`base_dark', lcolor("$cDark%50") lpattern(shortdash)) ///
    yline(-1, lcolor(gs13) lpattern(solid)) ///
    ylabel(`ylab', angle(0) labsize($fsTick) noticks nogrid) yscale(range(-10.5 0.5)) ///
    xtitle("Convergence coefficient {&beta} (95% CI)", size($fsAxis)) ytitle("") ///
    xlabel(`xl', labsize($fsTick)) ///
    legend(order(2 "GDP" 4 "Light GDP" 6 "Dark GDP") position(6) rows(1) size($fsLab) region(lcolor(none))) ///
    xsize($FW) ysize(3.8) name(coefplot, replace)
gexport ld_coefplot
restore

* (b) Appendix: baseline OLS (3), SDM (4) and the checks (9); groups separated by a gap
gen double ypos = -(row + cond(row > 3, 1, 0) + cond(row > 7, 1, 0))
replace ypos = ypos + 0.22 if var == "GDP"
replace ypos = ypos - 0.22 if var == "dark"
local ylab `"0 "{bf:Baseline OLS}" -1 "(1) Unconditional" -2 "(2) Province FE" -3 "(3) Solow controls" -4 "{bf:Spatial Durbin (total effect)}" -5 "(1) Unconditional" -6 "(2) Province FE" -7 "(3) Solow controls" -8 "(4) Controls + province FE""'
local ylab `"`ylab' -9 "{bf:Checks (unconditional)}" -10 "(1) End in 2019" -11 "(2) Two-year averages" -12 "(3) {it:b} from $Y0" -13 "(4) {it:b} from 2020""'
local ylab `"`ylab' -14 "(5) Excl. Jakarta" -15 "(6) Excl. mining" -16 "(7) Excl. outliers" -17 "(8) Median lights" -18 "(9) Earlier lights data""'
minuslab -0.06 0.02 0.06 %4.2f
local xl `"`r(lab)'"'
twoway (rcap lo hi ypos if var == "GDP",   horizontal lcolor("$cGDP") lwidth(medthin) msize(*0.6)) ///
       (scatter ypos b if var == "GDP",    msymbol(O) msize(*0.6) mcolor("$cGDP")) ///
       (rcap lo hi ypos if var == "light", horizontal lcolor("$cLight") lwidth(medthin) msize(*0.6)) ///
       (scatter ypos b if var == "light",  msymbol(D) msize(*0.6) mcolor("$cLight")) ///
       (rcap lo hi ypos if var == "dark",  horizontal lcolor("$cDark") lwidth(medthin) msize(*0.6)) ///
       (scatter ypos b if var == "dark",   msymbol(S) msize(*0.6) mcolor("$cDark")), ///
    xline(0, lcolor(gs8) lpattern(dash)) ///
    ylabel(`ylab', angle(0) labsize($fsTick) noticks nogrid) yscale(range(-18.6 0.4)) ///
    yline(-4 -9, lcolor(gs13) lpattern(solid)) ///
    xtitle("Convergence coefficient {&beta} (95% CI)", size($fsAxis)) ytitle("") ///
    xlabel(`xl', labsize($fsTick)) xscale(range(-0.065 0.065)) ///
    legend(order(2 "GDP" 4 "Light GDP" 6 "Dark GDP") position(6) rows(1) size($fsLab) region(lcolor(none))) ///
    xsize($FW) ysize(5.8) graphregion(margin(r=4)) name(coefplot_full, replace)
gexport ld_coefplot_full



**=====================================================
** 8. Key numbers for the text
**=====================================================
forvalues k = 0/$KMAX {
    di "Check `k' (`lab`k''): b " %5.3f ${ck`k'_b} "  N ${ck`k'_N}"
    forvalues s = 1/3 {
        di "   spec `s': GDP " %7.4f ${ck`k'_b_GDP_`s'} " (" %6.4f ${ck`k'_se_GDP_`s'} ")  light " %7.4f ${ck`k'_b_light_`s'} ///
           " (" %6.4f ${ck`k'_se_light_`s'} ")  dark " %7.4f ${ck`k'_b_dark_`s'} " (" %6.4f ${ck`k'_se_dark_`s'} ")"
    }
    di "   dVar GDP " %6.3f ${ck`k'_dv_GDP} " [" %4.0f ${ck`k'_pv_GDP} "%]  light " %6.3f ${ck`k'_dv_light} ///
       " [" %4.0f ${ck`k'_pv_light} "%]  dark " %6.3f ${ck`k'_dv_dark} " [" %4.0f ${ck`k'_pv_dark} "%]"
}



** 99. Close log file
log close

**====================END==============================
