capture cls
**=====================================================
** Program Name: Light and dark GDP -- Phase 2 checks of the pre-submission audit (audit item 4)
** Date: 2026-12-04
** --------------------------------------------------------------------------------------------
** Approach: the cross-section of light_dark_decomposition.do (growth Y0 -> Y1 on ln y_Y0, light =
** b x log NTL per worker, dark = log GDP per worker - light) under the audit's checks:
**   A. Elasticity (D1): b from the pooled levels (baseline), within districts (district and year FE,
**      annual panel) and in long differences (growth of GDP on growth of NTL, Y0 -> Y1).
**   B. Density and urban structure (D2, D7, D9): initial log labour density (no lights), initial log
**      lit density, lit density instrumented (labour density and the lit density of Y0+1 and Y0+2),
**      a city (kota) dummy, regencies and cities separately.
**   C. Commuting (D5): the districts of five metropolitan areas merged into one unit each, b
**      re-estimated on the merged panel.
**   D. Timing (D3): every start/end pair with at least three years between them.
**   E. Noise in sigma (D6): variances of single years, of three-year averages, and the covariance of
**      adjacent years (the variance of the persistent part, if the noise is independent across years).
**   F. Inference (D8): Conley standard errors (Bartlett kernel, 50/100/200 km) and a two-step district
**      bootstrap that re-estimates b in each draw.
**   G. Spatial weights and specification (C1, C3, C4): spatial Durbin models with Thiessen queen
**      (baseline), queen on the district borders and six nearest neighbours; province dummies with
**      and without spatial lags; likelihood-ratio tests of the SDM against OLS.
**
** Inputs/Ouputs:
* Data files used: ../data/java118_NEW.dta, ../data/java118_centroids.dta,
*                  ../data/WtpQueen.dta, ../data/W_queen_borders.dta, ../data/W_knn6.dta
*                  (rows/columns ordered by districtID; the last three from code10-transform-data/build_weights.py)
* Tables created:  ../results/tabs/ld_ext_elasticity.tex, ld_ext_density.tex, ld_ext_grid.tex,
*                  ld_ext_sigma.tex, ld_ext_inference.tex, ld_ext_spatial.tex
**=====================================================

** 0. Working directory
* Run this file from its own folder (code90-light_dark_decomposition), or via run_all.do at the repo root.

** 1. Setup
clear all
macro drop _all
capture log close
set more off
version 18

** 2. Open log file
log using "light_dark_extensions.txt", text replace

global CTRL ln_invSh ln_tert ln_ngr
run sample_settings.do   // sample period: $Y0, $Y1, $T, $NY
set seed 20261204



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
    return scalar p = `p'
end

capture program drop fmtcell
program define fmtcell, rclass
    args b se
    if missing(`b') {
        return local b "{--}"
        return local se "{}"
        exit
    }
    pstars `b' `se'
    local st "`r(s)'"
    local bs = strtrim(string(`b', "%7.3f"))
    if "`bs'" == "-0.000" local bs "0.000"
    return local b  = "`bs'" + "`st'"
    return local se = "(" + string(`se', "%7.3f") + ")"
end

* Cross-section between two years from the panel in memory: light = b x lnNTL, dark = lnGDP - light;
* growth per year, initial log GDP per worker (y0), initial densities and controls.
capture program drop mkcs
program define mkcs
    syntax, b(real) start(integer) end(integer) [slope(real 0) dcoef(real 0)]
    keep if inlist(year, `start', `end')
    * slope: b varies with initial labour density, b_i = b + slope x (d_i - mean d); light then also
    * keeps the fitted density term dcoef x (d_i - mean d), so that its level does not depend on the
    * units of NTL (growth and beta are the same with or without it)
    if `slope' == 0 gen double light = `b' * lnNTL
    else            gen double light = (`b' + `slope' * ld0c) * lnNTL + `dcoef' * ld0c
    gen double dark  = lnGDP - light
    keep districtID provinceID city lon lat ndensIV ld0c year lnGDP lnNTL light dark lnLdens lnNdens $CTRL
    reshape wide lnGDP lnNTL light dark lnLdens lnNdens $CTRL, i(districtID) j(year)
    local T = `end' - `start'
    gen double y0      = lnGDP`start'
    gen double g_GDP   = (lnGDP`end' - lnGDP`start') / `T'
    gen double g_light = (light`end' - light`start') / `T'
    gen double g_dark  = (dark`end'  - dark`start')  / `T'
    gen double g_NTL   = (lnNTL`end' - lnNTL`start') / `T'
    gen double ldens0  = lnLdens`start'
    gen double ndens0  = lnNdens`start'
    foreach c of global CTRL {
        gen double `c' = `c'`start'
    }
    sort districtID
end



**=====================================================
** 4. Data
**=====================================================
use "../data/java118_NEW.dta", clear
keep districtID district province provinceID year ln_GDP2pw10000 ln_NTLpw10000 GDP2 NTL lf area_km2 $CTRL
keep if year >= $Y0
assert _N == 118 * $NY
rename (ln_GDP2pw10000 ln_NTLpw10000) (lnGDP lnNTL)
recast double lnGDP lnNTL
gen double lnLdens = ln(lf / area_km2)     // labour force per km2 (no lights)
gen double lnNdens = ln(NTL / area_km2)    // lights per km2
* instrument for the initial lit density: its mean over the two following years
bysort districtID: egen double ndensIV = mean(cond(inrange(year, $Y0 + 1, $Y0 + 2), lnNdens, .))
gen byte city = mod(districtID, 100) >= 71  // kota (BPS codes 71-79)
* initial log labour density, centred on the district mean (for the density-dependent elasticity)
bysort districtID (year): gen double ld0c = lnLdens[1]
quietly summarize ld0c if year == $Y0
replace ld0c = ld0c - r(mean)
merge m:1 districtID using "../data/java118_centroids.dta", assert(match) nogen
quietly count if city & year == $Y0
assert r(N) == 34
sort districtID year
tempfile panel
save `panel'

* (1) pooled b (baseline, as in light_dark_decomposition.do)
reg lnGDP lnNTL i.year, vce(cluster districtID)
global bP    = _b[lnNTL]
global bP_se = _se[lnNTL]
* (2) within b: district and year fixed effects, annual panel
reghdfe lnGDP lnNTL, absorb(districtID year) vce(cluster districtID)
global bW    = _b[lnNTL]
global bW_se = _se[lnNTL]
* (3) long-difference b: growth of log GDP per worker on growth of log NTL per worker, Y0 -> Y1
mkcs, b($bP) start($Y0) end($Y1)
gen double dy = lnGDP$Y1 - lnGDP$Y0
gen double dn = lnNTL$Y1 - lnNTL$Y0
reg dy dn, vce(robust)
global bL    = _b[dn]
global bL_se = _se[dn]
* (4) elasticity varying with initial labour density: b_i = b + slope x (d_i - mean d)
use `panel', clear
reg lnGDP c.lnNTL##c.ld0c i.year, vce(cluster districtID)
global bD     = _b[lnNTL]
global bD_se  = _se[lnNTL]
global bDs    = _b[c.lnNTL#c.ld0c]
global bDs_se = _se[c.lnNTL#c.ld0c]
global bDc    = _b[ld0c]
foreach k in P W L {
    global b`k's = 0
    global b`k'c = 0
}
di "b: pooled " %6.3f $bP " (" %5.3f $bP_se ")  within " %6.3f $bW " (" %5.3f $bW_se ")  long difference " %6.3f $bL " (" %5.3f $bL_se ")"



**=====================================================
** 5. A. Elasticity (D1)
**=====================================================
foreach k in P W L D {
    use `panel', clear
    mkcs, b(${b`k'}) slope(${b`k's}) dcoef(${b`k'c}) start($Y0) end($Y1)
    foreach f in 0 1 {
        local FE ""
        if `f' == 1 local FE "i.provinceID"
        foreach v in GDP light dark {
            quietly reg g_`v' y0 `FE', vce(robust)
            global A`k'_b_`v'_`f'  = _b[y0]
            global A`k'_se_`v'_`f' = _se[y0]
        }
        assert abs(${A`k'_b_GDP_`f'} - ${A`k'_b_light_`f'} - ${A`k'_b_dark_`f'}) < 1e-8
    }
    foreach v in light dark {
        quietly summarize `v'$Y0
        local v0 = r(Var)
        quietly summarize `v'$Y1
        global A`k'_pv_`v' = 100 * (r(Var) / `v0' - 1)
    }
    di "b`k' = " %6.3f ${b`k'} ":  beta light " %7.4f ${A`k'_b_light_0} " (" %6.4f ${A`k'_se_light_0} ")  dark " %7.4f ${A`k'_b_dark_0} " (" %6.4f ${A`k'_se_dark_0} ")" ///
       "  | FE: light " %7.4f ${A`k'_b_light_1} "  dark " %7.4f ${A`k'_b_dark_1} "  | dVar light " %5.1f ${A`k'_pv_light} "%  dark " %5.1f ${A`k'_pv_dark} "%"
}



**=====================================================
** 6. B-C. Density, cities and metropolitan areas (D2, D5, D7, D9)
**=====================================================
use `panel', clear
mkcs, b($bP) start($Y0) end($Y1)
tempfile cs
save `cs'

* rows: 0 baseline, 1 labour density, 2 lit density, 3 lit density (IV), 4 city dummy, 5 regencies, 6 cities
forvalues r = 0/6 {
    use `cs', clear
    local X ""
    local cond ""
    if `r' == 1 local X "ldens0"
    if `r' == 2 local X "ndens0"
    if `r' == 4 local X "city"
    if `r' == 5 local cond "if !city"
    if `r' == 6 local cond "if city"
    foreach v in GDP light dark {
        if `r' == 3 {
            quietly ivregress 2sls g_`v' y0 (ndens0 = ldens0 ndensIV), vce(robust)
            local X "ndens0"
        }
        else {
            quietly reg g_`v' y0 `X' `cond', vce(robust)
        }
        global B`r'_b_`v'  = _b[y0]
        global B`r'_se_`v' = _se[y0]
        global B`r'_N      = e(N)
        if "`X'" != "" {
            global B`r'_cb_`v'  = _b[`X']
            global B`r'_cse_`v' = _se[`X']
        }
        else {
            global B`r'_cb_`v'  = .
            global B`r'_cse_`v' = .
        }
    }
    assert abs(${B`r'_b_GDP} - ${B`r'_b_light} - ${B`r'_b_dark}) < 1e-8
}
* first stage of the IV row
use `cs', clear
reg ndens0 y0 ldens0 ndensIV, vce(robust)
test ldens0 ndensIV
global B3_F = r(F)
corr y0 ldens0 ndens0
matrix C = r(C)
global corr_y0_ldens = C[2, 1]
global corr_y0_ndens = C[3, 1]
* omitted-variable decomposition of the baseline beta: beta = beta|density + tau x mu_d, where tau is
* the density coefficient and mu_d the slope of initial density on initial log GDP per worker
foreach d in ldens0 ndens0 {
    quietly reg `d' y0
    global lam_`d' = _b[y0]
}
foreach v in light dark {
    global ovbL_`v' = 100 * ${B1_cb_`v'} * $lam_ldens0 / ${B0_b_`v'}
    global ovbN_`v' = 100 * ${B2_cb_`v'} * $lam_ndens0 / ${B0_b_`v'}
    di "`v': share of baseline beta due to labour density " %5.1f ${ovbL_`v'} "%, to lit density " %5.1f ${ovbN_`v'} "%"
}
di "lambda (slope on y0): labour density " %6.3f $lam_ldens0 ", lit density " %6.3f $lam_ndens0

* Row 7: metropolitan areas merged (government-designated metropolitan regions; partial members left out):
*   Jabodetabek (Perpres 60/2020): DKI Jakarta (incl. Kepulauan Seribu), Kab./Kota Bogor, Kota Depok,
*       Kab./Kota Bekasi, Kab./Kota Tangerang, Kota Tangerang Selatan;
*   Bandung Raya (Cekungan Bandung, Perpres 45/2018): Kab. Bandung, Kab. Bandung Barat, Kota Bandung,
*       Kota Cimahi (Sumedang, only partly in the region, left out);
*   Kedungsepur (Perpres 79/2019): Kendal, Demak, Kab. Semarang, Kota Salatiga, Kota Semarang, Grobogan;
*   Gerbangkertosusila (Perpres 80/2019): Gresik, Bangkalan, Kab./Kota Mojokerto, Kota Surabaya,
*       Sidoarjo, Lamongan;
*   Yogyakarta urban area (Kartamantul): Kota Yogyakarta, Sleman, Bantul.
use "../data/java118_NEW.dta", clear
keep districtID provinceID year GDP2 NTL lf
keep if year >= $Y0
gen long unit = districtID
replace unit = 1 if inlist(floor(districtID / 100), 31) | inlist(districtID, 3201, 3271, 3276, 3216, 3275, 3603, 3671, 3674)
replace unit = 2 if inlist(districtID, 3204, 3217, 3273, 3277)
replace unit = 3 if inlist(districtID, 3324, 3321, 3322, 3373, 3374, 3315)
replace unit = 4 if inlist(districtID, 3525, 3526, 3516, 3576, 3578, 3515, 3524)
replace unit = 5 if inlist(districtID, 3471, 3404, 3402)
quietly count if unit <= 5 & year == $Y0
global nmetro = r(N)
* province of the core city
gen int core = inlist(districtID, 3173, 3273, 3374, 3578, 3471)
bysort unit: egen int pcore = max(cond(core, provinceID, .))
replace provinceID = pcore if unit <= 5
collapse (sum) GDP2 NTL lf (first) provinceID, by(unit year)
quietly count if year == $Y0
global nunits = r(N)
gen double lnGDP = ln(GDP2 / lf)
gen double lnNTL = ln(NTL / lf)
rename unit districtID
reg lnGDP lnNTL i.year, vce(cluster districtID)
global B7_bsplit = _b[lnNTL]
foreach v in city lon lat ndensIV ld0c lnLdens lnNdens $CTRL {
    gen double `v' = .
}
mkcs, b($B7_bsplit) start($Y0) end($Y1)
foreach v in GDP light dark {
    quietly reg g_`v' y0, vce(robust)
    global B7_b_`v'   = _b[y0]
    global B7_se_`v'  = _se[y0]
    global B7_N       = e(N)
    global B7_cb_`v'  = .
    global B7_cse_`v' = .
}
assert abs($B7_b_GDP - $B7_b_light - $B7_b_dark) < 1e-8
di "Metropolitan areas: $nmetro districts merged into 5 units; $nunits units; b = " %6.3f $B7_bsplit

forvalues r = 0/7 {
    di "B`r': N ${B`r'_N}  GDP " %7.4f ${B`r'_b_GDP} " (" %6.4f ${B`r'_se_GDP} ")  light " %7.4f ${B`r'_b_light} " (" %6.4f ${B`r'_se_light} ")  dark " %7.4f ${B`r'_b_dark} " (" %6.4f ${B`r'_se_dark} ")" ///
       "  control: light " %7.4f ${B`r'_cb_light} " dark " %7.4f ${B`r'_cb_dark}
}



**=====================================================
** 7. D. Endpoint grid (D3)
**=====================================================
forvalues s = $Y0/`=$Y1 - 3' {
    forvalues e = `=`s' + 3'/$Y1 {
        use `panel', clear
        mkcs, b($bP) start(`s') end(`e')
        foreach v in GDP light dark {
            quietly reg g_`v' y0, vce(robust)
            global G`s'_`e'_b_`v'  = _b[y0]
            global G`s'_`e'_se_`v' = _se[y0]
        }
        di "Window `s'-`e': GDP " %7.4f ${G`s'_`e'_b_GDP} "  light " %7.4f ${G`s'_`e'_b_light} " (" %6.4f ${G`s'_`e'_se_light} ")  dark " %7.4f ${G`s'_`e'_b_dark} " (" %6.4f ${G`s'_`e'_se_dark} ")"
    }
}



**=====================================================
** 8. E. Sigma under noise (D6)
**=====================================================
use `panel', clear
gen double light = $bP * lnNTL
gen double dark  = lnGDP - light
rename lnGDP GDP
keep districtID year GDP light dark
* (a) single years and (b) three-year averages
foreach v in GDP light dark {
    quietly summarize `v' if year == $Y0
    global S_a0_`v' = r(Var)
    quietly summarize `v' if year == $Y1
    global S_a1_`v' = r(Var)
    bysort districtID: egen double m0_`v' = mean(cond(inrange(year, $Y0, $Y0 + 2), `v', .))
    bysort districtID: egen double m1_`v' = mean(cond(inrange(year, $Y1 - 2, $Y1), `v', .))
    quietly summarize m0_`v' if year == $Y0
    global S_b0_`v' = r(Var)
    quietly summarize m1_`v' if year == $Y0
    global S_b1_`v' = r(Var)
}
* (c) covariance of adjacent years
keep districtID year GDP light dark
reshape wide GDP light dark, i(districtID) j(year)
foreach v in GDP light dark {
    quietly corr `v'$Y0 `v'`=$Y0 + 1', covariance
    global S_c0_`v' = r(cov_12)
    quietly corr `v'`=$Y1 - 1' `v'$Y1, covariance
    global S_c1_`v' = r(cov_12)
}
foreach v in GDP light dark {
    foreach m in a b c {
        global S_`m'p_`v' = 100 * (${S_`m'1_`v'} / ${S_`m'0_`v'} - 1)
    }
    di "`v': single years " %6.3f ${S_a0_`v'} " -> " %6.3f ${S_a1_`v'} " (" %4.0f ${S_ap_`v'} "%)  3-yr avg " %6.3f ${S_b0_`v'} " -> " %6.3f ${S_b1_`v'} ///
       " (" %4.0f ${S_bp_`v'} "%)  adjacent cov " %6.3f ${S_c0_`v'} " -> " %6.3f ${S_c1_`v'} " (" %4.0f ${S_cp_`v'} "%)"
}



* Quantities of the measurement model (Section 3 and Appendix of the manuscript): variance of log NTL
* per worker and its covariance and correlation with log GDP per worker; beta of lights growth; mean
* lights growth
use `panel', clear
foreach t in $Y0 $Y1 {
    quietly corr lnGDP lnNTL if year == `t', covariance
    global M_cov`t' = r(cov_12)
    global M_vn`t'  = r(Var_2)
    global M_vy`t'  = r(Var_1)
    quietly corr lnGDP lnNTL if year == `t'
    global M_r`t' = r(rho)
    di "`t': Var(ln y) " %6.3f ${M_vy`t'} "  Var(ln n) " %6.3f ${M_vn`t'} "  Cov(ln y, ln n) " %6.3f ${M_cov`t'} "  corr " %5.3f ${M_r`t'}
}
use `cs', clear
quietly reg g_NTL y0, vce(robust)
di "beta of lights growth (per worker) " %7.4f _b[y0] " (" %6.4f _se[y0] ")"
quietly summarize g_NTL
di "mean growth of log NTL per worker " %6.4f r(mean)
di "Var(dark) change = dVar(ln y) + b^2 dVar(ln n) - 2b dCov: " %6.3f (${M_vy$Y1} - ${M_vy$Y0}) " + " %6.3f ($bP^2 * (${M_vn$Y1} - ${M_vn$Y0})) " + " %6.3f (-2 * $bP * (${M_cov$Y1} - ${M_cov$Y0}))



**=====================================================
** 9. F. Inference (D8)
**=====================================================
use `cs', clear
foreach v in GDP light dark {
    quietly reg g_`v' y0, vce(robust)
    global F_b_`v'  = _b[y0]
    global F_hc_`v' = _se[y0]
    foreach d in 50 100 200 {
        quietly acreg g_`v' y0, spatial latitude(lat) longitude(lon) dist(`d') bartlett
        global F_c`d'_`v' = _se[y0]
    }
}
* two-step district bootstrap: resample districts, re-estimate b (pooled, year effects), rebuild the
* cross-section and re-estimate beta
capture program drop twostep
program define twostep, rclass
    preserve   // bootstrap runs this on the full sample first; leave the data unchanged
    quietly reg lnGDP lnNTL i.year
    local b = _b[lnNTL]
    keep if inlist(year, $Y0, $Y1)
    bysort newid (year): gen double y0 = lnGDP[1]
    by newid: gen double gy = (lnGDP[2] - lnGDP[1]) / $T
    by newid: gen double gn = (lnNTL[2] - lnNTL[1]) / $T
    by newid: keep if _n == 1
    gen double gl = `b' * gn
    gen double gd = gy - gl
    quietly reg gy y0
    local bg = _b[y0]
    quietly reg gl y0
    local bl = _b[y0]
    quietly reg gd y0
    local bd = _b[y0]
    restore
    return scalar bg = `bg'
    return scalar bl = `bl'
    return scalar bd = `bd'
    return scalar b  = `b'
end
use `panel', clear
xtset, clear   // the resampled districts repeat; bootstrap refuses a panel declaration
bootstrap bg = r(bg) bl = r(bl) bd = r(bd) b = r(b), reps(499) cluster(districtID) idcluster(newid) seed(20261204) nodots: twostep
estat bootstrap, percentile
matrix CI = e(ci_percentile)
* columns of e(b) and CI: bg bl bd b
local k = 0
foreach v in GDP light dark {
    local ++k
    global F_lo_`v' = CI[1, `k']
    global F_hi_`v' = CI[2, `k']
}
global F_bs_GDP   = _se[bg]
global F_bs_light = _se[bl]
global F_bs_dark  = _se[bd]
global F_bs_b     = _se[b]
foreach v in GDP light dark {
    di "`v': beta " %7.4f ${F_b_`v'} "  HC1 " %6.4f ${F_hc_`v'} "  Conley 50/100/200 " %6.4f ${F_c50_`v'} " " %6.4f ${F_c100_`v'} " " %6.4f ${F_c200_`v'} ///
       "  bootstrap " %6.4f ${F_bs_`v'} " [" %7.4f ${F_lo_`v'} ", " %7.4f ${F_hi_`v'} "]"
}



**=====================================================
** 10. G. Spatial weights and specification (C1, C3, C4)
**=====================================================
use `cs', clear
sort districtID
xtset, clear
spset districtID
local Wfile1 "WtpQueen"
local Wfile2 "W_queen_borders"
local Wfile3 "W_knn6"
forvalues w = 1/3 {
    preserve
    use "../data/`Wfile`w''.dta", clear
    mata: Wm = st_data(., .)
    restore
    mata: id = st_data(., "districtID")
    spmatrix spfrommata W`w' = Wm id, normalize(row) replace
}
quietly tab provinceID, gen(pv)
drop pv1
* models: (w, m) for W = 1-3 and m = 1 (unconditional), 2 (province FE); and (1, 3): province FE with
* the province dummies also spatially lagged
foreach wm in 1_1 1_2 2_1 2_2 3_1 3_2 1_3 {
    local w = substr("`wm'", 1, 1)
    local m = substr("`wm'", 3, 1)
    local FE ""
    local WX "y0"
    local df = 2
    if `m' >= 2 local FE "pv*"
    if `m' == 3 {
        local WX "y0 pv*"
        local df = 2 + 5
    }
    foreach v in GDP light dark {
        quietly reg g_`v' y0 `FE'
        local llo = e(ll)
        quietly spregress g_`v' y0 `FE', ml dvarlag(W`w') ivarlag(W`w': `WX') vce(robust)
        global H`wm'_rho_`v'   = _b[W`w':g_`v']
        global H`wm'_serho_`v' = _se[W`w':g_`v']
        global H`wm'_lrp_`v'   = chi2tail(`df', 2 * (e(ll) - `llo'))
        quietly estat impact y0
        global H`wm'_b_`v'  = r(b_total)[1, 1]
        global H`wm'_se_`v' = sqrt(r(V_total)[1, 1])
        di "W`w' model `m' `v': total " %7.4f ${H`wm'_b_`v'} " (" %6.4f ${H`wm'_se_`v'} ")  rho " %6.3f ${H`wm'_rho_`v'} " (" %5.3f ${H`wm'_serho_`v'} ")  LR p " %5.3f ${H`wm'_lrp_`v'}
    }
}



**=====================================================
** 11. LaTeX tables
**=====================================================
local Sc "S[table-format=-1.3, table-space-text-post=\sym{***}]"
local bP = string($bP, "%5.3f")

* --- A. Elasticity
local bDs  = string($bDs, "%5.3f")
local bDse = string($bDs_se, "%5.3f")
tempname fh
file open `fh' using "../results/tabs/ld_ext_elasticity.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l S[table-format=1.3] *{4}{`Sc'} *{2}{S[table-format=-2.0]}}" _n "\toprule" _n
file write `fh' " & & \multicolumn{2}{c}{Across Java} & \multicolumn{2}{c}{Province FE} & \multicolumn{2}{c}{\(\Delta\) variance (\%)} \\" _n
file write `fh' "\cmidrule(lr){3-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}" _n
file write `fh' "Elasticity & {\(b\)} & {Light} & {Dark} & {Light} & {Dark} & {Light} & {Dark} \\" _n "\midrule" _n
local labP "(1) Pooled levels (baseline)"
local labW "(2) Within districts"
local labL "(3) Long difference"
local labD "(4) Varies with density"
foreach k in P W L D {
    local rowb  = "`lab`k'' & " + string(${b`k'}, "%5.3f")
    local rowse = " & (" + string(${b`k'_se}, "%5.3f") + ")"
    foreach f in 0 1 {
        foreach v in light dark {
            fmtcell ${A`k'_b_`v'_`f'} ${A`k'_se_`v'_`f'}
            local rowb  "`rowb' & `r(b)'"
            local rowse "`rowse' & `r(se)'"
        }
    }
    foreach v in light dark {
        local rowb  = "`rowb' & " + string(round(${A`k'_pv_`v'}), "%4.0f")
        local rowse "`rowse' & {}"
    }
    file write `fh' "`rowb' \\" _n "`rowse' \\" _n
}
fmtcell ${AP_b_GDP_0} ${AP_se_GDP_0}
local gdp0 "`r(b)' `r(se)'"
local gdp0 : subinstr local gdp0 "-" "\(-\)", all
fmtcell ${AP_b_GDP_1} ${AP_se_GDP_1}
local gdp1 "`r(b)' `r(se)'"
local gdp1 : subinstr local gdp1 "-" "\(-\)", all
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The table reports the convergence coefficient \(\beta\) on log GDP per worker in $Y0 for the average annual growth over $Y0--$Y1 of light GDP \(= b \times\) log NTL per worker and of dark GDP \(=\) log GDP per worker \(-\) light GDP. Each row uses a different estimate of the elasticity \(b\). (1) Pooled OLS of log GDP per worker on log NTL per worker with year effects, $Y0--$Y1 (Table~\ref{tab:ld_elasticity}). (2) The same regression with district and year fixed effects. (3) The $Y0--$Y1 change in log GDP per worker on the change in log NTL per worker. (4) As (1), with an interaction of log NTL per worker and the centred log labour force per km\(^2\) of the district in $Y0, so that \(b_i = b + b_1 (d_i - \bar{d})\), with \(b_1 = `bDs'\) (`bDse'). In (4), light GDP \(= b_i \times\) log NTL per worker plus the fitted density term, and the table shows \(b\) at the mean density. Standard errors of \(b\) are clustered by district in (1), (2) and (4) and robust in (3). Standard errors shown as 0.000 are below 0.0005. \(\beta_{\text{GDP}}\) does not depend on \(b\): it is `gdp0' across Java and `gdp1' with province fixed effects. \(\Delta\) variance is the percentage change in the cross-district variance from $Y0 to $Y1. The sample has 118 districts, and heteroskedasticity-robust standard errors are in parentheses. \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- B-C. Density, cities and metropolitan areas
file open `fh' using "../results/tabs/ld_ext_density.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l *{5}{`Sc'} S[table-format=3.0]}" _n "\toprule" _n
file write `fh' " & \multicolumn{3}{c}{\(\beta\) on initial log GDP per worker} & \multicolumn{2}{c}{Control} & \\" _n
file write `fh' "\cmidrule(lr){2-4}\cmidrule(lr){5-6}" _n
file write `fh' " & {GDP} & {Light} & {Dark} & {Light} & {Dark} & {\(N\)} \\" _n "\midrule" _n
local lab0 "(0) Baseline"
local lab1 "(1) + Labour density"
local lab2 "(2) + Lit density"
local lab3 "(3) + Lit density (IV)"
local lab4 "(4) + City dummy"
local lab5 "(5) Regencies only"
local lab6 "(6) Cities only"
local lab7 "(7) Metropolitan areas merged"
forvalues r = 0/7 {
    local rowb  "`lab`r''"
    local rowse ""
    foreach v in GDP light dark {
        fmtcell ${B`r'_b_`v'} ${B`r'_se_`v'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
    }
    foreach v in light dark {
        fmtcell ${B`r'_cb_`v'} ${B`r'_cse_`v'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
    }
    file write `fh' "`rowb' & ${B`r'_N} \\" _n "`rowse' & {} \\" _n
    if inlist(`r', 0, 4, 6) file write `fh' "\addlinespace" _n
}
local F3 = string($B3_F, "%9.0fc")
local ovbL = string(round($ovbL_light), "%3.0f")
local ovbN = string(round($ovbN_light), "%3.0f")
local b7 = string($B7_bsplit, "%5.3f")
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The table reports regressions of the average annual growth over $Y0--$Y1 of log GDP per worker (GDP), light GDP and dark GDP on log GDP per worker in $Y0. In rows 0--6, light GDP \(= b \times\) log NTL per worker, with \(b = `bP'\). The Control columns report the coefficient of the control in the light and dark regressions. (1) Log labour force per km\(^2\) in $Y0. (2) Log NTL per km\(^2\) in $Y0. (3) As (2), with the lit density instrumented by the labour density and the mean lit density of `=$Y0 + 1' and `=$Y0 + 2' (2SLS; first-stage \(F = `F3'\)). (4) A dummy for the 34 cities (kota). (5)--(6) The 84 regencies and the 34 cities, separately. (7) The $nmetro districts of five metropolitan areas (Jabodetabek, Bandung Raya, Kedungsepur, Gerbangkertosusila and Yogyakarta), each merged into one unit; GDP, lights and labour force are summed, and \(b = `b7'\) is re-estimated on the merged panel. Initial density accounts for `ovbL' percent (labour) and `ovbN' percent (lit) of the baseline \(\beta\) of light GDP. This share is \(\tau \mu_d / \beta\), where \(\tau\) is the density coefficient and \(\mu_d\) is the slope of initial density on initial log GDP per worker. Area is measured from the district polygons (Ciamis with Pangandaran). Heteroskedasticity-robust standard errors are in parentheses. \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- D. Endpoint grid
local ncol = 3
file open `fh' using "../results/tabs/ld_ext_grid.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
local ends ""
forvalues e = `=$Y0 + 3'/$Y1 {
    local ends "`ends' & {`e'}"
}
local ne = $Y1 - $Y0 - 2
file write `fh' "\begin{tabular}{l *{`ne'}{`Sc'}}" _n "\toprule" _n " & \multicolumn{`ne'}{c}{End year} \\" _n "\cmidrule(lr){2-`=`ne' + 1'}" _n "Start year `ends' \\" _n "\midrule" _n
foreach v in light dark {
    local P = cond("`v'" == "light", "A. Light GDP", "B. Dark GDP")
    file write `fh' "\multicolumn{`=`ne' + 1'}{l}{\textit{`P'}} \\" _n
    forvalues s = $Y0/`=$Y1 - 3' {
        local rowb  "`s'"
        local rowse ""
        forvalues e = `=$Y0 + 3'/$Y1 {
            if `e' - `s' >= 3 {
                fmtcell ${G`s'_`e'_b_`v'} ${G`s'_`e'_se_`v'}
                local rowb  "`rowb' & `r(b)'"
                local rowse "`rowse' & `r(se)'"
            }
            else {
                local rowb  "`rowb' & {}"
                local rowse "`rowse' & {}"
            }
        }
        file write `fh' "`rowb' \\" _n "`rowse' \\" _n
    }
    if "`v'" == "light" file write `fh' "\addlinespace" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The table reports the convergence coefficient \(\beta\) for the average annual growth of light GDP (A) and dark GDP (B) between the start and the end year, on log GDP per worker in the start year. It covers every window of at least three years. Light GDP \(= b \times\) log NTL per worker, with \(b = `bP'\). The sample has 118 districts, and heteroskedasticity-robust standard errors are in parentheses. \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- E. Sigma under noise
file open `fh' using "../results/tabs/ld_ext_sigma.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l *{3}{S[table-format=1.3] S[table-format=1.3] S[table-format=-2.0]}}" _n "\toprule" _n
file write `fh' " & \multicolumn{3}{c}{(a) Single years} & \multicolumn{3}{c}{(b) Three-year averages} & \multicolumn{3}{c}{(c) Adjacent-year covariance} \\" _n
file write `fh' "\cmidrule(lr){2-4}\cmidrule(lr){5-7}\cmidrule(lr){8-10}" _n
file write `fh' " & {$Y0} & {$Y1} & {\(\Delta\)\%} & {`=$Y0'--`=mod($Y0 + 2, 100)'} & {`=$Y1 - 2'--`=mod($Y1, 100)'} & {\(\Delta\)\%} & {`=$Y0'--`=mod($Y0 + 1, 100)'} & {`=$Y1 - 1'--`=mod($Y1, 100)'} & {\(\Delta\)\%} \\" _n "\midrule" _n
foreach v in GDP light dark {
    local lab = cond("`v'" == "GDP", "Log GDP per worker", cond("`v'" == "light", "Light GDP", "Dark GDP"))
    local row "`lab'"
    foreach m in a b c {
        local row = "`row' & " + string(${S_`m'0_`v'}, "%5.3f") + " & " + string(${S_`m'1_`v'}, "%5.3f") + " & " + string(round(${S_`m'p_`v'}), "%4.0f")
    }
    file write `fh' "`row' \\" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The table reports the cross-district variance of log GDP per worker and of its light and dark components (\(b = `bP'\)) at the start and the end of the period. (a) Single years. (b) District means over the first three and the last three years. (c) The covariance between the values of two adjacent years. If the measurement noise is independent across years, this covariance estimates the variance of the persistent part. 118 districts." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- F. Inference
file open `fh' using "../results/tabs/ld_ext_inference.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l S[table-format=-1.4, group-digits=integer] *{5}{S[table-format=1.4, group-digits=integer]} c}" _n "\toprule" _n
file write `fh' " & & & \multicolumn{3}{c}{Conley} & \multicolumn{2}{c}{Two-step bootstrap} \\" _n "\cmidrule(lr){4-6}\cmidrule(lr){7-8}" _n
file write `fh' " & {\(\beta\)} & {HC1} & {50 km} & {100 km} & {200 km} & {SE} & {95\% CI} \\" _n "\midrule" _n
foreach v in GDP light dark {
    local lab = cond("`v'" == "GDP", "GDP", cond("`v'" == "light", "Light GDP", "Dark GDP"))
    local row = "`lab' & " + string(${F_b_`v'}, "%7.4f") + " & " + string(${F_hc_`v'}, "%6.4f")
    foreach d in 50 100 200 {
        local row = "`row' & " + string(${F_c`d'_`v'}, "%6.4f")
    }
    local ci = "[" + string(${F_lo_`v'}, "%7.4f") + ", " + string(${F_hi_`v'}, "%7.4f") + "]"
    local ci : subinstr local ci " " "", all
    local ci : subinstr local ci "," ", ", all
    local ci : subinstr local ci "-" "\(-\)", all
    local row = "`row' & " + string(${F_bs_`v'}, "%6.4f") + " & `ci'"
    file write `fh' "`row' \\" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The table reports the convergence coefficient \(\beta\) on log GDP per worker in $Y0 for the average annual growth over $Y0--$Y1 of log GDP per worker and of its light and dark components (\(b = `bP'\)). It shows five standard errors. The first is heteroskedasticity-robust (HC1). The next three are Conley spatial HAC standard errors with a Bartlett kernel and cut-offs of 50, 100 and 200 km between district centroids. The last comes from a two-step bootstrap (499 draws of districts with replacement) that re-estimates \(b\) in each draw, and the final column gives its percentile 95 percent confidence interval. With six provinces, clustering by province is not feasible. 118 districts." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- G. Spatial weights
file open `fh' using "../results/tabs/ld_ext_spatial.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l *{6}{`Sc'}}" _n "\toprule" _n
file write `fh' " & \multicolumn{3}{c}{\(\beta\) (total effect)} & \multicolumn{3}{c}{\(\rho\)} \\" _n "\cmidrule(lr){2-4}\cmidrule(lr){5-7}" _n
file write `fh' " & {GDP} & {Light} & {Dark} & {GDP} & {Light} & {Dark} \\" _n "\midrule" _n
local gW1 "A. Queen, Thiessen polygons (baseline)"
local gW2 "B. Queen, district borders"
local gW3 "C. Six nearest neighbours"
local lm1 "(1) Unconditional"
local lm2 "(2) Province FE"
local lm3 "(2) Province FE, lagged"
foreach wm in 1_1 1_2 1_3 2_1 2_2 3_1 3_2 {
    local w = substr("`wm'", 1, 1)
    local m = substr("`wm'", 3, 1)
    if `m' == 1 {
        if `w' > 1 file write `fh' "\addlinespace" _n
        file write `fh' "\multicolumn{7}{l}{\textit{`gW`w''}} \\" _n
    }
    local rowb  "`lm`m''"
    local rowse ""
    local rowlr "\quad LR test, \(p\) & {} & {} & {}"
    foreach v in GDP light dark {
        fmtcell ${H`wm'_b_`v'} ${H`wm'_se_`v'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
    }
    foreach v in GDP light dark {
        fmtcell ${H`wm'_rho_`v'} ${H`wm'_serho_`v'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
        local rowlr = "`rowlr' & {[" + string(${H`wm'_lrp_`v'}, "%4.3f") + "]}"
    }
    file write `fh' "`rowb' \\" _n "`rowse' \\" _n "`rowlr' \\" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The table reports spatial Durbin models of the average annual growth over $Y0--$Y1 of log GDP per worker and of its light and dark components (\(b = `bP'\)) on log GDP per worker in $Y0. The models are estimated by maximum likelihood with robust standard errors and include spatial lags of growth and of initial log GDP per worker. In the Province FE rows, the province dummies enter without spatial lags, as in Table~\ref{tab:ld_sdm}. The exception is the row \textit{lagged}, where the dummies are also spatially lagged. \(\beta\) is the total (direct + indirect) effect. The LR test is a likelihood-ratio test of the SDM against OLS with the same regressors (\(\chi^{2}\) with 2 degrees of freedom, or 7 when the province dummies are lagged). The row-standardized \(W\) is: A, queen contiguity of Thiessen polygons around the district centroids; B, queen contiguity of the district polygons (Ciamis with Pangandaran, and Kepulauan Seribu linked to its nearest district); C, the six nearest district centroids. 118 districts. \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'



** 99. Close log file
log close

**====================END==============================
