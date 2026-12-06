capture cls
**=====================================================
** Program Name: Light and dark GDP -- panel estimates of the beta decomposition (appendix)
** Date: 2026-12-04
** --------------------------------------------------------------------------------------------
** Approach:
**   Two three-year windows, P0 -> P1 and P1 -> P2 (2014 -> 2017 -> 2020, T = 3, N = 236; set in
**   sample_settings.do). Growth of x = ln y, light,
**   dark over each window on ln y at the start of the window, Solow controls at the start of the window.
**   Splits: pooled b (ln y_it = a_t + b ln n_it + u_it, all years, as in light_dark_decomposition.do)
**   and a within-district b, estimated on the P0, P1 and P2 levels with district and year FE.
**   (1)-(2) District and window fixed effects; (1) pooled b, (2) within b.
**   (3)-(4) Anderson-Hsiao: with two windows, the fixed-effects model is equivalent to first
**           differences, d g = beta d y0 + d X gamma + c, where d y0 = ln y_P1 - ln y_P0 is
**           correlated with the first-window error (Nickell bias). d y0 is instrumented with
**           ln y_P0 (2SLS); (3) pooled b, (4) within b.
**   (5)-(6) Spatial Durbin panel model (xsmle, ML) with district and window fixed effects (direct
**           demeaning), W = Queen contiguity of Thiessen polygons; beta = total effect of ln y at the
**           start of the window; (5) pooled b, (6) within b. The Lee-Yu transformation is reported in
**           the note.
**   In rows (1)-(4) the three regressions share the same regressors and fixed effects, so
**   beta_GDP = beta_light + beta_dark exactly; in the spatial rows they need not add up.
**   Speeds of convergence are printed in the log only (not informative with T = 3).
**   The cross-sectional robustness checks are in light_dark_checks.do.
**
** Inputs/Ouputs:
* Data files used: ../data/java118_NEW.dta
*                  ../data/java118_light_dark.dta (only to check that b matches light_dark_decomposition.do)
*                  ../data/WtpQueen.dta (rows/columns ordered by districtID)
* Tables created:  ../results/tabs/ld_panel.tex
**=====================================================

** 0. Working directory
* Run this file from its own folder (code90-light_dark_decomposition), or via run_all.do at the repo root.
* All paths below are relative to this folder.

** 1. Setup
clear all
macro drop _all
capture log close
set more off
version 18   // same Stata version as the other code90 scripts

** 2. Open log file
log using "light_dark_panel.txt", text replace

global CTRL ln_invSh ln_tert ln_ngr
run sample_settings.do   // sample period: $Y0, $Y1; panel windows $P0, $P1, $P2 (T = $TP)



**=====================================================
** 3. Helper programs (as in light_dark_decomposition.do)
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

* Convergence speed and half-life with delta-method standard errors
* (a negative speed means divergence; the half-life is then not defined). Uses the global T.
capture program drop speedhl
program define speedhl, rclass
    args b se
    local T = $T
    local onebt = 1 + `b' * `T'
    local lam   = .
    local selam = .
    local hl    = .
    local sehl  = .
    if `onebt' > 0 {
        local lam   = -ln(`onebt') / `T'
        local selam = `se' / `onebt'
        if `lam' > 0 {
            local hl   = ln(2) / `lam'
            local sehl = ln(2) / (`lam'^2) * `selam'
        }
    }
    return scalar lam   = `lam'
    return scalar selam = `selam'
    return scalar hl    = `hl'
    return scalar sehl  = `sehl'
end

* Formatted coefficient with stars, and its standard error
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
    return local b  = string(`b', "%7.3f") + "`st'"
    return local se = "(" + string(`se', "%7.3f") + ")"
end




**=====================================================
** 4. Data and the pooled elasticity (main split)
**=====================================================
use "../data/java118_NEW.dta", clear
keep districtID district province provinceID year ln_GDP2pw10000 ln_NTLpw10000 GDP2 lf $CTRL
keep if year >= $Y0
assert _N == 118 * $NY
rename (ln_GDP2pw10000 ln_NTLpw10000) (lnGDP lnNTL)
gen double lnGDPtot = ln(GDP2)
gen double lnLF     = ln(lf)
drop GDP2 lf

reg lnGDP lnNTL i.year, vce(cluster districtID)
global bP = _b[lnNTL]
sort districtID year
tempfile panel
save `panel'
* Check: the same b as in light_dark_decomposition.do (light = b x log NTL per worker)
use "../data/java118_light_dark.dta", clear
gen double bchk = light / lnNTL if abs(lnNTL) > 0.1
summarize bchk, meanonly
assert abs(r(mean) - $bP) < 1e-6
use `panel', clear



**=====================================================
** 5. Two three-year windows (P0-P1, P1-P2), district + window FE + Solow controls
**=====================================================
global T = $TP
use `panel', clear
keep if inlist(year, $P0, $P1, $P2)
assert _N == 354

* Within-district elasticity on the three levels used by the windows
reghdfe lnGDP lnNTL, absorb(districtID year) vce(cluster districtID)
global bW    = _b[lnNTL]
global bW_se = _se[lnNTL]
global bW_r2 = e(r2_within)
global bW_N  = e(N)

* Two splits: s = 1 pooled b, s = 2 within b
gen double light1 = $bP * lnNTL
gen double light2 = $bW * lnNTL
gen double dark1  = lnGDP - light1
gen double dark2  = lnGDP - light2

* Growth over each window, attached to the first year of the window
sort districtID year
foreach x in lnGDP light1 light2 dark1 dark2 lnGDPtot lnLF {
    by districtID (year): gen double g_`x' = (`x'[_n+1] - `x') / $T
}

* Diagnostic: correlation between the growth rates of the two windows. A strongly negative
* correlation in the labour force (the denominator of GDP per worker) points to measurement
* error in P1, the year shared by both windows.
foreach x in lnGDP lnGDPtot lnLF {
    by districtID (year): gen double g2_`x' = g_`x'[_n+1] if year == $P0
    corr g_`x' g2_`x' if year == $P0
    global rho_`x' = r(rho)
    drop g2_`x'
}
keep if year < $P2
gen window = cond(year == $P0, 1, 2)
assert _N == 236
gen double y0 = lnGDP
* the controls are already measured at the start of each window (P0 or P1)

forvalues s = 1/2 {
    foreach v in GDP light dark {
        local dep "g_`v'`s'"
        if "`v'" == "GDP" local dep "g_lnGDP"
        reghdfe `dep' y0 $CTRL, absorb(districtID window) vce(cluster districtID)
        global B`s'_b_`v'  = _b[y0]
        global B`s'_se_`v' = _se[y0]
        global B`s'_N      = e(N)
    }
    assert abs(${B`s'_b_GDP} - ${B`s'_b_light} - ${B`s'_b_dark}) < 1e-8
    assert ${B`s'_N} == 236
}

* Spatial Durbin panel model: district and window fixed effects (direct demeaning), spatial lags of
* growth, of the initial level and of the controls; beta = total effect (simulated SEs, clustered)
preserve
use "../data/WtpQueen.dta", clear
capture spmat drop Wsp
spmat dta Wsp _0-_117, norm(row) replace
restore
* xsmle matches the k-th row of W to the k-th smallest panel id: W is ordered by districtID
sort districtID window
xtset districtID window
set seed 20261204
forvalues s = 1/2 {
    local r = `s' + 4
    foreach v in GDP light dark {
        local dep "g_`v'`s'"
        if "`v'" == "GDP" local dep "g_lnGDP"
        xsmle `dep' y0 $CTRL, fe type(both) wmat(Wsp) model(sdm) effects nsim(999) vce(cluster districtID) nolog
        assert "`e(transf_type)'" == "demean"
        global B`r'_b_`v'    = _b[LR_Total:y0]
        global B`r'_se_`v'   = _se[LR_Total:y0]
        global B`r'_rho_`v'  = _b[Spatial:rho]
        global B`r'_srho_`v' = _se[Spatial:rho]
        global B`r'_N        = e(N)
    }
}
* Lee-Yu transformation, pooled b (reported in the note)
foreach v in GDP light dark {
    local dep "g_`v'1"
    if "`v'" == "GDP" local dep "g_lnGDP"
    xsmle `dep' y0 $CTRL, fe type(both, leeyu) wmat(Wsp) model(sdm) effects nsim(999) vce(cluster districtID) nolog
    assert "`e(transf_type)'" == "leeyu"
    global LY_b_`v'  = _b[LR_Total:y0]
    global LY_se_`v' = _se[LR_Total:y0]
}
xtset, clear

* Anderson-Hsiao: first differences across the two windows, d y0 instrumented with ln y_P0
keep districtID window y0 g_lnGDP g_light1 g_light2 g_dark1 g_dark2 $CTRL
reshape wide y0 g_lnGDP g_light1 g_light2 g_dark1 g_dark2 $CTRL, i(districtID) j(window)
assert _N == 118
gen double dy0  = y02 - y01
gen double y012 = y01
local dX ""
foreach c of global CTRL {
    gen double d_`c' = `c'2 - `c'1
    local dX "`dX' d_`c'"
}
foreach x in lnGDP light1 light2 dark1 dark2 {
    gen double dg_`x' = g_`x'2 - g_`x'1
}
* first stage
reg dy0 y012 `dX', vce(robust)
test y012
global AH_F  = r(F)
global AH_fs = _b[y012]
forvalues s = 1/2 {
    local r = `s' + 2
    foreach v in GDP light dark {
        local dep "dg_`v'`s'"
        if "`v'" == "GDP" local dep "dg_lnGDP"
        ivregress 2sls `dep' (dy0 = y012) `dX', vce(robust)
        global B`r'_b_`v'  = _b[dy0]
        global B`r'_se_`v' = _se[dy0]
        global B`r'_N      = e(N)
    }
    assert abs(${B`r'_b_GDP} - ${B`r'_b_light} - ${B`r'_b_dark}) < 1e-8
    assert ${B`r'_N} == 118
}



**=====================================================
** 6. LaTeX table
**=====================================================
tempname fh
file open `fh' using "../results/tabs/ld_panel.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l *{3}{S[table-format=-2.3, table-space-text-post=\sym{***}]}}" _n "\toprule" _n
file write `fh' " & {GDP} & {Light} & {Dark} \\" _n " & {(1)} & {(2)} & {(3)} \\" _n "\midrule" _n

local lP = "Pooled \(b=" + string($bP, "%5.3f") + "\)"
local lW = "Within-district \(b=" + string($bW, "%5.3f") + "\)"
local labB1 "(1) `lP'"
local labB2 "(2) `lW'"
local labB3 "(3) `lP'"
local labB4 "(4) `lW'"
local labB5 "(5) `lP'"
local labB6 "(6) `lW'"
global T = $TP
foreach r in B1 B2 B3 B4 B5 B6 {
    if "`r'" == "B1" file write `fh' "\multicolumn{4}{l}{\textit{A. District and window fixed effects}} \\" _n
    if "`r'" == "B3" file write `fh' "\addlinespace" _n "\multicolumn{4}{l}{\textit{B. Anderson--Hsiao (2SLS in first differences)}} \\" _n
    if "`r'" == "B5" file write `fh' "\addlinespace" _n "\multicolumn{4}{l}{\textit{C. Spatial Durbin model with fixed effects (total effect)}} \\" _n
    local rowb  "`lab`r''"
    local rowse ""
    foreach v in GDP light dark {
        fmtcell ${`r'_b_`v'} ${`r'_se_`v'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
    }
    * no speeds of convergence: with T = 3 they are not informative
    file write `fh' "`rowb' \\" _n "`rowse' \\[2pt]" _n
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
local AHF = string($AH_F, "%6.2f")
local bWtxt = string($bW, "%5.3f") + " (standard error " + string($bW_se, "%5.3f") + ", within \(R^{2}\) " + string($bW_r2, "%5.3f") + ")"
local rho1 = "GDP " + string($B5_rho_GDP, "%4.2f") + ", light " + string($B5_rho_light, "%4.2f") + ", dark " + string($B5_rho_dark, "%4.2f")
local rho2 = "light " + string($B6_rho_light, "%4.2f") + ", dark " + string($B6_rho_dark, "%4.2f")
local ly = "GDP \(" + string($LY_b_GDP, "%6.3f") + "\)" + " (" + string($LY_se_GDP, "%5.3f") + "), light \(" + string($LY_b_light, "%6.3f") + "\) (" + string($LY_se_light, "%5.3f") + "), dark \(" + string($LY_b_dark, "%6.3f") + "\) (" + string($LY_se_dark, "%5.3f") + ")"
file write `fh' "\item \textit{Note}: The panel has two three-year windows, $P0--$P1 and $P1--$P2 (\(T=$TP\)), and 118 districts. The dependent variables are the average annual growth over each window of log GDP per worker (GDP), light GDP (Light) and dark GDP (Dark). The regressor is log GDP per worker at the start of the window, and the Solow controls are also measured at the start of the window. Each cell reports \(\beta\), with its standard error in parentheses. Odd rows split GDP with the pooled elasticity (Table~\ref{tab:ld_elasticity}). Even rows use the elasticity estimated on the $P0, $P1 and $P2 levels with district and year fixed effects, which is `bWtxt'. Panel A uses 236 observations, with standard errors clustered by district. Panel B uses first differences between the windows, and the change in initial log GDP per worker is instrumented with its $P0 level (2SLS, robust standard errors; first-stage \(F = `AHF'\)). In A and B, \(\beta_{\text{GDP}} = \beta_{\text{Light}} + \beta_{\text{Dark}}\). Panel C reports a spatial Durbin model (maximum likelihood, district and window fixed effects by direct demeaning) with spatial lags of growth, the initial level and the controls. Its \(\beta\) is the total effect as reported by xsmle, that is, the mean of 999 simulated draws; the plug-in estimate differs slightly. The simulated standard errors are clustered by district. The estimates of \(\rho\) are as follows: row (5), `rho1'; row (6), `rho2'. Row (5) is also re-estimated with the Lee--Yu transformation, for which xsmle keeps only the district fixed effects: `ly'. \(W\) is the row-standardized queen contiguity of Thiessen polygons. \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'



**=====================================================
** 7. Key numbers for the text
**=====================================================
di "Correlation of growth across the two windows: GDP per worker " %6.3f $rho_lnGDP ", total GDP " %6.3f $rho_lnGDPtot ", labour force " %6.3f $rho_lnLF
di "Pooled b = " %6.3f $bP ";  within b = " %6.3f $bW " (se " %6.3f $bW_se ", within R2 " %5.3f $bW_r2 ", N " $bW_N ")"
di "Lee-Yu, pooled b: GDP " %7.4f $LY_b_GDP " (" %6.4f $LY_se_GDP ")  light " %7.4f $LY_b_light " (" %6.4f $LY_se_light ")  dark " %7.4f $LY_b_dark " (" %6.4f $LY_se_dark ")"
di "Anderson-Hsiao first stage: coefficient on ln y_$P0 " %7.4f $AH_fs ", F = " %7.2f $AH_F
foreach r in B1 B2 B3 B4 B5 B6 {
    global T = $TP
    foreach v in GDP light dark {
        speedhl ${`r'_b_`v'} ${`r'_se_`v'}
        local p = 2 * normal(-abs(${`r'_b_`v'} / ${`r'_se_`v'}))
        di "`r' `v': beta " %7.4f ${`r'_b_`v'} " (se " %6.4f ${`r'_se_`v'} ", p " %5.3f `p' ")  speed " %6.2f 100 * r(lam) "  half-life " %6.1f r(hl)
    }
}



** 99. Close log file
log close

**====================END==============================
