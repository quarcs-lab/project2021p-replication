capture cls
**=====================================================
** Program Name: Light and dark GDP -- decomposing regional convergence across 118 Java districts (Y0-2020)
** Date: 2026-12-04
** --------------------------------------------------------------------------------------------
** Approach:
**   (1) Split. Pooled OLS with year effects:  ln y_it = a_t + b ln n_it + u_it
**       y = GDP per worker (including mining), n = VIIRS nighttime lights (NTL) per worker.
**       light_it = b ln n_it  (the part of GDP predicted by lights)
**       dark_it  = ln y_it - light_it  (the part lights do not see; includes the common year effect a_t)
**   (2) Sigma decomposition, each year:  var(ln y) = var(light) + var(dark) + 2 cov(light, dark)
**   (3) Beta decomposition, Y0-2020 (T = Y1 - Y0): growth of x = ln y, light, dark regressed on the SAME
**       regressor, ln y_Y0. By linearity of OLS:  beta_GDP = beta_light + beta_dark.
**   (4) Spatial layer: spatial Durbin model (spregress, ML) with Queen contiguity of Thiessen polygons;
**       beta = total effect of ln y_Y0. Models: (1) unconditional, (2) + province FE,
**       (3) + Solow controls (Y0), (4) + controls + province FE.
**   Speed of convergence: lambda = -ln(1 + beta T)/T ; half-life = ln(2)/lambda (delta-method SEs).
**
** Inputs/Ouputs:
* Data files used: ../data/java118_NEW.dta
*                  ../data/WtpQueen.dta  (rows/columns ordered by districtID)
*                  ../code40-spatial_panel/java118.dta and java118_shp.dta (district boundaries)
* Data files created: ../data/java118_light_dark.dta (panel), ../data/java118_light_dark_cs.dta (cross-section)
*                     ../data/java118_light_dark_coefs.dta (OLS and SDM coefficients, for the coefficient plot
*                     drawn by light_dark_checks.do)
* Tables created:  ../results/tabs/ld_elasticity.tex, ld_beta.tex, ld_sdm.tex (main text: beta, rho and AIC),
*                  ld_dark_list.tex (appendix)
*                  (siunitx S columns: the manuscript preamble loads booktabs and siunitx and defines \sym)
* Figures created (.png, 7480 px wide = 1000 dpi at 190 mm; settings in fig_settings.do), in ../results/figs/:
*                  ld_headline (sigma paths and beta, the paper's key figure), ld_levels_growth,
*                  ld_scatter, ld_maps (light and dark GDP: 2020 level and Y0-2020 growth),
*                  ld_variance (appendix: full variance decomposition), ld_map_levelsY0 (appendix)
**=====================================================

** 0. Working directory
* Run this file from its own folder (code90-light_dark_decomposition), or via run_all.do at the repo root.
* All paths below are relative to this folder.

** 1. Setup
clear all
macro drop _all
capture log close
set more off
version 18   // the stcolor scheme needs Stata 18

** 2. Open log file
log using "light_dark_decomposition.txt", text replace

* Figures: white background; colour-blind-safe (Okabe-Ito) colours, the same in every figure
set scheme stcolor
global cGDP   "0 0 0"
global cLight "230 159 0"
global cDark  "0 114 178"
global cCov   "150 150 150"
graph set window fontface "Helvetica"
run fig_settings.do   // figure size, text sizes, export resolution; programs gexport and minuslab
run sample_settings.do   // sample period: $Y0, $Y1, $T, $NY
global CTRL ln_invSh ln_tert ln_ngr



**=====================================================
** 3. Helper programs (as in code80-spatial_convergence)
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
* (a negative speed means divergence; the half-life is then not defined)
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

* Formatted coefficient with stars, and its standard error, for siunitx S columns
* (e.g. -0.018\sym{***} and (0.004); text cells go in braces)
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
** 4. Panel data and the light/dark split
**=====================================================
use "../data/java118_NEW.dta", clear
keep districtID district province provinceID year GDP2 NTL ln_GDP2pw10000 ln_NTLpw10000 $CTRL
keep if year >= $Y0
assert _N == 118 * $NY
rename (ln_GDP2pw10000 ln_NTLpw10000) (lnGDP lnNTL)
gen double lnGDPtot = ln(GDP2)
gen double lnNTLtot = ln(NTL)
label variable lnGDPtot "Log GDP (total, including mining)"
label variable lnNTLtot "Log NTL (total)"

* (1) Main split: pooled OLS with year effects, standard errors clustered by district
reg lnGDP lnNTL i.year, vce(cluster districtID)
global b      = _b[lnNTL]
global el_b1  = _b[lnNTL]
global el_se1 = _se[lnNTL]
global el_r21 = e(r2)
global el_N1  = e(N)

* (2)-(3) Context: the same elasticity in the Y0 and 2020 cross-sections
local k = 1
foreach t in $Y0 2020 {
    local ++k
    reg lnGDP lnNTL if year == `t', vce(robust)
    global el_b`k'  = _b[lnNTL]
    global el_se`k' = _se[lnNTL]
    global el_r2`k' = e(r2)
    global el_N`k'  = e(N)
}

gen double light = $b * lnNTL
gen double dark  = lnGDP - light
label variable light "Light GDP: b x log NTL per worker"
label variable dark  "Dark GDP: log GDP per worker - light"

* Deviations from the Java average of each year (for maps and lists): d_lnGDP = d_light + d_dark
foreach v in lnGDP light dark {
    bysort year: egen double m_`v' = mean(`v')
    gen double d_`v' = `v' - m_`v'
    drop m_`v'
}
label variable d_lnGDP "Log GDP per worker, deviation from the Java mean of the year"
label variable d_light "Light GDP, deviation from the Java mean of the year"
label variable d_dark  "Dark GDP, deviation from the Java mean of the year"
sort districtID year
save "../data/java118_light_dark.dta", replace



**=====================================================
** 5. Sigma decomposition by year
**=====================================================
matrix VD = J($NY, 5, .)
matrix colnames VD = year vGDP vlight vdark cov2
local r = 0
forvalues t = $Y0/2020 {
    local ++r
    quietly corr lnGDP light dark if year == `t', covariance
    matrix C = r(C)
    matrix VD[`r', 1] = `t'
    matrix VD[`r', 2] = C[1, 1]
    matrix VD[`r', 3] = C[2, 2]
    matrix VD[`r', 4] = C[3, 3]
    matrix VD[`r', 5] = 2 * C[2, 3]
    * the decomposition is exact
    assert reldif(C[1, 1], C[2, 2] + C[3, 3] + 2 * C[2, 3]) < 1e-6
}
matrix list VD
foreach t in $Y0 2020 {
    local r = `t' - $Y0 + 1
    global vGDP`t'   = VD[`r', 2]
    global vlight`t' = VD[`r', 3]
    global vdark`t'  = VD[`r', 4]
    global vcov`t'   = VD[`r', 5]
}

preserve
clear
svmat VD, names(col)
label variable vGDP   "Var(log GDP per worker)"
label variable vlight "Var(light)"
label variable vdark  "Var(dark)"
label variable cov2   "2 Cov(light, dark)"
* Appendix figure: the full decomposition, including the covariance term
minuslab -0.1 0.1 0.6 %3.1f
local yl `"`r(lab)'"'
twoway (connected vGDP year, msymbol(O) msize(*0.8) lwidth(medthick) lcolor("$cGDP") mcolor("$cGDP")) ///
       (connected vlight year, msymbol(D) msize(*0.8) lwidth(medthick) lcolor("$cLight") mcolor("$cLight")) ///
       (connected vdark year, msymbol(S) msize(*0.8) lwidth(medthick) lcolor("$cDark") mcolor("$cDark")) ///
       (connected cov2 year, msymbol(T) msize(*0.8) lpattern(dash) lcolor("$cCov") mcolor("$cCov")), ///
    yline(0, lcolor(gs12) lpattern(solid)) ytitle("Cross-district variance", size($fsAxis)) xtitle("") ///
    xlabel($Y0(1)2020, labsize($fsTick)) ylabel(`yl', angle(0) labsize($fsTick)) ///
    legend(order(1 "Var(log GDP per worker)" 2 "Var(light GDP)" 3 "Var(dark GDP)" 4 "2 Cov(light GDP, dark GDP)") ///
        position(6) rows(2) size($fsLab) region(lcolor(none))) ///
    xsize($FW) ysize(3.2) name(variance, replace)
gexport ld_variance
restore



**=====================================================
** 6. Cross-section, Y0 -> 2020
**=====================================================
keep districtID district province provinceID year lnGDP light dark d_lnGDP d_light d_dark lnGDPtot lnNTLtot $CTRL
keep if inlist(year, $Y0, 2020)
reshape wide lnGDP light dark d_lnGDP d_light d_dark lnGDPtot lnNTLtot ln_invSh ln_tert ln_ngr, i(districtID) j(year)
assert _N == 118

gen double y0 = lnGDP$Y0
label variable y0 "Log GDP per worker, $Y0"
gen double g_GDP   = (lnGDP2020 - lnGDP$Y0) / $T
gen double g_light = (light2020 - light$Y0) / $T
gen double g_dark  = (dark2020  - dark$Y0)  / $T
label variable g_GDP   "Growth of log GDP per worker"
label variable g_light "Growth of light GDP"
label variable g_dark  "Growth of dark GDP"
gen double gtot_GDP = (lnGDPtot2020 - lnGDPtot$Y0) / $T
gen double gtot_NTL = (lnNTLtot2020 - lnNTLtot$Y0) / $T
foreach c of global CTRL {
    rename `c'$Y0 `c'
}
drop ln_invSh2020 ln_tert2020 ln_ngr2020



**=====================================================
** 7. Motivating figure: lights track GDP levels, not GDP growth (totals, no common denominator)
**=====================================================
quietly corr lnGDPtot$Y0 lnNTLtot$Y0
global corr_lev = r(rho)
quietly corr gtot_GDP gtot_NTL
global corr_gro = r(rho)
di "Correlation of log totals, $Y0: " %5.2f $corr_lev "   Correlation of $Y0-2020 growth of totals: " %5.2f $corr_gro
* Gaps in GDP per worker in $Y0 (quoted in the Introduction)
quietly summarize lnGDP$Y0, detail
di "GDP per worker, $Y0: max/min " %5.1f exp(r(max) - r(min)) "   p90/p10 " %4.1f exp(r(p90) - r(p10))
local t1 = "(a) Levels, $Y0: r = " + string($corr_lev, "%4.2f")
local t2 = "(b) Growth, ${Y0}–2020: r = " + string($corr_gro, "%4.2f")
* growth in percent per year
gen double pgtot_GDP = 100 * gtot_GDP
gen double pgtot_NTL = 100 * gtot_NTL
summarize lnGDPtot$Y0 lnNTLtot$Y0 pgtot_GDP pgtot_NTL
twoway (scatter lnGDPtot$Y0 lnNTLtot$Y0, msymbol(O) msize(*0.6) mcolor(gs5%45) mlcolor(gs5%80) mlwidth(vthin)) ///
       (lfit lnGDPtot$Y0 lnNTLtot$Y0, lcolor(gs6) lwidth(medthick)), ///
    title("`t1'", size($fsTtl) position(11) justification(left)) ///
    ytitle("Log GDP, $Y0", size($fsAxis)) xtitle("Log NTL, $Y0", size($fsAxis)) ///
    ylabel(7(1)13, angle(0) labsize($fsTick)) xlabel(4(1)11, labsize($fsTick)) ///
    legend(off) name(lev, replace) nodraw
minuslab -10 5 20 %3.0f
local xl `"`r(lab)'"'
twoway (scatter pgtot_GDP pgtot_NTL, msymbol(O) msize(*0.6) mcolor(gs5%45) mlcolor(gs5%80) mlwidth(vthin)) ///
       (lfit pgtot_GDP pgtot_NTL, lcolor(gs6) lwidth(medthick)), ///
    title("`t2'", size($fsTtl) position(11) justification(left)) ///
    ytitle("Growth of GDP (% per year)", size($fsAxis)) xtitle("Growth of NTL (% per year)", size($fsAxis)) ///
    ylabel(0(2)8, angle(0) labsize($fsTick)) xlabel(`xl', labsize($fsTick)) legend(off) name(gro, replace) nodraw
graph combine lev gro, rows(1) xsize($FW) ysize(2.3) iscale(1) imargin(vsmall) graphregion(color(white)) name(levgro, replace)
gexport ld_levels_growth
drop pgtot_GDP pgtot_NTL



**=====================================================
** 8. Beta decomposition (OLS): growth of GDP, light, dark on initial log GDP per worker
**=====================================================
foreach f in 0 1 {
    local FE ""
    if `f' == 1 local FE "i.provinceID"
    foreach v in GDP light dark {
        reg g_`v' y0 `FE', vce(robust)
        global bb_`v'_`f'  = _b[y0]
        global bse_`v'_`f' = _se[y0]
        global br2_`v'_`f' = e(r2)
    }
    * the decomposition is exact
    assert abs(${bb_GDP_`f'} - ${bb_light_`f'} - ${bb_dark_`f'}) < 1e-8
    di "Province FE = `f':  beta_GDP = " %7.4f ${bb_GDP_`f'} " = light " %7.4f ${bb_light_`f'} " + dark " %7.4f ${bb_dark_`f'}
}



**=====================================================
** 8b. Headline figure: (a) sigma paths of GDP, light and dark; (b) beta across Java, with 95% CIs
**=====================================================
preserve
clear
svmat VD, names(col)
local pl = 100 * ($vlight2020 / ${vlight$Y0} - 1)
local pd = 100 * ($vdark2020  / ${vdark$Y0}  - 1)
local pg = 100 * ($vGDP2020   / ${vGDP$Y0}   - 1)
foreach v in g l d {
    local s`v' = cond(round(`p`v'') < 0, "−", cond(round(`p`v'') > 0, "+", "")) + string(abs(`p`v''), "%3.0f") + "%"
}
gen str30 labG = "GDP (`sg')" if year == 2020
gen str30 labL = "Light (`sl')" if year == 2020
gen str30 labD = "Dark (`sd')" if year == 2020
twoway (connected vGDP year, msymbol(O) msize(*0.7) lwidth(medthick) lcolor("$cGDP") mcolor("$cGDP") ///
            mlabel(labG) mlabpos(3) mlabcolor("$cGDP") mlabsize($fsLab)) ///
       (connected vdark year, msymbol(S) msize(*0.7) lwidth(medthick) lcolor("$cDark") mcolor("$cDark") ///
            mlabel(labD) mlabpos(3) mlabcolor("$cDark") mlabsize($fsLab)) ///
       (connected vlight year, msymbol(D) msize(*0.7) lwidth(medthick) lcolor("$cLight") mcolor("$cLight") ///
            mlabel(labL) mlabpos(3) mlabcolor("$cLight") mlabsize($fsLab)), ///
    title("(a) {&sigma}: variance across districts", size($fsTtl) position(11) justification(left)) ///
    ytitle("Cross-district variance", size($fsAxis)) xtitle("") ///
    xlabel(2014(2)2020, labsize($fsTick)) xscale(range($Y0 2024.6)) ylabel(0(.1).6, format(%3.1f) angle(0) labsize($fsTick)) ///
    legend(off) name(hsig, replace) nodraw

clear
set obs 3
gen y = 4 - _n
gen double b  = .
gen double se = .
local i = 0
foreach v in GDP light dark {
    local ++i
    replace b  = ${bb_`v'_0}  in `i'
    replace se = ${bse_`v'_0} in `i'
}
gen double lo = b - invnormal(0.975) * se
gen double hi = b + invnormal(0.975) * se
gen str12 lab = subinstr(string(b, "%6.3f"), "-", "−", 1)
minuslab -0.02 0.02 0.02 %4.2f
local xl `"`r(lab)'"'
twoway (rcap lo hi y in 1, horizontal lcolor("$cGDP") lwidth(medthick) msize(*1.2)) ///
       (scatter y b in 1, msymbol(O) msize(*1.1) mcolor("$cGDP") mlabel(lab) mlabpos(12) mlabgap(*1.5) mlabcolor("$cGDP") mlabsize($fsLab)) ///
       (rcap lo hi y in 2, horizontal lcolor("$cLight") lwidth(medthick) msize(*1.2)) ///
       (scatter y b in 2, msymbol(D) msize(*1.1) mcolor("$cLight") mlabel(lab) mlabpos(12) mlabgap(*1.5) mlabcolor("$cLight") mlabsize($fsLab)) ///
       (rcap lo hi y in 3, horizontal lcolor("$cDark") lwidth(medthick) msize(*1.2)) ///
       (scatter y b in 3, msymbol(S) msize(*1.1) mcolor("$cDark") mlabel(lab) mlabpos(12) mlabgap(*1.5) mlabcolor("$cDark") mlabsize($fsLab)), ///
    xline(0, lcolor(gs8) lpattern(dash)) ///
    ylabel(3 "GDP" 2 "Light GDP" 1 "Dark GDP", angle(0) noticks nogrid labsize($fsAxis)) yscale(range(0.3 3.55)) ///
    xlabel(`xl', labsize($fsTick)) xscale(range(-0.034 0.034)) ///
    text(0.42 -0.002 "← convergence", place(w) size(7pt) color(gs6)) ///
    text(0.42 0.002 "divergence →", place(e) size(7pt) color(gs6)) ///
    title("(b) {&beta}: convergence, ${Y0}–2020", size($fsTtl) position(11) justification(left)) ///
    xtitle("{&beta} with 95% CI", size($fsAxis)) ytitle("") ///
    legend(off) name(hbeta, replace) nodraw
graph combine hsig hbeta, rows(1) xsize($FW) ysize(2.4) iscale(1) imargin(vsmall) graphregion(color(white)) name(headline, replace)
gexport ld_headline
restore



**=====================================================
** 9. Convergence scatterplots (three panels)
**=====================================================
foreach v in GDP light dark {
    quietly reg g_`v' y0
    if "`v'" == "GDP"   local ttl "(a) GDP"
    if "`v'" == "light" local ttl "(b) Light GDP"
    if "`v'" == "dark"  local ttl "(c) Dark GDP"
    if "`v'" == "GDP"   local col "$cGDP"
    if "`v'" == "light" local col "$cLight"
    if "`v'" == "dark"  local col "$cDark"
    * the vertical axis is in % per year (100 x log points), so the plotted slope is 100 x beta
    local ynl "nolabels"
    if "`v'" == "GDP" local ynl ""
    local sub1 = "{&beta} = " + subinstr(string(_b[y0], "%6.3f"), "-", "−", 1)
    local sub2 = "R² = " + string(e(r2), "%4.2f")
    gen double pg = 100 * g_`v'
    minuslab -15 5 20 %3.0f
    local yl `"`r(lab)'"'
    twoway (scatter pg y0, msymbol(O) msize(*0.55) mcolor("`col'%65") mlcolor("`col'%90") mlwidth(vthin)) ///
           (lfit pg y0, lcolor("`col'") lwidth(thick)), ///
        yline(0, lcolor(gs10) lpattern(dash)) ///
        title("`ttl'", size($fsTtl) color("`col'") position(11) justification(left)) ///
        subtitle("`sub1'" "`sub2'", size($fsLab) position(11) justification(left)) ///
        ytitle("") xtitle("") ///
        ylabel(`yl', angle(0) labsize($fsTick) `ynl') yscale(range(-16 20)) xlabel(5(1)9, labsize($fsTick)) ///
        legend(off) name(sc_`v', replace) nodraw
    drop pg
}
* ycommon: the three panels share one vertical scale, so the labels of panel (a) apply to all
graph combine sc_GDP sc_light sc_dark, rows(1) ycommon xsize($FW) ysize(2.4) iscale(1) imargin(vsmall) graphregion(color(white)) ///
    l1title("Growth, ${Y0}–2020 (% per year)", size($fsAxis)) b1title("Log GDP per worker, $Y0", size($fsAxis)) name(scatter3, replace)
gexport ld_scatter



**=====================================================
** 10. Spatial layer: OLS vs SDM, Models 1-4, for GDP, light and dark
**=====================================================
* Sort by districtID: the order of the rows/columns of WtpQueen.dta (see data/WtpQueenWithIds.csv)
sort districtID
xtset, clear
spset districtID
preserve
use "../data/WtpQueen.dta", clear
mata: Wqtp = st_data(., .)
restore
mata: id = st_data(., "districtID")
spmatrix spfrommata Wqtp = Wqtp id, normalize(row) replace
spmatrix summarize Wqtp

foreach v in GDP light dark {
    forvalues m = 1/4 {
        local X ""
        local FE ""
        local WX "y0"
        if inlist(`m', 2, 4) local FE "i.provinceID"
        if inlist(`m', 3, 4) {
            local X  "$CTRL"
            local WX "y0 $CTRL"
        }
        * --- OLS (HC1)
        reg g_`v' y0 `X' `FE', vce(robust)
        global ols_b_`v'_`m'  = _b[y0]
        global ols_se_`v'_`m' = _se[y0]
        estat ic
        * estat ic after regress counts the coefficients only; after spregress it also counts sigma^2.
        * Add sigma^2 to the OLS count (+2 to the AIC) so that the two AICs are comparable.
        global ols_aic_`v'_`m' = r(S)[1, 5] + 2
        * --- SDM (ML, robust)
        spregress g_`v' y0 `X' `FE', ml dvarlag(Wqtp) ivarlag(Wqtp: `WX') vce(robust)
        global sdm_rho_`v'_`m'   = _b[Wqtp:g_`v']
        global sdm_serho_`v'_`m' = _se[Wqtp:g_`v']
        estat ic
        global sdm_aic_`v'_`m' = r(S)[1, 5]
        estat impact y0
        global sdm_b_`v'_`m'  = r(b_total)[1, 1]
        global sdm_se_`v'_`m' = sqrt(r(V_total)[1, 1])
    }
}

* Save the OLS and SDM coefficients (for the coefficient plot in light_dark_checks.do)
tempname pf
postfile `pf' str3 method byte model str5 var double(b se) using "../data/java118_light_dark_coefs.dta", replace
forvalues m = 1/4 {
    foreach v in GDP light dark {
        post `pf' ("OLS") (`m') ("`v'") (${ols_b_`v'_`m'}) (${ols_se_`v'_`m'})
        post `pf' ("SDM") (`m') ("`v'") (${sdm_b_`v'_`m'}) (${sdm_se_`v'_`m'})
    }
}
postclose `pf'



**=====================================================
** 11. LaTeX tables
**=====================================================
* All tables: booktabs rules and siunitx S columns (numbers aligned on the decimal point).
* Column type for coefficients: one integer digit, three decimals, room for the stars.
local Sc "S[table-format=-1.3, table-space-text-post=\sym{***}]"

* --- (a) The light-GDP elasticity
tempname fh
file open `fh' using "../results/tabs/ld_elasticity.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\begin{tabular}{l *{3}{`Sc'}}" _n "\toprule" _n
file write `fh' " & {(1)} & {(2)} & {(3)} \\" _n " & {Pooled, $Y0--2020} & {$Y0} & {2020} \\" _n "\midrule" _n
local rowb  "Log NTL per worker"
local rowse ""
forvalues k = 1/3 {
    fmtcell ${el_b`k'} ${el_se`k'}
    local rowb  "`rowb' & `r(b)'"
    local rowse "`rowse' & `r(se)'"
}
file write `fh' "`rowb' \\" _n "`rowse' \\" _n "\midrule" _n
file write `fh' "Year effects & {Yes} & {No} & {No} \\" _n
local row "R\$^{2}\$"
forvalues k = 1/3 {
    local row = "`row' & " + string(${el_r2`k'}, "%5.3f")
}
file write `fh' "`row' \\" _n
local row "Observations"
forvalues k = 1/3 {
    local row = "`row' & {" + string(${el_N`k'}, "%9.0fc") + "}"
}
file write `fh' "`row' \\" _n "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The dependent variable is log GDP per worker. Column (1) gives the elasticity \(b\) that defines the split: light GDP \(= b \times\) log NTL per worker, and dark GDP is the remainder. Columns (2)--(3) use single cross-sections of the 118 districts. Standard errors are in parentheses; they are clustered by district in (1) and heteroskedasticity-robust in (2)--(3). \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- (b) Beta decomposition
tempname fh
file open `fh' using "../results/tabs/ld_beta.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l *{6}{`Sc'}}" _n "\toprule" _n
file write `fh' " & \multicolumn{3}{c}{Across Java} & \multicolumn{3}{c}{Within provinces} \\" _n "\cmidrule(lr){2-4}\cmidrule(lr){5-7}" _n
file write `fh' " & {GDP} & {Light} & {Dark} & {GDP} & {Light} & {Dark} \\" _n " & {(1)} & {(2)} & {(3)} & {(4)} & {(5)} & {(6)} \\" _n "\midrule" _n
local rowb  "\$\beta\$"
local rowse ""
local rows  "Speed (\% per year)"
local rowss ""
local rowh  "Half-life (years)"
local rowr  "R\$^{2}\$"
foreach f in 0 1 {
    foreach v in GDP light dark {
        fmtcell ${bb_`v'_`f'} ${bse_`v'_`f'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
        speedhl ${bb_`v'_`f'} ${bse_`v'_`f'}
        if missing(r(lam)) {
            local rows  "`rows' & {n.a.}"
            local rowss "`rowss' & {}"
        }
        else {
            local rows  = "`rows' & {\$" + string(100 * r(lam), "%6.2f") + "\$}"
            local rowss = "`rowss' & {(" + string(100 * r(selam), "%5.2f") + ")}"
        }
        * half-life only when beta is significant at 10% (otherwise it is not estimated with any precision)
        if missing(r(hl))                                                    local rowh "`rowh' & {n.a.}"
        else if abs(${bb_`v'_`f'} / ${bse_`v'_`f'}) < invnormal(0.95)          local rowh "`rowh' & {n.s.}"
        else                                                                 local rowh = "`rowh' & {" + string(r(hl), "%6.0f") + "}"
        local rowr = "`rowr' & " + string(${br2_`v'_`f'}, "%5.3f")
    }
}
file write `fh' "`rowb' \\" _n "`rowse' \\" _n "\addlinespace" _n "`rows' \\" _n "`rowss' \\" _n "\addlinespace" _n "`rowh' \\" _n "\midrule" _n
file write `fh' "Province FE & {No} & {No} & {No} & {Yes} & {Yes} & {Yes} \\" _n "`rowr' \\" _n
file write `fh' "Observations & {118} & {118} & {118} & {118} & {118} & {118} \\" _n "\bottomrule" _n "\end{tabular}" _n
file write `fh' "\begin{tablenotes}\footnotesize" _n
local bstr = string($el_b1, "%5.3f")
file write `fh' "\item \textit{Note}: Light GDP \(= b \times\) log NTL per worker, with \(b = `bstr'\) from Table~\ref{tab:ld_elasticity}, and dark GDP \(=\) log GDP per worker \(-\) light GDP. The dependent variable is the average annual growth over $Y0--2020 of log GDP per worker (GDP), light GDP (Light) or dark GDP (Dark), in log points per year. The regressor is log GDP per worker in $Y0. Because the regressor is the same, \(\beta_{\text{GDP}} = \beta_{\text{Light}} + \beta_{\text{Dark}}\). The speed of convergence is \(\lambda = -\ln(1+$T\beta)/$T\), and negative values indicate divergence. The half-life is \(\ln 2/\lambda\); it is n.a. under divergence and n.s. when \(\beta\) is not significant at the 10 percent level. Heteroskedasticity-robust standard errors are in parentheses (delta method for the speed). \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'

* --- (c) Spatial layer: beta (OLS and SDM total effect), rho and the AIC
local mlab1 "Unconditional"
local mlab2 "Province FE"
local mlab3 "Solow controls"
local mlab4 "Controls + FE"
tempname fh
file open `fh' using "../results/tabs/ld_sdm.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{l *{6}{`Sc'}}" _n "\toprule" _n
file write `fh' " & \multicolumn{2}{c}{GDP} & \multicolumn{2}{c}{Light} & \multicolumn{2}{c}{Dark} \\" _n "\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}" _n
file write `fh' " & {OLS} & {SDM} & {OLS} & {SDM} & {OLS} & {SDM} \\" _n "\midrule" _n
file write `fh' "\multicolumn{7}{l}{\textit{A. Convergence coefficient \$\beta\$ (SDM: total effect)}} \\" _n
forvalues m = 1/4 {
    local rowb  "(`m') `mlab`m''"
    local rowse ""
    foreach v in GDP light dark {
        fmtcell ${ols_b_`v'_`m'} ${ols_se_`v'_`m'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
        fmtcell ${sdm_b_`v'_`m'} ${sdm_se_`v'_`m'}
        local rowb  "`rowb' & `r(b)'"
        local rowse "`rowse' & `r(se)'"
    }
    file write `fh' "`rowb' \\" _n "`rowse' \\" _n
}
file write `fh' "\addlinespace" _n "\multicolumn{7}{l}{\textit{B. Spatial dependence \$\rho\$ (spatial lag of growth)}} \\" _n
forvalues m = 1/4 {
    local rowb  "(`m') `mlab`m''"
    local rowse ""
    foreach v in GDP light dark {
        fmtcell ${sdm_rho_`v'_`m'} ${sdm_serho_`v'_`m'}
        local rowb  "`rowb' & {} & `r(b)'"
        local rowse "`rowse' & {} & `r(se)'"
    }
    file write `fh' "`rowb' \\" _n "`rowse' \\" _n
}
* AIC values all have the same number of digits: centred text cells line up
file write `fh' "\addlinespace" _n "\multicolumn{7}{l}{\textit{C. Akaike information criterion (lower is better)}} \\" _n
forvalues m = 1/4 {
    local row "(`m') `mlab`m''"
    foreach v in GDP light dark {
        local row = "`row' & {\$" + string(${ols_aic_`v'_`m'}, "%9.1f") + "\$} & {\$" + string(${sdm_aic_`v'_`m'}, "%9.1f") + "\$}"
    }
    file write `fh' "`row' \\" _n
}
file write `fh' "\midrule" _n "Observations & {118} & {118} & {118} & {118} & {118} & {118} \\" _n
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: The dependent variables are as in Table~\ref{tab:ld_beta}, and the regressor is log GDP per worker in $Y0. The specifications are (1) unconditional; (2) province fixed effects; (3) Solow controls in $Y0 (log investment share, log share of tertiary-educated workers and log(1 + labour-force growth)); and (4) controls and province fixed effects. OLS standard errors are heteroskedasticity-robust. SDM denotes the spatial Durbin model (maximum likelihood, robust standard errors), with spatial lags of growth, of initial log GDP per worker and of the controls, but not of the province dummies. Its \(\beta\) is the total (direct + indirect) effect, with delta-method standard errors, so light and dark need not add up to GDP. AIC \(= -2\ln L + 2k\), where \(k\) counts all estimated parameters, including the error variance. \(W\) is the row-standardized queen contiguity of Thiessen polygons. \sym{***} \(p<0.01\), \sym{**} \(p<0.05\), \sym{*} \(p<0.1\)." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'
capture erase "../results/tabs/ld_sdm_full.tex"

* --- (d) Where is the dark GDP? Highest and lowest dark GDP in 2020
gen dname = district
replace dname = subinstr(dname, "Kabupaten ", "Kab. ", 1)
tempname fh
file open `fh' using "../results/tabs/ld_dark_list.tex", write replace text
file write `fh' "\centering" _n "\begin{threeparttable}" _n "\small" _n "\setlength{\tabcolsep}{4pt}" _n
file write `fh' "\begin{tabular}{ll *{4}{S[table-format=-1.2]}}" _n "\toprule" _n
file write `fh' " & & \multicolumn{2}{c}{Dark GDP} & {Light GDP} & {GDP} \\" _n "\cmidrule(lr){3-4}" _n
file write `fh' "District & Province & {$Y0} & {2020} & {2020} & {2020} \\" _n "\midrule" _n
foreach panel in top bottom {
    if "`panel'" == "top" {
        gsort -d_dark2020
        file write `fh' "\multicolumn{6}{l}{\textit{A. Highest dark GDP}} \\" _n
    }
    else {
        gsort d_dark2020
        file write `fh' "\addlinespace" _n "\multicolumn{6}{l}{\textit{B. Lowest dark GDP}} \\" _n
    }
    forvalues i = 1/10 {
        local row = dname[`i'] + " & " + province[`i'] + " & " + string(d_dark$Y0[`i'], "%5.2f") + " & " + string(d_dark2020[`i'], "%5.2f") + " & " + string(d_light2020[`i'], "%5.2f") + " & " + string(d_lnGDP2020[`i'], "%5.2f")
        file write `fh' "`row' \\" _n
    }
}
file write `fh' "\bottomrule" _n "\end{tabular}" _n "\begin{tablenotes}\footnotesize" _n
file write `fh' "\item \textit{Note}: Values are log points relative to the Java mean of each year, so that GDP \(=\) light \(+\) dark. Districts are ranked by dark GDP in 2020. Kab. denotes a regency (kabupaten), and Kota denotes a city." _n
file write `fh' "\end{tablenotes}" _n "\end{threeparttable}" _n
file close `fh'
drop dname
sort districtID



**=====================================================
** 12. Maps: light and dark GDP, 2020 level and Y0-2020 growth (main); Y0 levels (appendix)
**=====================================================
* Attach the boundary-file ids (spset districtID created _ID = districtID; replace it)
foreach v in _ID _CX _CY {
    capture drop `v'
}
preserve
use "../code40-spatial_panel/java118.dta", clear
keep _ID districtID
capture confirm string variable districtID
if !_rc {
    destring districtID, replace
}
tempfile idmap
save `idmap'
restore
merge 1:1 districtID using `idmap', keepusing(_ID) assert(match) nogen
save "../data/java118_light_dark_cs.dta", replace

* Levels: light and dark GDP relative to the Java mean (log points); growth: change in that deviation,
* Y0-2020, in percentage points per year (positive: the component grew faster than the Java average).
foreach v in light dark {
    gen double rg_`v' = 100 * (d_`v'2020 - d_`v'$Y0) / $T
}
foreach v in rg_light rg_dark {
    quietly summarize `v', detail
    di "`v': p5 " %6.2f r(p5) "  p25 " %6.2f r(p25) "  p50 " %6.2f r(p50) "  p75 " %6.2f r(p75) "  p95 " %6.2f r(p95)
}
* Class breaks (the outer limits only need to cover the data)
foreach v in d_light$Y0 d_light2020 d_dark$Y0 d_dark2020 {
    quietly summarize `v'
    assert r(min) > -5 & r(max) < 5
}
foreach v in rg_light rg_dark {
    quietly summarize `v'
    assert r(min) > -50 & r(max) < 50
}
* Symmetric classes centred on the Java mean; diverging purple-green palette (ColorBrewer PRGn,
* colour-blind safe, distinct from the orange/blue of light and dark GDP in the other figures)
local blev "-5 -1 -0.5 -0.2 0.2 0.5 1 5"
local bgro "-50 -4 -2 -1 1 2 4 50"
local col `""118 42 131" "175 141 195" "231 212 232" "247 247 247" "217 240 211" "127 191 123" "27 120 55""'
local oc  "ocolor(gs9 ..) osize(vvthin ..)"
local shp "../code40-spatial_panel/java118_shp.dta"
local leglev `"label(2 "< −1") label(3 "−1 to −0.5") label(4 "−0.5 to −0.2") label(5 "−0.2 to 0.2") label(6 "0.2 to 0.5") label(7 "0.5 to 1") label(8 "> 1")"'
local leggro `"label(2 "< −4.0") label(3 "−4.0 to −2.0") label(4 "−2.0 to −1.0") label(5 "−1.0 to 1.0") label(6 "1.0 to 2.0") label(7 "2.0 to 4.0") label(8 "> 4.0")"'
local legopt "position(3) ring(1) cols(1) size($fsLab) symxsize(*0.9) symysize(*0.9) keygap(*0.6) rowgap(*0.4) region(lcolor(none) margin(zero))"
local ttlopt "size($fsTtl) position(11) justification(left) margin(b=0.5)"

* One map: variable, breaks, legend labels, legend title, panel title, graph name
capture program drop ldmap
program define ldmap
    syntax varname, breaks(string) cols(string asis) leg(string asis) legtitle(string) ttl(string) shp(string) name(string) [oc(string) legopt(string asis) ttlopt(string asis)]
    spmap `varlist' using "`shp'", id(_ID) clmethod(custom) clbreaks(`breaks') fcolor(`cols') `oc' ///
        legend(`leg' `legopt') legtitle("`legtitle'") legorder(lohi) ///
        title("`ttl'", `ttlopt') graphregion(margin(zero)) plotregion(margin(zero)) name(`name', replace) nodraw
end

* (a) Main text: (a)-(b) 2020 levels of light and dark GDP; (c)-(d) their Y0-2020 growth
ldmap d_light2020, breaks(`blev') cols(`col') leg(`leglev') legtitle("Log points") shp(`shp') ///
    ttl("(a) Light GDP: level, 2020") name(ma_light) oc(`oc') legopt(`legopt') ttlopt(`ttlopt')
ldmap d_dark2020,  breaks(`blev') cols(`col') leg(`leglev') legtitle("Log points") shp(`shp') ///
    ttl("(b) Dark GDP: level, 2020") name(ma_dark) oc(`oc') legopt(`legopt') ttlopt(`ttlopt')
ldmap rg_light,    breaks(`bgro') cols(`col') leg(`leggro') legtitle("pp per year") shp(`shp') ///
    ttl("(c) Light GDP: growth, ${Y0}–2020") name(mb_light) oc(`oc') legopt(`legopt') ttlopt(`ttlopt')
ldmap rg_dark,     breaks(`bgro') cols(`col') leg(`leggro') legtitle("pp per year") shp(`shp') ///
    ttl("(d) Dark GDP: growth, ${Y0}–2020") name(mb_dark) oc(`oc') legopt(`legopt') ttlopt(`ttlopt')
graph combine ma_light ma_dark mb_light mb_dark, cols(1) xsize($FW) ysize(6.0) iscale(1) imargin(vsmall) ///
    graphregion(color(white) margin(zero)) name(maps, replace)
gexport ld_maps

* (b) Appendix: levels in Y0, same classes as panels (a)-(b)
ldmap d_light$Y0, breaks(`blev') cols(`col') leg(`leglev') legtitle("Log points") shp(`shp') ///
    ttl("(a) Light GDP: level, $Y0") name(m12_light) oc(`oc') legopt(`legopt') ttlopt(`ttlopt')
ldmap d_dark$Y0,  breaks(`blev') cols(`col') leg(`leglev') legtitle("Log points") shp(`shp') ///
    ttl("(b) Dark GDP: level, $Y0") name(m12_dark) oc(`oc') legopt(`legopt') ttlopt(`ttlopt')
graph combine m12_light m12_dark, cols(1) xsize($FW) ysize(3.2) iscale(1) imargin(vsmall) ///
    graphregion(color(white) margin(zero)) name(maps12, replace)
gexport ld_map_levels$Y0
corr rg_light rg_dark y0
drop rg_light rg_dark



**=====================================================
** 13. Key numbers for the text
**=====================================================
di "Elasticity (pooled): " %6.3f $el_b1 " (se " %6.3f $el_se1 ")"
di "Variance $Y0: GDP " %6.3f ${vGDP$Y0} " light " %6.3f ${vlight$Y0} " dark " %6.3f ${vdark$Y0} " 2cov " %6.3f ${vcov$Y0}
di "Variance 2020: GDP " %6.3f $vGDP2020 " light " %6.3f $vlight2020 " dark " %6.3f $vdark2020 " 2cov " %6.3f $vcov2020
foreach f in 0 1 {
    foreach v in GDP light dark {
        speedhl ${bb_`v'_`f'} ${bse_`v'_`f'}
        di "FE=`f' `v': beta " %7.4f ${bb_`v'_`f'} " (se " %6.4f ${bse_`v'_`f'} ")  speed " %6.2f 100 * r(lam) "  half-life " %6.1f r(hl)
    }
}
forvalues m = 1/4 {
    foreach v in GDP light dark {
        speedhl ${sdm_b_`v'_`m'} ${sdm_se_`v'_`m'}
        di "SDM model `m' `v': total " %7.4f ${sdm_b_`v'_`m'} " (se " %6.4f ${sdm_se_`v'_`m'} ")  rho " %6.3f ${sdm_rho_`v'_`m'} "  speed " %6.2f 100 * r(lam)
    }
}



** 99. Close log file
log close

**====================END==============================
