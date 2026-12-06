capture cls
**=====================================================
** Program Name: Summary statistics of the 118 Java districts, 2012-2020
** Date: 2026-12-04
** --------------------------------------------------------------------------------------------
** Inputs/Ouputs:
* Data files used: ../data/java118_NEW.dta
* Tables created:  ../results/tabs/sum-stat.tex
**=====================================================

** 0. Working directory
* Run this file from its own folder (code30-describe-data), or via run_all.do at the repo root.
* All paths below are relative to this folder.

** 1. Setup
clear all
macro drop _all
capture log close
set more off
version 15

log using "summary_statistics.txt", text replace

use "../data/java118_NEW.dta", clear
keep if year >= 2013   // sample of the paper (the baseline lights start in 2013)
assert _N == 118 * 8

* Variables in the order of the manuscript; LaTeX labels (\( \) delimiters avoid Stata global-macro expansion of $); number formats
local vars   GDP2 GDP2pw NTL NTLpw lf invSh tert lfG
local lab1  "GDP (bil. Rp)"
local lab2  "GDP per worker (mil. Rp)"
local lab3  "NTL (nW/cm\(^2\)/sr)"
local lab4  "NTL per worker (nW/cm\(^2\)/sr)"
local lab5  "Labour force (persons)"
local lab6  "Investment share"
local lab7  "Tertiary share"
local lab8  "Labour-force growth"
* GDP per worker in million Rp (stored in billion Rp)
local mult2 = 1000
local fmt1  "%12.0fc"
local fmt2  "%9.1f"
local fmt3  "%12.0fc"
local fmt4  "%9.4f"
local fmt5  "%12.0fc"
local fmt6  "%9.3f"
local fmt7  "%9.3f"
local fmt8  "%9.3f"

tempname fh
file open `fh' using "../results/tabs/sum-stat.tex", write replace text
* booktabs rules; the variables differ in magnitude, so the columns are right-aligned
file write `fh' "\centering" _n "\small" _n "\begin{tabular*}{\textwidth}{@{\extracolsep{\fill}}lrrrrr}" _n "\toprule" _n
file write `fh' "Variable & Obs & Mean & SD & Min & Max \\" _n "\midrule" _n
local k = 0
foreach v of local vars {
    local ++k
    quietly summarize `v'
    local f "`fmt`k''"
    local m = 1
    if "`mult`k''" != "" local m = `mult`k''
    local row = "`lab`k'' & " + string(r(N), "%9.0fc") + " & " + string(`m' * r(mean), "`f'") + " & " + string(`m' * r(sd), "`f'") + " & " + string(`m' * r(min), "`f'") + " & " + string(`m' * r(max), "`f'")
    * typographic minus sign for negative values
    local row : subinstr local row "& -" "& \(-\)", all
    file write `fh' "`row' \\" _n
}
file write `fh' "\bottomrule" _n "\end{tabular*}" _n
file close `fh'

summarize `vars'

log close
**====================END==============================
