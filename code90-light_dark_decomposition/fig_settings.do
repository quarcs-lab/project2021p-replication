**=====================================================
** Figure settings shared by light_dark_decomposition.do and light_dark_checks.do
** (run after the scheme and colours are set)
**=====================================================
* Figure size and text: every figure is drawn at its width in the manuscript (4.7 in = 119 mm, the text
* width) with absolute text sizes (Elsevier: at least 7 pt at final size), and combined with iscale(1)
* so that the sizes are kept. Export: 7480 px wide = 1000 dpi even at Elsevier's full width (190 mm).
global FW     "4.7"
global PX     7480
global fsTick "7.5pt"
global fsAxis "8pt"
global fsTtl  "8.5pt"
global fsLab  "7.5pt"

* Export the current graph as a high-resolution PNG (Stata's PDF export does not embed Helvetica,
* which journal production systems reject); 1000 dpi at 190 mm (Elsevier's minimum for line art)
capture program drop gexport
program define gexport
    args name
    graph export "../results/figs/`name'.png", as(png) width($PX) replace
end

* Axis labels with a typographic minus sign (Stata prints a hyphen):  minuslab lo step hi format
* returns r(lab), e.g.  -0.02 "−0.02" -0.01 "−0.01" 0 "0.00" ...  for xlabel()/ylabel()
capture program drop minuslab
program define minuslab, rclass
    args lo step hi fmt
    local n = round((`hi' - `lo') / `step')
    local out ""
    forvalues i = 0/`n' {
        local v = round(`lo' + `i' * `step', 1e-9)
        local s = string(abs(`v'), "`fmt'")
        if `v' < 0 local s "−`s'"
        local out `"`out' `v' "`s'""'
    }
    return local lab `"`out'"'
end
