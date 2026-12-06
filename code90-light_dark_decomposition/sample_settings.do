**=====================================================
** Sample period shared by light_dark_decomposition.do, light_dark_checks.do and light_dark_panel.do
** (run after "macro drop _all")
**=====================================================
* The lights are EOG Annual VNL V2.1 (average_masked) from Google Earth Engine, which has no 2012 image,
* so the sample is 2013-2020 (see code10-transform-data/extract_viirs_gee.py). The panel still holds
* 2012 rows (GDP and controls only); every script keeps year >= $Y0.
global Y0 = 2013                 // first year
global Y1 = 2020                 // last year
global T  = $Y1 - $Y0            // years between the endpoints
global NY = $Y1 - $Y0 + 1        // number of years
* Two-window panel (Appendix D): equal three-year windows, so that the imputed 2016 labour force is
* not an endpoint
global P0 = 2014
global P1 = 2017
global P2 = 2020
global TP = 3
