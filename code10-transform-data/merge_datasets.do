    capture cls
    **=====================================================
    ** Program Name: Merge datasets about NTL, GDP, POP, EDU, etc
    ** Date: 2022-03-17
    ** --------------------------------------------------------------------------------------------
    ** Inputs/Ouputs:
    * Data files used: the component files in ../data/dta_files

    * Data files created as intermediate product:

    * Data files created as final product: ../data/java118_NEW.dta

    **=====================================================

    ** 0. Working directory
    * Run this file from its own folder (code10-transform-data), or via run_all.do at the repo root.
    * All paths below are relative to this folder.



    ** 1. Setup
    clear all
    macro drop _all
    capture log close
    set more off
    version 15

    ** 2. Open log file
    log using "merge_datasets.txt", text replace

    ** 3. Install modules
    *ssc install estout, replace all
    *ssc install outreg2, replace all
    *ssc install reghdfe, replace all * INFO: http://scorreia.com/software/reghdfe/
    *net install gr0009_1, from (http://www.stata-journal.com/software/sj10-1) replace all
    *net install tsg_schemes, from("https://raw.githubusercontent.com/asjadnaqvi/Stata-schemes/main/schemes/") replace all
    *set scheme white_tableau, permanently
    *set scheme gg_tableau, permanently


    ** 4. Import data
    use "../data/dta_files/java_OLD.dta", clear
    describe
    summarize

    ** Rename and add labels
    label variable lfnog "Number of labour force (excluding the mining sector)"
    label variable n "Growth of labour force (including the mining sector)"
    label variable ngr "Adjusted growth of labour force (including the mining sector)"
    label variable ynog "Constant total GDP (excluding the mining sector) base 2010"
    label variable ypc "GDP per worker (including the mining sector)"
    rename ypc ypw
    label variable ynogpc "GDP per worker (excluding the mining sector)"
    rename ynogpc ynogpw
    label variable area "Area in km2"

    ** Add simple ids for regions and set panel data
    sort districtID year
    egen id = group(districtID)
    order id, first
    xtset id year

    ** Drop unnecessary variables
    drop sat 


    ** Standardize variable names
    gen GDP = ynog 
    label variable GDP "Real total GDP (exluding mining sector)"

    ** Compute long-run trend of total GDP (excluding mining sector)
    gen ln_GDP = ln(GDP)
    pfilter ln_GDP, method(hp) trend(trend_ln_GDP) smooth(400)
    gen trend_GDP = exp(trend_ln_GDP)
    order trend_GDP, after(GDP)

    label variable trend_ln_GDP "Long-run trend of log GDP; using HP filter 400 (excluding mining)"
    label variable ln_GDP "Log of GDP (excluding mining)"
    label variable trend_GDP "Trend of GDP (HP400) (excluding mining)"
    sum GDP trend_GDP ln_GDP trend_ln_GDP
    des GDP trend_GDP ln_GDP trend_ln_GDP
    *tsline ln_GDP trend_ln_GDP if id == 1


    ** Merge with NTL viirs ---> OK
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_ntl.dta"
    drop _merge
    label variable trend_NTL "Trend of NTL (HP400)"
    sum NTL trend_NTL ln_NTL trend_ln_NTL
    des NTL trend_NTL ln_NTL trend_ln_NTL

    ** Merge with total real GDP including mining: BPS, constant 2010 prices,
    ** built by build_components.do from rawData/20210923_dataset.csv
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_y.dta"
    drop _merge
    rename y GDP2
    label variable GDP2 "Total real GDP (including mining)"

    ** CORRECTION OF KOTA MALANG GDP 2013 (2026-12-06) ----------------------------------------
    ** java_y.dta repeats the 2017 value (46,824.75) in 2013. BPS gives 37,541.66 billion Rp
    ** (37,541,663.90 million Rp) at constant 2010 prices for 2013; its 2012, 2014 and 2017 values
    ** (35,355.74; 39,724.70; 46,824.75) match java_y.dta exactly.
    ** Source: BPS Kota Malang, "Produk Domestik Regional Bruto Atas Dasar Harga Konstan 2010 Menurut
    ** Lapangan Usaha di Kota Malang", https://malangkota.bps.go.id/id/statistics-table/3/
    ** VWtsTFNuRlpabk16TWxKaVNXcE1PRXhKT0RJclFUMDkjMyMzNTcz (year 2013; accessed 2026-12-06).
    assert abs(GDP2 - 46824.75) < 0.01 if districtID == 3573 & year == 2013
    replace GDP2 = 37541.6639 if districtID == 3573 & year == 2013
    ** ----------------------------------------------------------------------------------------
    drop if year == 2011
    sum GDP2
    des GDP2

        ** Compute long-run trend of total GDP2 (including mining sector)
        gen ln_GDP2 = ln(GDP2)
        pfilter ln_GDP2, method(hp) trend(trend_ln_GDP2) smooth(400)
        gen trend_GDP2 = exp(trend_ln_GDP2)
        order trend_GDP2, after(GDP2)

        label variable trend_ln_GDP2 "Long-run trend of log GDP2; using HP filter 400 (including mining)"
        label variable ln_GDP2 "Log of GDP2 (including mining)"
        label variable trend_GDP2 "Trend of GDP2 (HP400) (including mining)"
        sum GDP2 trend_GDP2 ln_GDP2 trend_ln_GDP2
        des GDP2 trend_GDP2 ln_GDP2 trend_ln_GDP2
        *tsline ln_GDP2 trend_ln_GDP2 if id == 1


    ** Merge with Investment (including Mining)
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_inv.dta"
    drop _merge
    drop if year == 2011

        **  Compute investment share and its long-run trends
            des GDP2 inv
            sum GDP2 inv
            gen invSh = inv/GDP2
            label variable invSh "Investment share (including mining)" 
            sum GDP2 inv invS

         ** The invS in 3517 (Jombang in 2019) is implausible 30.96, transcription typo. It should be 0.3096
            sort districtID year
            list district_name districtID year GDP2 inv invSh if districtID == 3517
            list district_name districtID year GDP2 inv invSh if districtID == 3517 & year == 2019
            drop invSh
            replace inv = 8736.8256 if districtID == 3517 & year == 2019
            gen invSh = inv/GDP2
            label variable invSh "Investment share (0 < invSh < 1), (including mining)" 
            sum GDP2 inv invS
            list district_name districtID year GDP2 inv invSh if districtID == 3517 & year == 2019

            sum GDP2 inv invSh
            des GDP2 inv invSh
            * tsline invSh  if id == 1

        ** Compute long-run trend of investment
            sort districtID year
            xtset districtID year
            gen ln_invSh = ln(invSh)
            pfilter ln_invSh, method(hp) trend(trend_ln_invSh) smooth(400)
            gen trend_invSh = exp(trend_ln_invSh)
            order trend_invSh, after(invSh)

            label variable trend_ln_invSh "Long-run trend of investment share; using HP filter 400 (including mining)"
            label variable ln_invSh "Log of investment share (including mining)"
            label variable trend_invSh "Trend of investment share (HP400) (including mining)"
            sum invSh trend_invSh ln_invSh trend_ln_invSh
            des invSh trend_invSh ln_invSh trend_ln_invSh
            *  tsline invSh trend_invSh if id == 1
        
        ** For the Solow model: Compute log of investment share
            *gen ln_invSh = ln(invSh)  // Already created
            gen ln_trend_invSh = ln(trend_invSh)
            order ln_trend_invSh, after(ln_invSh)
            label variable ln_trend_invSh "Log of trend investment share (including mining)" 



    ** Merge with labor force data that includes mining --> OK
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_lf.dta"
    drop _merge
    label variable lf  "Number of people in the Labour Force. (including mining) Source: BPS"

    ** CORRECTION OF THE 2020 LABOUR FORCE (2026-12-04) -----------------------------------------
    ** The 2020 values in java_lf.dta for two districts in DI Yogyakarta are the URBAN-only labour force
    ** (Kulon Progo 74,629; Gunung Kidul 63,405). Replace them with the urban + rural totals.
    ** Source: BPS Provinsi DI Yogyakarta, "Keadaan Angkatan Kerja D.I. Yogyakarta Agustus 2020"
    ** (Sakernas August 2020), table of population aged 15+ by type of activity and regency, total
    ** (urban + rural); the urban-only values are in the companion table for urban areas. Also in the
    ** BPS DIY table "Jumlah Angkatan Kerja Menurut Kabupaten/Kota di Provinsi DI Yogyakarta (Jiwa)".
    ** (The 2018 values in java_lf.dta match the same BPS table exactly.)
    ** Note: Temanggung (3323) also falls in 2020 (454,987 -> 357,156), but 357,156 is the official BPS
    ** figure (Keadaan Angkatan Kerja Provinsi Jawa Tengah Agustus 2020: 343,400 employed + 13,756
    ** unemployed), so it is kept.
    replace lf = 269426 if districtID == 3401 & year == 2020
    replace lf = 398035 if districtID == 3403 & year == 2020
    list districtID year lf if inlist(districtID, 3401, 3403) & year >= 2018, clean noobs
    ** ----------------------------------------------------------------------------------------

    ** CORRECTION OF THE 2016 IMPUTATION (2026-12-04) ------------------------------------------
    ** BPS did not publish district-level labour-force estimates for 2016 (the August 2016 Sakernas
    ** sample was too small for district estimates), so 2016 is imputed in java_lf.dta as the mean
    ** of 2015 and 2017. For 113 districts the imputed value equals that mean; for five districts it
    ** is about 1.5 times the mean (a +41% to +51% jump in 2016, reversed in 2017):
    **   Kepulauan Seribu (3101), Bangkalan (3526), Sampang (3527), Pamekasan (3528), Sumenep (3529).
    ** Apply the same rule to these five, so that 2016 = mean(2015, 2017) for every district.
    sort districtID year
    by districtID (year): assert year[_n-1] == 2015 & year[_n+1] == 2017 if year == 2016
    by districtID (year): replace lf = (lf[_n-1] + lf[_n+1]) / 2 if year == 2016 & inlist(districtID, 3101, 3526, 3527, 3528, 3529)
    by districtID (year): assert abs(lf / ((lf[_n-1] + lf[_n+1]) / 2) - 1) < 1e-5 if year == 2016
    ** ----------------------------------------------------------------------------------------

    ** NOTE ON THE 2013 LABOUR FORCE (checked 2026-12-06; no change) ------------------------------
    ** BPS published the August 2013 Sakernas with two weightings: the original one (population from
    ** the 2010 census projected to August 2013) and a later backcast to the 2010-2035 population
    ** projection, which is the basis of 2014-2020. The 2013 values in java_lf.dta are compared with:
    **   DI Yogyakarta: equal to "Keadaan Angkatan Kerja D.I. Yogyakarta Agustus 2013 Back Casting"
    **     (BPS DIY, 2016), i.e. backcast weights.
    **   Jawa Timur: equal to BPS Jawa Timur, "Jumlah Angkatan Kerja Menurut Kabupaten/Kota di Jawa Timur,
    **     2011-2018" (2019).
    **   Jawa Barat: equal to "Keadaan Angkatan Kerja di Provinsi Jawa Barat Agustus 2013" (original
    **     weights); Kota Bandung 2013 is the mean of 2012 and 2014 (BPS flags its 2013 estimate,
    **     1,185,474, as based on an insufficient sample).
    **   Jawa Tengah: 2.4-3.5% above "Keadaan Angkatan Kerja di Jawa Tengah Agustus 2013" (original
    **     weights) in every district, consistent with backcast weights.
    **   Banten and Brebes: 0.05-3.3% above the current BPS web tables, which give the original-weight
    **     value for 2013. DKI Jakarta: 1.1-1.5% different from "Keadaan Angkatan Kerja di DKI Jakarta
    **     Agustus 2013" (BPS DKI, 2015).
    ** Because 2014-2020 use the projection-based weights, the values are kept as they are.
    ** ----------------------------------------------------------------------------------------

    sum lf
    des lf

        ** Compute long-run trend of labor force (including mining)
            sort districtID year
            xtset districtID year
            gen ln_lf = ln(lf)
            pfilter ln_lf, method(hp) trend(trend_ln_lf) smooth(400)
            gen trend_lf = exp(trend_ln_lf)
            order trend_lf, after(lf)

            label variable trend_ln_lf "Long-run trend of labor force ; using HP filter 400 (including mining)"
            label variable ln_lf "Log of labor force (including mining)"
            label variable trend_lf "Trend of labor force  (HP400) (including mining)"
            sum lf trend_lf ln_lf trend_ln_lf
            des lf trend_lf ln_lf trend_ln_lf
            *  tsline lf trend_lf if id == 1


        ** Compute annual growth rate of the labor force 
            sort districtID year
            xtset districtID year
            bysort districtID (year): gen lfG = (lf - lf[_n-1]) / lf[_n-1]
            label variable lfG  "Annual growth rate of the labor force (0<lfG<1) (including mining)"
            sum lf lfG if year != 2011  //  QUESTION: --> Can the labor force reduce in 85% in one year????? Probably yes because the labor force contains only the people who are currenly looking for a job
            des lf lfG
            *  tsline lfG if id == 1

        ** Compute annual growth rate of the trend labor force  
            sort districtID year
            xtset districtID year
            bysort districtID (year): gen trend_lfG = (trend_lf - trend_lf[_n-1]) / trend_lf[_n-1]
            label variable trend_lfG  "Annual growth rate of the trend labor force (including mining) (0<lfG<1)"
            drop if year == 2011
            sum trend_lfG lfG  
            des trend_lfG lfG
            *  tsline trend_lfG lfG if id == 1
        
        ** For the Solow model: Compute adjusted (1+) log of labor force growth rates
            gen ln_ngr = ln(1+lfG)
            gen ln_trend_ngr  = ln(1+trend_lfG)
            sum ln_trend_ngr ln_ngr
            
            label variable ln_ngr  "Log of adjusted of labor force growth"
            label variable ln_trend_ngr "Log of adjusted trend of labor force growth"


    ** Compute GDP2 per worker and its trend
    gen GDP2pw = GDP2/lf
    gen trend_GDP2pw  = trend_GDP2/trend_lf
    
    gen ln_GDP2pw = ln(GDP2pw)
    gen ln_trend_GDP2pw = ln(trend_GDP2pw)
    gen ln_GDP2pw10000 = ln(10000*GDP2pw)  // To avoid negative values, we multiply by 10,0000
    gen ln_trend_GDP2pw10000 = ln(10000*trend_GDP2pw)  // To avoid negative values, we multiply by 10,0000

    sum GDP2 trend_GDP2 lf trend_lf GDP2pw trend_GDP2pw ln_GDP2pw ln_GDP2pw10000 ln_trend_GDP2pw  ln_trend_GDP2pw10000

    label variable GDP2pw "GDP2 per worker (including mining)"
    label variable trend_GDP2pw "Trend GDP2 per worker (including mining)"
    label variable ln_GDP2pw "Log GDP2 per worker (including mining)"
    label variable ln_trend_GDP2pw "Log trend GDP2 per worker (including mining)"

    ** Compute NTL per worker and its trend
    gen NTLpw = NTL/lf
    gen trend_NTLpw  = trend_NTL/trend_lf

    gen ln_NTLpw = ln(NTLpw)
    gen ln_trend_NTLpw = ln(trend_NTLpw)
    gen ln_NTLpw10000 = ln(10000*NTLpw) // To avoid negative values, we multiply by 10,0000
    gen ln_trend_NTLpw10000 = ln(10000*trend_NTLpw) // To avoid negative values, we multiply by 10,0000

    sum NTL trend_NTL lf trend_lf NTLpw trend_NTLpw ln_NTLpw10000 ln_NTLpw ln_trend_NTLpw ln_trend_NTLpw10000

    label variable NTLpw "NTL per worker"
    label variable trend_NTLpw "Trend NTL per worker"
    label variable ln_NTLpw "Log NTL per worker"
    label variable ln_trend_NTLpw "Log trend NTL per worker"

    ** Merge with spatial lag (Queen structure of a Thiessen Polygon) of ln_NTLpw10000
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_Wln_NTLpw10000_usingTPqueen.dta"
    drop _merge
    label variable Wln_NTLpw10000 "Spatial lag (TPqueen) of ln_NTLpw10000"
    sum Wln_NTLpw10000 ln_NTLpw10000
    des Wln_NTLpw10000 ln_NTLpw10000


    ** Merge with population data
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_pop118.dta"
    drop _merge
    label variable pop "Number of people. Source: BPS, based on the census in 2015 and projectected for the other years"
    sum pop
    des pop

        ** Compute annual growth rate of the population
        sort districtID year
        xtset districtID year
        bysort districtID (year): gen popG = (pop - pop[_n-1]) / pop[_n-1]
        label variable popG  "Annual growth rate of the population (0<popG<1)"
        drop if year == 2011
        sum pop popG
        des pop popG



    ** Merge with terciary education data
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_tert.dta"
    drop _merge

    ** CORRECTION OF THE 2016 IMPUTATION (2026-12-04) ------------------------------------------
    ** As for the labour force: 2016 is imputed as the mean of 2015 and 2017 for 113 districts, but
    ** not for the same five districts: Kepulauan Seribu (3101), Bangkalan (3526), Sampang (3527),
    ** Pamekasan (3528) and Sumenep (3529). Apply the same rule to these five.
    sort districtID year
    by districtID (year): assert year[_n-1] == 2015 & year[_n+1] == 2017 if year == 2016
    by districtID (year): replace tert = (tert[_n-1] + tert[_n+1]) / 2 if year == 2016 & inlist(districtID, 3101, 3526, 3527, 3528, 3529)
    by districtID (year): assert abs(tert / ((tert[_n-1] + tert[_n+1]) / 2) - 1) < 1e-5 if year == 2016
    ** ----------------------------------------------------------------------------------------
    drop if year == 2011    
    label variable tert "Share of Tertiary Educated Labour Force. Source: BPS"
    sum tert
    des tert

        ** Compute long-run trend of tertiary education share 
            sort districtID year
            xtset districtID year
            gen ln_tert = ln(tert)
            pfilter ln_tert, method(hp) trend(trend_ln_tert) smooth(400)
            gen trend_tert = exp(trend_ln_tert)
            order trend_tert, after(tert)

            label variable trend_ln_tert "Long-run trend of tertiary education share; using HP filter 400"
            label variable ln_tert "Log of tertiary education share"
            label variable trend_tert "Trend of tertiary education share (HP400)"
            sum tert trend_tert ln_tert trend_ln_tert
            des tert trend_tert ln_tert trend_ln_tert
            *  tsline tert trend_tert if id == 1

    ** Merge with district area
    drop area
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_area_district.dta"
    drop _merge
    drop if year == 2011
    label variable area_district "Area of district in KM2"
    des area_district
    sum area_district

    ** Merge with province area
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_area_prov.dta"
    drop _merge
    drop if year == 2011
    drop district_name
    label variable area_prov "Area of province in KM2"
    des area_prov
    sum area_prov

    ** Merge with district number
    sort districtID year
    merge 1:1 districtID year using "../data/dta_files/java_district_number.dta"
    drop _merge
    drop if year == 2011
    drop district_name
    label variable ndist "Number of districts in each province"
    des ndist
    sum ndist
	
	** Merge with Provincial GDP per worker
    sort districtID year
    merge m:1 province year using "../data/dta_files/java_gdppwprov.dta"
    drop _merge
    drop if year == 2011
    label variable GDP2provpw 			"Provincial GDP2 per worker (including mining)"
	label variable GDP2provpw10000 		"Provincial GDP2 per worker (including mining; times 10k)"
	label variable ln_GDP2provpw 		"Log Provincial GDP2 per worker (including mining)"
	label variable ln_GDP2provpw10000 	"Log Provincial GDP2 per worker (including mining; times 10k)"
    des GDP2provpw GDP2provpw10000 ln_GDP2provpw ln_GDP2provpw10000
    sum GDP2provpw GDP2provpw10000 ln_GDP2provpw ln_GDP2provpw10000

    order district, after(districtID)
    sort districtID year
    order province, after(district)

    ** Merge with POLY_ID ---> OK
    sort districtID year
    merge m:1 districtID using "../data/dta_files/java118_POLY_ID.dta"
    drop _merge
    order POLY_ID, after(districtID)


    ** Add labels to variables
label variable district "District name"
label variable ln_GDP2pw10000 "Log (GDP (including mining) per worker * 10,000)"
label variable ln_trend_GDP2pw10000 "Log  trend (GDP (including mining) per worker * 10,000)"
label variable ln_NTLpw10000 "Log (NTL per worker * 10,000)"
label variable ln_trend_NTLpw10000 "Log  trend (NTL per worker * 10,000)"    


    ** X. Save dataset
    describe 
    sum 
    save "../data/java118_NEW.dta", replace
    *export delimited "../data/java188_NEW.csv", replace

    ** Reshape to wide
    *reshape wide sat-tert, i(districtID district province area) j(year)


    ** 99. Close log file
    log close

    **====================END==============================
    