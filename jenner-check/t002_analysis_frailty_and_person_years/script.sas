/* environment: the original reads in.covariates_cohort_VE_CR from a restricted libname; a small mock cohort with the same variable names is built here instead */
%let infile = covariates_cohort_VE_CR;
%let update_date=%sysfunc(today(), date9.); 
%put &update_date;

*** Follow up;
%let fu_end='31Jan2023'd;

*** Study arms;
%let exp=Bivalent;
%let unexp=Unvac;



data covariates_cohort_VE_CR;
  length ARM $8 sex $6 cohort $8 race_eth $20 age_grp $9 VA_grp $5 BMI_grp $6 charlson_wt $2;
  format index_date dod memb_stop post_vacdt covid_infec_all_date covid_infec_edu_date covid_hosp_adate date9.;
  do i = 1 to 60;
    mrn = 1000 + i;
    ARM = ifc(mod(i,2)=0, "&exp", "&unexp");
    cohort = 'VE';
    sex = ifc(mod(i,3)=0, 'Male', 'Female');
    age = 20 + mod(i*7, 70);
    age_grp = ifc(age<45,'18-44 yo',ifc(age<65,'45-64 yo','65+ yo'));
    race_eth = scan('Hispanic|Non-Hispanic White|Non-Hispanic Black|Non-Hispanic Asian|Other/Unknown', 1+mod(i,5), '|');
    VA_grp = scan('0|1-4|5-10|11+', 1+mod(i,4), '|');
    BMI = 18 + mod(i*3, 22);
    BMI_grp = ifc(BMI<25,'<25',ifc(BMI<30,'25-29','>=30'));
    charlson_wt = scan('0|1|2|3+', 1+mod(i,4), '|');
    Frailty_index = 0.02 + mod(i*13, 31)/100;
    index_date = '01Sep2022'd + mod(i,30);
    dod = .;  if mod(i,17)=0 then dod = '15Dec2022'd + mod(i,20);
    memb_stop = '31Dec2023'd;
    post_vacdt = '31Dec2023'd;
    covid_infec_all = (mod(i,7)=0);
    covid_infec_all_date = ifn(covid_infec_all, '20Oct2022'd + mod(i,60), '31Dec2023'd);
    covid_infec_edu = (mod(i,9)=0);
    covid_infec_edu_date = ifn(covid_infec_edu, '25Oct2022'd + mod(i,60), '31Dec2023'd);
    covid_hosp = (mod(i,11)=0);
    covid_hosp_adate = ifn(covid_hosp, '01Nov2022'd + mod(i,50), '31Dec2023'd);
    covid_hosp_death = (mod(i,29)=0);
    output;
  end;
  drop i;
run;

* Prepare data;
    proc univariate data=&infile plot; 
    var Frailty_index;
    ods output Quantiles=Qs;
    run;
    proc sql; 
    select estimate into: Q1 from Qs where quantile='25% Q1';
    select estimate into: Q2 from Qs where quantile='50% Median';
    select estimate into: Q3 from Qs where quantile='75% Q3';
    quit;
    data data_baseline; set &infile;
    * Create frailty category based on top qualtile;
        if Frailty_index >=&Q3 then Frailty=4;
        else if Frailty_index >=&Q2 then Frailty=3;
        else if Frailty_index >=&Q1 then Frailty=2;
        else Frailty=1;
    * Adjust variable format and create new variables for stddiff macro;
        ARM_n=(ARM="&exp"); 
        sex_n=(sex='Male');
    run; 

** Prepare data;
    *The person-years will be the time from 14 days after the index date to the date of the event of interest, 
      death, disenrollment (allowing for a 31-day gap), end of follow-up of analysis, or 
      receipt of a dose of any COVID-19 vaccine, whichever comes first.;

* Prepare data for analysis;
    data data_analysis; set data_baseline;
    * Calculate person year for Cox models;
		py_infec_all=(min(covid_infec_all_date, dod, memb_stop-1, &FU_end, post_vacdt)-(index_date+14)+1)/365.25; 
		py_infec_edu=(min(covid_infec_edu_date, dod, memb_stop-1, &FU_end, post_vacdt)-(index_date+14)+1)/365.25;
        py_hosp=(min(covid_hosp_adate, dod, memb_stop-1, &FU_end, post_vacdt)-(index_date+14)+1)/365.25;
        py_dead=(min(dod, memb_stop-1, &FU_end, post_vacdt)-(index_date+14)+1)/365.25;
    * Calculate person months for KM-plots;
		py_infec_all_mons=py_infec_all*12;
		py_infec_edu_mons=py_infec_edu*12;
        py_hosp_mons=py_hosp*12;
        py_dead_mons=py_dead*12;
    * Calculate log person year for incidence rate calculation in macro;
		lpy_infec_all=log(py_infec_all);
		lpy_infec_edu=log(py_infec_edu);
        lpy_hosp=log(py_hosp);
        lpy_dead=log(py_dead);
    * Specify competing risk;
        covid_infec_all_comp=covid_infec_all; if (dod-(index_date+14)+1)/365.25=py_infec_all and covid_infec_all=0 then covid_infec_all_comp=2;
        covid_infec_edu_comp=covid_infec_edu; if (dod-(index_date+14)+1)/365.25=py_infec_edu and covid_infec_edu=0 then covid_infec_edu_comp=2;
        covid_hosp_comp=covid_hosp; if (dod-(index_date+14)+1)/365.25=py_hosp and covid_hosp=0 then covid_hosp_comp=2;
        covid_hosp_death_comp=covid_hosp_death; if (dod-(index_date+14)+1)/365.25=py_dead and covid_hosp_death=0 then covid_hosp_death_comp=2;
	* Collapse vars for convergence issues;
		race_eth_comb4 = race_eth; if race_eth in ('Non-Hispanic Black','Other/Unknown') then race_eth_comb4='Other/Unknown';
		race_eth_comb3 = race_eth; if race_eth in ('Non-Hispanic Asian','Non-Hispanic Black','Other/Unknown') then race_eth_comb3='Other/Unknown';
		if race_eth='Hispanic' then hispanic='Yes'; else hispanic='No';
		age_grp_comb4 = age_grp; if age_grp in ('6-17 yo','18-44 yo') then age_grp_comb4='6-44 yo';
		age_grp_comb3 = age_grp; if age_grp in ('6-17 yo','18-44 yo','45-64 yo') then age_grp_comb3='<65 yo';
		VA_grp_comb3 = VA_grp; if VA_grp in ('0','1-4') then VA_grp_comb3='0-4';
		VA_grp_comb2 = VA_grp; if VA_grp in ('0','1-4','5-10') then VA_grp_comb2='0-10';
		BMI_grp_comb5 = BMI_grp; if BMI>=30 then BMI_grp_comb5='>=30';
		BMI_grp_comb4 = BMI_grp_comb5; if .<BMI<25 then BMI_grp_comb4='<25';
		if frailty in (3,4) then frailty_comb2='Q3/Q4'; else frailty_comb2='Q1/Q2';
		charlson_wt_comb2 = charlson_wt; if charlson_wt in ('0','1') then charlson_wt_comb2='0-1';
    run;

proc means data=data_analysis n mean min max;
  var py_hosp py_infec_all py_dead;
run;
