/* Adapted from cm/binary/cm_binary.sas + cm/binary/parms_binary.sas
   (wagseatsalot/baseline-odds-simulation).
   Reproduces the parameter datalines from parms_binary.sas verbatim, then runs
   the pi-parameterization (quadratic-equation solve for pi11) and the cohort
   simulation DATA step exactly as %cm_binary defines them, scaled down to a
   small number of trials/clusters so the bundle runs fast. */

* verbatim datalines from cm/binary/parms_binary.sas;
data parms;
  input pz pc theta lambda0 or_z or_c;
  cards;
 .5 .3 2 0.4925 1 1
 .5 .3 2 0.3411 2 1
 .5 .3 2 0.2265 4 1
run;

* scaled-down simulation sizing (real driver.sas uses n=1000 ntrials=1000);
%let n=100;
%let clustsize=10;
%let ntrials=20;

proc sql noprint;
  select count(*)
    into :nruns
    from parms;
quit;

%put There will be &nruns runs;

%macro cm_binary;
%do run_nm = 1 %to &nruns;
data _null_;
  run_nm = &run_nm;
  set parms point=run_nm;
  call symput('lambda0',trim(left(put(lambda0,12.3))));
  call symput('pz',trim(left(put(pz,12.3))));
  call symput('pc',trim(left(put(pc,12.3))));
  call symput('theta',trim(left(put(theta,12.3))));
  call symput('or_z',trim(left(put(or_z,12.3))));
  call symput('or_c',trim(left(put(or_c,12.3))));

  a = theta -1;
  b = -(1 + (pz + pc)*(theta-1));
  c = theta*pz*pc;

  if a = 0 then pi11 = pz*pc;
  else do;
    disc = b*b - 4*a*c;
    if disc lt 0 then do; put 'This combo of parameters doesn''t work, discriminant <0 '
     theta= pz= pc= disc=;  abort; end;

    plusroot = (-b + sqrt(disc))/(2*a);
    minusroot = (-b - sqrt(disc))/(2*a);
    if 0 le plusroot le 1 then pi11 = plusroot;
    if 0 le minusroot le 1 then pi11 = minusroot;
    if not ((0 le plusroot le 1) or (0 le minusroot le 1)) then do;
    put 'Neither solution is between zero and 1 ' theta= pz= pc= plusroot= minusroot=;
	abort;
	end;
  end;
  pi10 = pz - pi11;
  pi01 = pc - pi11;
  pi00 = theta*pi01*pi10/pi11;

  call symput('pi11',trim(left(put(pi11,12.3))));
  call symput('pi10',trim(left(put(pi10,12.3))));
  call symput('pi01',trim(left(put(pi01,12.3))));
  call symput('pi00',trim(left(put(pi00,12.3))));

stop;
run;
  %put pi00=&pi00  pi10=&pi10  pi01=&pi01  pi11=&pi11;

%let simparms =&lambda0 &pz &pc &theta &or_z &or_c;

data cohort (keep=trial cluster clustval c z d rand);
  retain lambda0 &lambda0 or_z &or_z pi00 &pi00
      pi10 &pi10  pi01 &pi01  pi11 &pi11;

if _n_ eq 1 then do;
  pc1 = .9;
  pc0 = .1;
  end;

  do trial = 1 to &ntrials;
  do cluster = 1 to &n/&clustsize;
     clustval = ranuni(0) le &pc;
   do i = 1 to &clustsize;
     if clustval eq 0 then z = ranuni(0) le pi10/(pi10 + pi00);
     else z = ranuni(0) le pi11/(pi11 + pi01);
     if z eq 1 then c = ranuni(0) le pc1;
     else c = ranuni(0) le pc0;
     lambda = lambda0*or_z**z;
     p = lambda/(1+lambda);
     d = ranuni(0) le p;
     rand = ranuni(0);
    output;
    end;
    end;
    end;
  length d 3;
run;

proc summary data=cohort;
  by trial;
  output out=cases sum(d)=totcases;
  run;

proc sql noprint;
  select mean(totcases)
    into :meancases
    from cases;
quit;

%put run &run_nm: meancases=&meancases;

proc means data=cohort n mean;
  var c z d;
  title "Run &run_nm: lambda0=&lambda0 or_z=&or_z pz=&pz pc=&pc";
run;

%end;
%mend;

options nomprint;
%cm_binary;
