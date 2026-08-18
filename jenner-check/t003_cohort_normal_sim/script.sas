/* Adapted from cm/normal/cm_normal.sas (wagseatsalot/baseline-odds-simulation).
   %cm_normal's continuous-covariate cohort simulation (clustered normal
   covariate via rand('normal'), counter-matching indicator c = (z>=0), and
   the disease-status draw), scaled down to a small number of trials/clusters.
   cm/normal/driver.sas references a parms_normal.sas that isn't in the repo,
   so lambda0/rho2/or_z below are set directly, matching the shape %cm_normal
   expects (baseline odds, cluster intra-correlation, and the z-effect odds
   ratio over the upper/lower 5th percentile used elsewhere in the paper). */

%let lambda0 = 0.4925;
%let rho2 = 0.3;
%let or_z = 2;
%let n = 100;
%let clustsize = 5;
%let ntrials = 20;

%macro cm_normal;
options noxwait;

%let simparms = &rho2 &lambda0 &or_z;

* counter-matching variable c indicates if z >=0;
data cohort (keep=trial cluster c z d rand);
  retain lambda0 &lambda0 or_z &or_z;
* or_z is the or over upper 5th percentile to lower 5th percentile;
  or_z_sd =  exp(log(or_z)/4);

  do trial = 1 to &ntrials;
  do cluster = 1 to &n/&clustsize;
     clustmean = rand('normal')*sqrt(&rho2);
   do i = 1 to &clustsize;
     z = clustmean + rand('normal')*sqrt(1-&rho2);
	 c = z ge 0;
     lambda = lambda0*or_z_sd**z;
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
  where c eq 0;
  var d cluster;
  output out=cohcstr0 (drop=_freq_ _type_) sum(d)=_ncases0 n(cluster)=_ntotss0;
  by trial cluster;
  run;
proc summary data=cohort;
  where c eq 1;
  var d cluster;
  output out=cohcstr1 (drop=_freq_ _type_) sum(d)=_ncases1 n(cluster)=_ntotss1;
  by trial cluster;
  run;
data clustinfo (keep=trial cluster triclust _ncases0 _ncases1 _ntotss0 _ntotss1  _totcases _ntot);
  merge cohcstr0 (in=in0) cohcstr1 (in=in1);
  by trial cluster;
  triclust = trial + cluster/1000;
  if not in0 then do; _ncases0 = 0; _ntotss0 = 0; end;
  if not in1 then do; _ncases1 = 0; _ntotss1 = 0; end;
  _ntot = _ntotss0+_ntotss1;
  _totcases = _ncases0+ _ncases1;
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

%put meancases=&meancases;

proc means data=cohort n mean std;
  var c z d;
run;

proc print data=clustinfo (obs=10);
  title "First 10 cluster summaries (cm/normal cohort simulation)";
run;

%mend;

options nomprint;
%cm_normal;
