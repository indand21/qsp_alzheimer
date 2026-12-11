# Run from the project root with Rscript R/reviewed_analysis.R.
# Each successful run saves its parameters, input targets and results together.
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
WEEKS_SIM <- 76
source("R/03_dosing_regimens.R", encoding = "unknown")
base_dir <- file.path("results", "reviewed_analysis")
dir.create(base_dir, showWarnings = FALSE, recursive = TRUE)
final_dir <- tempfile("run-", tmpdir = base_dir)
out_dir <- paste0(final_dir, ".partial")
stopifnot(dir.create(out_dir))
save_csv <- function(x, file) readr::write_csv(x, file.path(out_dir, file))
mod <- mcode_cache("ad_reviewed", paste(readLines("R/reviewed_model.cpp"), collapse = "\n"),
                   soloc = tempdir())
hour_week <- 168
# Solve the two-compartment characteristic equation for intercompartmental clearance.
q_from_terminal <- function(cl, vc, vp, hours) {
  b <- log(2)/hours
  q <- b * vp * (cl - b*vc) / (cl - b*(vc+vp))
  stopifnot(q > 0)
  q
}
terminal <- function(cl, vc, vp, q) {
  rates <- eigen(matrix(c((cl+q)/vc,-q/vc,-q/vp,q/vp),2), only.values=TRUE)$values
  log(2)/min(Re(rates))
}
# Sitagliptin free-base molecular weight 407.31 g/mol. Fit the label's
# AUC, peak, Vss and terminal half-life at fixed oral F and absorption rate.
cl_s <- 87/(8.52*0.40731)
oral_conc <- function(vc, times) {
  vp <- 198-vc
  q <- q_from_terminal(cl_s, vc, vp, 12.4)
  a <- matrix(c(-1.5,1.5,0, 0,-(cl_s+q)/vc,q/vc, 0,q/vp,-q/vp),3)
  e <- eigen(a)
  coeff <- e$vectors[2,] * solve(e$vectors,c(87,0,0))
  as.numeric(Re(exp(outer(times,e$values)) %*% coeff))/vc
}
peak_s <- function(vc) optimize(function(t) oral_conc(vc,t), c(0.01,8),
                                 maximum=TRUE)$objective
vc_s <- uniroot(function(vc) peak_s(vc)-0.95*0.40731,c(60,197.9))$root
pk <- c(CL_d=0.0255,V1_d=3.36,V2_d=4.83,
        Q_d=q_from_terminal(0.0255,3.36,4.83,12.1*24),
        CL_l=0.370/24,V_l=3.24,CL_e=0.068,V1_e=1500/83.9,V2_e=12,
        Q_e=q_from_terminal(0.068,1500/83.9,12,20.6*24),
        F_s=0.87,ka_s=1.5,CL_s=cl_s,V_s=vc_s,Vp_s=198-vc_s,
        Q_s=q_from_terminal(cl_s,vc_s,198-vc_s,12.4))
mod <- param(mod, as.list(pk))
profile <- function(plaque=100, tau_mult=1) {
  mic <- 1.25*plaque^2/(50^2+plaque^2)
  cyt <- 1.2*mic*(1-0.5/3)
  production <- tau_mult*(0.000004*plaque+0.000030*cyt)
  list(Plaque_init=plaque,Mic_init=mic,Cyt_init=cyt,pTau_init=production/0.00043,
       k_tau_plaque=tau_mult*0.000004,k_tau_inflam=tau_mult*0.000030)
}
simulate <- function(events, weeks, p=profile(), m=mod, step=weeks, subjects=NULL) {
  m <- param(m,p)
  if (!is.null(subjects)) m <- idata_set(m,subjects)
  as_tibble(mrgsim(ev(m,events),end=weeks*hour_week,delta=step*hour_week,
                    obsonly=TRUE,atol=1e-8,rtol=1e-8,maxsteps=50000))
}
last_at <- function(x,week) filter(x, near(time,week*hour_week))
pbo <- ev(amt=0,cmt=1)
dona <- function(until) {
  weeks <- seq(0,until-1,by=4)
  dose <- ifelse(weeks<12,700,1400)
  ev(amt=dose,cmt=1,time=weeks*hour_week,rate=dose)
}
stop_rule <- function(p24,p52) ifelse(p24<11,24,ifelse(p52<11 | (p24<25 & p52<25),52,76))
stopifnot(identical(stop_rule(c(10,11,25,30),c(30,24,24,10)),c(24,52,76,52)))
# Predictive checks distinguish label constraints and independent measurements.
s_pk <- simulate(ev(amt=100,cmt=3),1,step=0.025/hour_week)
e_pk <- simulate(ev(amt=1500,rate=1500,cmt=7),4,step=0.25/hour_week)
integrate_trap <- function(t,y) sum(diff(t)*(head(y,-1)+tail(y,-1))/2)
s_day <- filter(simulate(make_ev_sitagliptin(2),2,step=0.1/hour_week), time>=312)
pk_check <- tibble(quantity=c("Donanemab half-life (d)","Lecanemab half-life (d)",
 "Etalanetug half-life (d)","Sitagliptin half-life (h)","Sitagliptin AUC (uM*h)",
 "Sitagliptin Cmax (uM)","Etalanetug first 1500 mg Cmax (mg/L)",
 "Etalanetug first 1500 mg AUC to 672 h (mg*h/L)","GLP-1 trough fold","GLP-1 peak fold"),
 observed=c(12.1,NA,20.6,12.4,8.52,0.95,83.9,12800,NA,NA),
 predicted=c(terminal(pk["CL_d"],pk["V1_d"],pk["V2_d"],pk["Q_d"])/24,
 log(2)*pk["V_l"]/pk["CL_l"]/24,terminal(pk["CL_e"],pk["V1_e"],pk["V2_e"],pk["Q_e"])/24,
 terminal(cl_s,vc_s,198-vc_s,pk["Q_s"]),integrate_trap(s_pk$time,s_pk$CpS)/0.40731,
 max(s_pk$CpS)/0.40731,max(e_pk$CpE),integrate_trap(e_pk$time,e_pk$CpE),
 min(s_day$GLP1),max(s_day$GLP1)))
stopifnot(abs(pk_check$predicted[5]-8.52)<0.02,abs(pk_check$predicted[6]-0.95)<0.002)
save_csv(pk_check,"pk_checks.csv")
# Anchor amyloid clearance to a phase 2 treated-arm mean, keeping phase 3
# eligibility proportions at weeks 24 and 52 out of all parameter fits.
phase2 <- profile(107.6)
pet_fit <- function(emax) {
  m <- param(mod,Emax_dona=emax)
  last_at(simulate(dona(24),24,phase2,m),24)$Plaque-37.1
}
dona_rate <- uniroot(pet_fit,c(0.00001,0.002),tol=1e-11)$root
mod <- param(mod,Emax_dona=dona_rate)
e_amt <- rep(c(750,1500,3000),each=3)
e103 <- ev(amt=e_amt,rate=e_amt,cmt=7,time=seq(0,32,4)*hour_week)
fluid_at <- function(rate) {
  obs <- simulate(e103,36,m=param(mod,Emax_e2814=rate),step=12)
  1-obs$FluidTau[match(c(12,36)*hour_week,obs$time)]/profile()$pTau_init
}
target <- c(0.304,0.486)
tau_rate <- optimize(function(x) sum((fluid_at(x)-target)^2),c(0,0.004),tol=1e-10)$minimum
mod <- param(mod,Emax_e2814=tau_rate)
save_csv(tibble(week=c(12,36),n=c(7,5),observed=target,model=fluid_at(tau_rate)),
         "fluid_biomarker_fit.csv")
save_csv(tibble(parameter=names(unlist(param(mod))),value=as.numeric(unlist(param(mod)))),
         "model_parameters.csv")
tb <- profile(mean(c(103.5,101.6)))
cla <- profile(mean(c(77.92,75.03)))
cont <- simulate(dona(76),76,tb,step=4)
stop_tb <- stop_rule(last_at(cont,24)$Plaque,last_at(cont,52)$Plaque)
ed <- make_ev_e2814(76)
si <- make_ev_sitagliptin(76)
reg <- list(Placebo=pbo,Donanemab=dona(stop_tb),Double=c(dona(stop_tb),ed),
            Triple=c(dona(stop_tb),ed,si))
tb_traj <- bind_rows(lapply(reg,simulate,weeks=76,p=tb,step=1),.id="arm")
# Assumed nonnegative weights on three integrated burdens. Equal endpoint
# calibration makes sensitivity to the assumed split directly comparable.
maps <- rbind(Primary=c(0.55,0.30,0.15),Plaque_emphasis=c(0.75,0.10,0.15),
              Tau_emphasis=c(0.35,0.50,0.15),Amyloid_only=c(1,0,0))
colnames(maps) <- c("PlaqueYears","TauYears","CytYears")
burden <- function(x,w) as.numeric(as.matrix(x[,names(w)]) %*% w)
tb_end <- last_at(tb_traj,76)
fit_map <- function(w) {
  b <- burden(tb_end,w)
  scale <- 0.70/(b[1]-b[2])
  background <- (2.42-scale*b[1])/(76/52)
  c(scale=scale,background=background)
}
coefs <- t(apply(maps,1,fit_map))
stopifnot(all(coefs>0))
score <- function(x,name="Primary",bg=coefs[name,"background"]) {
  bg*x$time/(hour_week*52)+coefs[name,"scale"]*burden(x,maps[name,])
}
write_maps <- tibble(mapping=rownames(maps),plaque=maps[,1],tissue_tau=maps[,2],
                     inflammation=maps[,3],scale=coefs[,1],background_per_year=coefs[,2])
save_csv(write_maps,"clinical_parameters.csv")
visits <- c(12,26,38,52,64,78)
cla_traj <- bind_rows(Placebo=simulate(pbo,78,cla,step=1),
                      Lecanemab=simulate(make_ev_lecanemab(78),78,cla,step=1),.id="arm")
check_cla <- filter(cla_traj,(time/hour_week) %in% visits) %>%
  mutate(observed=c(.364,.626,.824,1.169,1.408,1.66,.296,.454,.595,.802,1.018,1.21))
gr <- bind_rows(GRADUATE_I=last_at(simulate(pbo,116,profile(96.07)),116),
                GRADUATE_II=last_at(simulate(pbo,116,profile(90.70)),116),.id="study")
checks <- list()
contrasts <- list()
for (nm in rownames(maps)) {
  change <- score(tb_end,nm)
  stopifnot(max(abs(change[1:2]-c(2.42,1.72)))<1e-7)
  contrasts[[nm]] <- tibble(mapping=nm,arm=tb_end$arm,change=change,gain=lag(change)-change)
  direct <- score(check_cla,nm)
  shift <- (1.66-direct[6])/(78/52)
  checks[[nm]] <- bind_rows(
    tibble(study="Clarity AD",arm=check_cla$arm,week=check_cla$time/hour_week,
           observed=check_cla$observed,direct=direct,conditioned=direct+shift*check_cla$time/(52*hour_week)),
    tibble(study=gr$study,arm="Placebo",week=116,observed=c(3.65,3.01),direct=score(gr,nm),
           conditioned=NA_real_)) %>% mutate(mapping=nm)
}
checks <- bind_rows(checks)
contrasts <- bind_rows(contrasts)
save_csv(contrasts,"representative_addons.csv")
save_csv(checks,"clinical_checks.csv")
save_csv(bind_rows(tb_traj %>% mutate(study="TRAILBLAZER-ALZ 2",baseline=tb$Plaque_init),
                   cla_traj %>% mutate(study="Clarity AD",baseline=cla$Plaque_init)) %>%
           transmute(study,arm,week=time/hour_week,change_cdrsb=score(pick(everything())),
                     plaque_change=Plaque-baseline,fluid_tau=FluidTau,tissue_tau=TissueTau),
         "primary_trajectories.csv")
# Vary transfer to the central pathway while preserving peripheral target engagement.
scenario <- list()
for (u in c(0,0.5,1)) {
  dm <- param(mod,tau_transfer=u)
  d <- last_at(simulate(reg$Double,76,tb,dm),76)
  for (v in c(0,0.5,1)) {
    m <- param(dm,cns_transfer=v)
    tr <- last_at(simulate(reg$Triple,76,tb,m),76)
    scenario[[length(scenario)+1L]] <- tibble(tau_transfer=u,cns_transfer=v,
        e2814_gain=score(tb_end[2,])-score(d),sitagliptin_gain=score(d)-score(tr))
  }
}
scenario <- bind_rows(scenario)
stopifnot(max(abs(scenario$e2814_gain[scenario$tau_transfer==0]))<1e-5,
          max(abs(scenario$sitagliptin_gain[scenario$cns_transfer==0]))<1e-5,
          max(abs(contrasts$gain[contrasts$mapping=="Amyloid_only" &
                                contrasts$arm %in% c("Double","Triple")]))<1e-5)
save_csv(scenario,"transfer_scenarios.csv")
# Repeat endpoint calibration when changing the unmeasured tissue time scale and seed share.
kinetics <- list()
for (weeks in c(26,52,104)) {
  for (seed in c(0.25,0.5,0.75)) {
    m <- param(mod,tissue_half_weeks=weeks,seed_fraction=seed)
    arms <- bind_rows(lapply(reg,function(e) last_at(simulate(e,76,tb,m),76)))
    b <- burden(arms,maps["Primary",])
    scale <- 0.70/(b[1]-b[2])
    kinetics[[length(kinetics)+1L]] <- tibble(tissue_half_weeks=weeks,seed_fraction=seed,
           e2814_gain=scale*(b[2]-b[3]),sitagliptin_gain=scale*(b[3]-b[4]))
  }
}
save_csv(bind_rows(kinetics),"tissue_kinetics_sensitivity.csv")
set.seed(42)
n <- 300L
# Approximate phase 3 treated-arm baseline PET distribution with the 37 CL
# entry floor and published mean 103.5 and SD 34.5. This is a synthetic sample.
draw <- function(n) { z <- rnorm(n); as.numeric(scale(z)) }
sig <- sqrt(log1p((34.5/(103.5-37))^2))
plaque <- 37+(103.5-37)*exp(sig*draw(n)-sig^2/2)
subjects <- bind_rows(lapply(plaque,function(x) as.data.frame(profile(x))))
subjects$ID <- seq_len(n)
cl_draw <- draw(n)
vc_draw <- draw(n)
pd_draw <- draw(n)
subjects$CL_d <- pk["CL_d"]*exp(sqrt(log1p(0.249^2))*cl_draw)
subjects$V1_d <- pk["V1_d"]*exp(sqrt(log1p(0.187^2))*vc_draw)
scan_results <- list()
for (cv in c(0,0.35,0.60)) {
  cohort <- subjects
  cohort$Emax_dona <- dona_rate*exp(sqrt(log1p(cv^2))*pd_draw)
  sc <- simulate(dona(76),76,subjects=cohort,step=4)
  stops <- tibble(ID=cohort$ID,baseline_plaque=cohort$Plaque_init,
                  plaque24=last_at(sc,24)$Plaque,plaque52_if_continued=last_at(sc,52)$Plaque) %>%
    mutate(stop_week=stop_rule(plaque24,plaque52_if_continued),pd_cv=cv)
  scan_results[[length(scan_results)+1L]] <- stops
  if (cv==0.35) {
    paired_cohort <- cohort
    paired_cohort$stop_week <- stops$stop_week
  }
}
scans <- bind_rows(scan_results)
save_csv(scans,"pet_subjects.csv")
save_csv(scans %>% group_by(pd_cv) %>% summarise(n=n(),mean_baseline=mean(baseline_plaque),
  sd_baseline=sd(baseline_plaque),by24=mean(stop_week==24),by52=mean(stop_week<=52),
  observed_by24=0.17,observed_by52=0.47,.groups="drop"),"pet_stopping_checks.csv")
paired <- list()
for (cohort in split(paired_cohort,paired_cohort$stop_week)) {
  w <- cohort$stop_week[1]
  ids <- select(cohort,-stop_week)
  events <- list(Donanemab=dona(w),Double=c(dona(w),ed),Triple=c(dona(w),ed,si))
  by_arm <- lapply(events,function(e) {
    x <- last_at(simulate(e,76,subjects=ids),76)
    stopifnot(identical(as.integer(x$ID),as.integer(ids$ID)))
    score(x)
  })
  paired[[length(paired)+1L]] <- tibble(ID=ids$ID,stop_week=w,
    gain_e2814=by_arm$Donanemab-by_arm$Double,gain_sitagliptin=by_arm$Double-by_arm$Triple)
}
paired <- arrange(bind_rows(paired),ID)
stopifnot(nrow(paired)==n,!anyDuplicated(paired$ID),all(is.finite(as.matrix(paired))),
          all(diff(filter(tb_traj,arm=="Donanemab") %>% score())>=-1e-8))
save_csv(paired,"paired_addons.csv")
summ <- function(x) as.numeric(quantile(x,c(0.05,0.50,0.95)))
save_csv(tibble(quantile=c(.05,.5,.95),e2814=summ(paired$gain_e2814),
                sitagliptin=summ(paired$gain_sitagliptin)),"paired_summary.csv")
save_csv(tibble(representative_stop_week=stop_tb,phase2_fitted_pet=pet_fit(dona_rate)+37.1,
                share_background_placebo=coefs["Primary","background"]*(76/52)/2.42),
         "calibration_diagnostics.csv")
# Compare plausible etalanetug exposures after refitting the fluid marker at
# each exposure. Serum AUC at 1500 mg is an additional, held-out PK reference.
pk_sensitivity <- list()
for (factor_cl in c(0.8,1,1.3)) {
  cl <- unname(pk["CL_e"])*factor_cl
  q <- q_from_terminal(cl,pk["V1_e"],pk["V2_e"],20.6*24)
  m <- param(mod,list(CL_e=cl,Q_e=unname(q)))
  fluid <- function(rate) {
    x <- simulate(e103,36,m=param(m,Emax_e2814=rate),step=12)
    1-x$FluidTau[match(c(12,36)*hour_week,x$time)]/profile()$pTau_init
  }
  rate <- optimize(function(x) sum((fluid(x)-target)^2),c(0,0.004),tol=1e-10)$minimum
  out <- last_at(simulate(reg$Double,76,tb,param(m,Emax_e2814=rate)),76)
  epk <- simulate(ev(amt=1500,rate=1500,cmt=7),4,m=m,step=0.25/hour_week)
  pk_sensitivity[[length(pk_sensitivity)+1L]] <- tibble(clearance_multiplier=factor_cl,
     fitted_tau_rate=rate,auc_672=integrate_trap(epk$time,epk$CpE),
     e2814_gain=score(tb_end[2,])-score(out))
}
save_csv(bind_rows(pk_sensitivity),"etalanetug_pk_sensitivity.csv")
source("R/reviewed_figure.R")
plot_reviewed(out_dir,checks,contrasts)
capture.output(sessionInfo(),file=file.path(out_dir,"session_info.txt"))
inputs <- c("R/reviewed_analysis.R","R/reviewed_model.cpp","R/03_dosing_regimens.R","R/reviewed_figure.R")
save_csv(tibble(file=inputs,md5=unname(tools::md5sum(inputs))),"source_hashes.csv")
stopifnot(file.rename(out_dir,final_dir))
cat("Completed:",file.path(getwd(),final_dir),"\n")
