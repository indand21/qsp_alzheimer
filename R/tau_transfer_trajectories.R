# Time courses behind manuscript Figure 3 and Additional file 1 Figure S2.
# Run from the repository root after a completed analysis run:
#   Rscript R/tau_transfer_trajectories.R reference_results
# The script reads the fitted parameters of that run (model_parameters.csv and
# calibration_diagnostics.csv) and writes three tables into the same directory:
#   tau_transfer_trajectories.csv  representative TRAILBLAZER-ALZ 2 profile, donanemab
#                                  alone and with etalanetug at brain transfer 0, 0.5, 1
#   study103_fluid_tau.csv         CSF-linked tau during the Study 103 dosing to week 108
#   study103_week108_check.csv     week-108 pTau217 reduction, not used in fitting, with the
#                                  dose after week 36 at 4,500 mg (as reported) or 3,000 mg
suppressPackageStartupMessages({ library(mrgsolve); library(dplyr) })
args <- commandArgs(trailingOnly = TRUE)
run_dir <- if (length(args)) args[1] else "reference_results"
WEEKS_SIM <- 76
source("R/03_dosing_regimens.R", encoding = "unknown")
hour_week <- 168

mod <- mcode_cache("ad_reviewed", paste(readLines("R/reviewed_model.cpp"), collapse = "\n"),
                   soloc = tempdir())
fitted <- read.csv(file.path(run_dir, "model_parameters.csv"))
mod <- param(mod, as.list(setNames(fitted$value, fitted$parameter)))
stop_week <- read.csv(file.path(run_dir, "calibration_diagnostics.csv"))$representative_stop_week

# The same baseline profile and donanemab schedule as R/reviewed_analysis.R.
profile <- function(plaque=100, tau_mult=1) {
  mic <- 1.25*plaque^2/(50^2+plaque^2)
  cyt <- 1.2*mic*(1-0.5/3)
  production <- tau_mult*(0.000004*plaque+0.000030*cyt)
  list(Plaque_init=plaque,Mic_init=mic,Cyt_init=cyt,pTau_init=production/0.00043,
       k_tau_plaque=tau_mult*0.000004,k_tau_inflam=tau_mult*0.000030)
}
dona <- function(until) {
  weeks <- seq(0,until-1,by=4)
  dose <- ifelse(weeks<12,700,1400)
  ev(amt=dose,cmt=1,time=weeks*hour_week,rate=dose)
}
simulate <- function(events, weeks, p, m=mod) {
  as_tibble(mrgsim(ev(param(m,p),events),end=weeks*hour_week,delta=hour_week,
                   obsonly=TRUE,atol=1e-8,rtol=1e-8,maxsteps=50000))
}

tb <- profile(mean(c(103.5,101.6)))
arms <- list(
  list(arm="Donanemab", transfer=NA_real_, events=dona(stop_week)),
  list(arm="Donanemab plus etalanetug", transfer=0, events=c(dona(stop_week),make_ev_e2814(76))),
  list(arm="Donanemab plus etalanetug", transfer=0.5, events=c(dona(stop_week),make_ev_e2814(76))),
  list(arm="Donanemab plus etalanetug", transfer=1, events=c(dona(stop_week),make_ev_e2814(76))))
trajectories <- bind_rows(lapply(arms, function(a) {
  u <- if (is.na(a$transfer)) 1 else a$transfer
  simulate(a$events, 76, tb, param(mod, tau_transfer=u)) %>%
    transmute(arm=a$arm, tau_transfer=a$transfer, week=time/hour_week,
              fluid_tau=FluidTau/tb$pTau_init, brain_soluble_tau=BrainSol/tb$pTau_init,
              tissue_tau=TissueTau/tb$pTau_init, plaque=Plaque,
              plaque_years=PlaqueYears, tau_years=TauYears, cytokine_years=CytYears)
}))
readr::write_csv(trajectories, file.path(run_dir, "tau_transfer_trajectories.csv"))

# Study 103 cohort A: three infusions each at 750, 1,500 and 3,000 mg every four weeks
# (the fitted period, to week 36), then 4,500 mg every four weeks as 2-hour infusions
# through week 104. Doses after week 36 do not change the fitted week-12 and week-36 values.
# Individual dosing after week 36 was not reported, so the week-108 check is repeated with
# the dose held at 3,000 mg.
study103_events <- function(late_mg) {
  weeks <- seq(0, 104, 4)
  amt <- c(rep(c(750,1500,3000),each=3), rep(late_mg, length(weeks) - 9))
  hours <- ifelse(amt == 4500, 2, 1)
  ev(amt=amt,rate=amt/hours,cmt=7,time=weeks*hour_week)
}
base <- profile()
study103 <- simulate(study103_events(4500), 108, base) %>%
  transmute(week=time/hour_week, fluid_tau=FluidTau/base$pTau_init,
            etalanetug_mg_per_l=CpE)
readr::write_csv(study103, file.path(run_dir, "study103_fluid_tau.csv"))
# Published week-108 mean reduction in CSF pTau217 (n = 2), held out from the fit.
at_3000 <- simulate(study103_events(3000), 108, base)
week108 <- tibble(late_dose_mg=c(4500, 3000), week=108, n=2, observed=0.579,
                  model=c(1 - study103$fluid_tau[study103$week == 108],
                          1 - at_3000$FluidTau[at_3000$time == 108*hour_week]/base$pTau_init))
readr::write_csv(week108, file.path(run_dir, "study103_week108_check.csv"))
cat("Wrote tau_transfer_trajectories.csv, study103_fluid_tau.csv and study103_week108_check.csv to",
    run_dir, "\n")
