##############################################################################
# 03_dosing_regimens.R — Treatment arm event tables
# QSP Model: Multi-target Combination Therapy in Alzheimer's Disease
#
# Drugs:
#   Donanemab: IV Q4W (700 mg x3 loading, then 1400 mg)  -> CMT 1
#   Sitagliptin: 100 mg PO QD                             -> CMT 3
#   Lecanemab: 10 mg/kg (~750 mg for 75 kg) IV Q2W        -> CMT 5
#   E2814: 1500 mg IV Q4W                                 -> CMT 7
##############################################################################

Q4W_H  <- 4 * 7 * 24
Q2W_H  <- 2 * 7 * 24
QD_H   <- 24
INFUSION_DURATION <- 1

# --- Donanemab factory ---
make_ev_donanemab <- function(treatment_weeks = 72) {
  loading <- ev(amt = 700, cmt = 1, ii = Q4W_H, addl = 2,
                rate = 700 / INFUSION_DURATION, time = 0)
  n_maint <- max(0, floor((treatment_weeks - 12) / 4))
  maint <- ev(amt = 1400, cmt = 1, ii = Q4W_H, addl = max(0, n_maint - 1),
              rate = 1400 / INFUSION_DURATION, time = 3 * Q4W_H)
  c(loading, maint)
}

# --- Sitagliptin factory ---
make_ev_sitagliptin <- function(duration_weeks) {
  n_doses <- duration_weeks * 7
  ev(amt = 100, cmt = 3, ii = QD_H, addl = n_doses - 1, time = 0)
}

# --- Lecanemab factory: 10 mg/kg (~750 mg for 75 kg patient) IV Q2W ---
make_ev_lecanemab <- function(duration_weeks) {
  n_doses <- floor(duration_weeks / 2)
  ev(amt = 750, cmt = 5, ii = Q2W_H, addl = max(0, n_doses - 1),
     rate = 750 / INFUSION_DURATION, time = 0)
}

# --- E2814 factory: 1500 mg IV Q4W ---
make_ev_e2814 <- function(duration_weeks) {
  n_doses <- floor(duration_weeks / 4)
  ev(amt = 1500, cmt = 7, ii = Q4W_H, addl = max(0, n_doses - 1),
     rate = 1500 / INFUSION_DURATION, time = 0)
}

# --- Build all arms for a given duration ---
make_arms <- function(sim_weeks) {
  ev_dona <- make_ev_donanemab(treatment_weeks = sim_weeks)
  ev_sita <- make_ev_sitagliptin(duration_weeks = sim_weeks)
  ev_leca <- make_ev_lecanemab(duration_weeks = sim_weeks)
  ev_e28  <- make_ev_e2814(duration_weeks = sim_weeks)
  ev_pbo  <- ev(amt = 0, cmt = 1, time = 0)

  list(
    placebo       = list(ev = ev_pbo,                    label = "Placebo"),
    dona_mono     = list(ev = ev_dona,                   label = "Donanemab"),
    leca_mono     = list(ev = ev_leca,                   label = "Lecanemab"),
    e2814_mono    = list(ev = ev_e28,                    label = "E2814"),
    sita_mono     = list(ev = ev_sita,                   label = "Sitagliptin"),
    dona_sita     = list(ev = c(ev_dona, ev_sita),       label = "Dona + Sita"),
    leca_e2814    = list(ev = c(ev_leca, ev_e28),        label = "Leca + E2814"),
    dona_e2814    = list(ev = c(ev_dona, ev_e28),        label = "Dona + E2814"),
    triple        = list(ev = c(ev_dona, ev_e28, ev_sita), label = "Triple (D+E+S)")
  )
}

arms <- make_arms(WEEKS_SIM)

cat("   Dosing regimens built:", length(arms), "arms (default:", WEEKS_SIM, "weeks)\n")
