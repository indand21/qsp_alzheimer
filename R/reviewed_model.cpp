[PARAM]
// Amounts in mg, concentrations in mg/L, volumes in L, rates per hour.
// The analysis sets compound-specific PK constants and calibrated PD rates.
CL_d=0.0255, V1_d=3.36, V2_d=4.83, Q_d=0.05,
CL_l=0.01541667, V_l=3.24,
CL_e=0.07, V1_e=18, V2_e=32, Q_e=0.14,
F_s=0.87, ka_s=1.5, CL_s=25, V_s=150, Vp_s=48, Q_s=6,
Imax_s=0.95, IC50_s=0.00733, dpp_share=0.60, cns_transfer=1,
Plaque_init=100, Cyt_init=1, Mic_init=1, pTau_init=1,
k_tau_plaque=0.000004, k_tau_inflam=0.00003,
Emax_dona=0.00030, Emax_e2814=0.0004, tau_transfer=1,
tissue_half_weeks=52, seed_fraction=0.5
[CMT]
Dcentral Dperiph Sgut Scentral Lcentral Speriph Ecentral Eperiph
Abeta Plaque Microglia Cytokine FluidTau BrainSol TissueTau
PlaqueYears TauYears CytYears
[MAIN]
F_Sgut=F_s;
Abeta_0=1;
Plaque_0=Plaque_init;
Microglia_0=Mic_init;
Cytokine_0=Cyt_init;
FluidTau_0=pTau_init;
BrainSol_0=pTau_init;
TissueTau_0=pTau_init;

[GLOBAL]
inline double occupancy(double c, double ec, double hill) {
  double ratio = pow(fmax(0.0,c)/ec,hill);
  return ratio/(1.0+ratio);
}

[ODE]
double cd=Dcentral/V1_d;
double ce=Ecentral/V1_e;
double cs=fmax(0.0,Scentral/V_s);
double dq=Q_d*(cd-Dperiph/V2_d);
double eq=Q_e*(ce-Eperiph/V2_e);
double sq=Q_s*(cs-Speriph/Vp_s);
dxdt_Dcentral=-CL_d*cd-dq;
dxdt_Dperiph=dq;
dxdt_Ecentral=-CL_e*ce-eq;
dxdt_Eperiph=eq;
dxdt_Sgut=-ka_s*Sgut;
dxdt_Scentral=ka_s*Sgut-CL_s*cs-sq;
dxdt_Speriph=sq;
dxdt_Lcentral=-CL_l*Lcentral/V_l;

// Quasi-steady active GLP-1 under constant secretion and parallel clearance.
double dpp=Imax_s*cs/(IC50_s+cs);
double glp=1.0/(1.0-dpp_share*dpp);
double glp_signal=1.0+cns_transfer*(glp-1.0);
double leca_sat=occupancy(Lcentral/V_l,20,1.2);
double plaque=fmax(Plaque,0.0);
dxdt_Abeta=0.0005-(0.0005+0.020*leca_sat)*Abeta;
dxdt_Plaque=0.0005*Abeta-(0.000005+Emax_dona*occupancy(cd,15,1.5)+
                        0.00012*leca_sat)*plaque;
dxdt_Microglia=0.0025*occupancy(plaque,50,2)-0.002*Microglia;
dxdt_Cytokine=0.012*Microglia*(1.0-0.5*glp_signal/(2.0+glp_signal))-0.010*Cytokine;

// Study 103 informs fluid biomarker response. Its effect on the brain
// soluble pool is independently varied; tissue turnover and seeding are assumptions.
double production=k_tau_plaque*plaque+k_tau_inflam*Cytokine;
double anti_tau=Emax_e2814*occupancy(ce,25,1.5);
dxdt_FluidTau=production-(0.00043+anti_tau)*FluidTau;
dxdt_BrainSol=production-(0.00043+tau_transfer*anti_tau)*BrainSol;
double t=fmax(TissueTau/pTau_init,0.0);
double seed=pTau_init*t*fmax(2.0-t,0.0);
dxdt_TissueTau=log(2.0)/(168*tissue_half_weeks)*
             ((1.0-seed_fraction)*BrainSol+seed_fraction*seed-TissueTau);

// Cumulative burdens in normalized index-years for alternative CDR-SB mappings.
dxdt_PlaqueYears=plaque/(100.0*8736.0);
dxdt_TauYears=fmax(TissueTau,0.0)/8736.0;
dxdt_CytYears=fmax(Cytokine,0.0)/8736.0;
[TABLE]
capture CpD=Dcentral/V1_d;
capture CpE=Ecentral/V1_e;
capture CpS=fmax(0.0,Scentral/V_s);
capture CpL=Lcentral/V_l;
capture GLP1=1.0/(1.0-dpp_share*Imax_s*CpS/(IC50_s+CpS));
