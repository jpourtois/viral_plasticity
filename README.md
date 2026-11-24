# README

Date: 2026-11-18

Analysis and figures for "Nutrient and host availability drive evolution of viral plasticity" by Julie Pourtois, Tapan Goel and Joshua Weitz. Code in Matlab and R. 

# Versions and package dependencies 

## Matlab
MATLAB_R2025b (The MathWorks, Inc. (2025). MATLAB version: 25.2.0.3055257 (R2025b) Update 2. Natick, Massachusetts.)

- slanCM.m (Zhaoxu Liu / slandarer (2026). 200 colormaps (https://www.mathworks.com/matlabcentral/fileexchange/120088-200-colormaps), MATLAB Central File Exchange. Retrieved November 18, 2026.)

## R

R version 4.4.2 (2024-10-31) -- "Pile of Leaves" ( R Core Team (2024). _R: A Language and Environment for Statistical Computing_. R Foundation for Statistical Computing, Vienna, Austria. <https://www.R-project.org/>.)

- ggplot2 3.5.1 (H. Wickham. ggplot2: Elegant Graphics for Data Analysis. Springer-Verlag New York, 2016.)\
- ggpubr 0.6.0 (Kassambara A (2023). _ggpubr: 'ggplot2' Based Publication Ready Plots_. R package version 0.6.0, <https://CRAN.R-project.org/package=ggpubr>.)\
- readxl 1.4.5 (Wickham H, Bryan J (2025). _readxl: Read Excel Files_. R package version 1.4.5, <https://CRAN.R-project.org/package=readxl>.)\
- tibble 3.2.1 (Müller K, Wickham H (2023). _tibble: Simple Data Frames_. R package version 3.2.1, <https://CRAN.R-project.org/package=tibble>.)\
 
# Figures

## Main figures
FIG2_rho_fitting.R\
FIG3_invasion.m\
FIG4_omega_R0.m\
FIG5_growth_invasion.m\
FIG6_chemostat_varying.m\
FIG7_coexistence.m

## Supplementary figures

FIGS1_model_heatmaps.m\
FIGS3_R0_SRheatmap.m\
FIGS4_Rout_mu_R0.m\
FIGS5_sensitivity_VF.m\
FIGS6_sensitivity_V.m\
FIGS7_chemostat_competition.m\
FIGS8_varying_sensitivity.m

# Functions

FUN_params_lowS.m - Define default parameter values\
FUN_eta_beta.m - Calculate lysis rate and burst size\
FUN_R0_rate.m - Calculate R0\
FUN_EQ_RS.m - Calculate virus-free equilibrium\
FUN_params_eq.m - Get equilibrium in model with one virus\
FUN_maxR0_param.m - Get plasticity that maximizes R0 across parameter values\
FUN_V_growth.m - Calculate viral growth at invasion\
FUN_makey0.m - Make initial condition vector\
FUN_sim_n_omega.m - Run simulations over periods with different mixing rates\
FUN_sumI.m - Add all n infected classes for each virus\
FUN_comp_chemostat.m - Find plasticity that leads to highest density in chemostat competition simulation\
FUN_ODE_RS.m - ODEs for virus-free system\
ODE_RSnIV.m - ODEs for full system\
myode45.m - ODE wrapper with extinction event for non-zero extinction threshold

# Test files

TEST_EQ_RS_comp_analytic_sim.m - Compare virus-free analytical and simulation equilibria\
TEST_sumI.m - Test sumI function\
TEST_myode45.m - Explore extinction event behavior







