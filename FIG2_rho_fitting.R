
library('ggplot2')
library('ggpubr')
library('readxl')
library('tibble')

#### Functions ####

# Calculate sum squared error for predicted rho_m given m_max and mu_max. y is m and x is relative growth rate
error_rho_m <- function(params, y, x, m_max) {
  
  rho_m <- params[1]
  
  y_predicted <- m_max*(1 - rho_m) + m_max*rho_m*x
  error <- sum((y - y_predicted)^2)
  return(error)
  
}

# Estimate rho_m using optim, given m_max and mu_max
estim_rho_m <- function(init,df) {
  
  #optim_m <- optim(fn=error_m_mu, par=c(0.5,8.5), lower = c(0,0), 
  #upper = c(1,20), hessian=TRUE, 
  #y=df_golec$m, x=df_golec$mu_rel, method = "L-BFGS-B")
  m_max <- df$m[which.max(df$mu)]
  
  optim_m <- optim(fn=error_rho_m, par=init, hessian=TRUE, 
                   y=df$m, x=df$mu_rel, m_max = m_max, method = "BFGS")
  
  res_variance <- optim_m$value/(nrow(df) - length(par))
  fisher_info<-res_variance*solve(optim_m$hessian)
  prop_sigma<-sqrt(diag(fisher_info))
  upper<-optim_m$par+1.96*prop_sigma
  lower<-optim_m$par-1.96*prop_sigma
  #interval<-data.frame(value=optim_m$par, upper=upper, lower=lower)
  
  rho_m <- optim_m$par[1]
  
  return(c(rho_m, prop_sigma))
  
}

# Calculate sum squared error for predicted rho_eta given eta_max and mu_max. 
error_rho_eta <- function(params, y, x, eta_max) {
  rho_eta <- params[1]
  
  y_predicted <- eta_max*(1 - rho_eta) + eta_max*rho_eta*x
  error <- sum((y - y_predicted)^2)
  return(error)
  
}

# Estimate rho_eta, given eta_max and mu_max
estim_rho_eta <- function(init,df) {
  
  eta_max <- df$eta[which.max(df$mu)]
  
  optim_eta <- optim(fn=error_rho_eta, par=init, hessian=TRUE, 
                     y=df$eta, x=df$mu_rel, eta_max = eta_max, method = "BFGS")
  
  res_variance <- optim_eta$value/(nrow(df) - 1)
  fisher_info<-solve(optim_eta$hessian)
  prop_sigma<-sqrt(diag(fisher_info))
  upper<-optim_eta$par+1.96*prop_sigma
  lower<-optim_eta$par-1.96*prop_sigma
  interval<-data.frame(value=optim_eta$par, upper=upper, lower=lower)
  
  rho_eta <- optim_eta$par[1]
  
  return(c(rho_eta,prop_sigma))
  
}

##### Analysis #####
#### Golec data ####

## Read and clean data
df_golec_burst <- read.csv('data/golec_burst_size.csv')
df_golec <- read.csv('data/golec_latent_period.csv')
df_golec$x <- signif(df_golec$x,2)
colnames(df_golec) <- c('mu','mid_latent')
df_golec$burst <- df_golec_burst$y
df_golec$m <- df_golec$burst/(df_golec$mid_latent/60)
df_golec$R <- df_golec$mu/(1 - df_golec$mu)
df_golec$mu_rel <- df_golec$mu/max(df_golec$mu)
df_golec$eta <- 1/((df_golec$mid_latent)/60)
m_max_golec <- df_golec$m[which.max(df_golec$mu)]
eta_max_golec <- df_golec$eta[which.max(df_golec$mu)]

## Estimate maturation plasticity only, given mu_max and m_max

estim_m_golec <- estim_rho_m(c(0.5), df_golec)
rho_m_golec <- estim_m_golec[1]
SE_rhoM_golec <- estim_m_golec[2]

### Estimate lysis rate plasticity only from latent period and growth rate, given eta_max and mu_max

estim_eta_golec <- estim_rho_eta(c(0.5), df_golec)
rho_eta_golec <- estim_eta_golec[1]
SE_rhoEta_golec <- estim_eta_golec[2]

## Predict traits from estimates
# Predict maturation rate from predicted plasticity

df_predict_golec <- data.frame(mu_rel = seq(0,1,0.01))
df_predict_golec$R <- df_predict_golec$mu_rel/(1 - df_predict_golec$mu_rel)
df_predict_golec$predicted_m <- m_max_golec*(1 - rho_m_golec) + m_max_golec*rho_m_golec*(df_predict_golec$mu_rel)

# Predict lysis rate from predicted plasticity
df_predict_golec$predicted_eta <- eta_max_golec*(1 - rho_eta_golec) + eta_max_golec*rho_eta_golec*(df_predict_golec$mu_rel)

# Predict burst size from predicted plasticity
df_predict_golec$predicted_burst <- df_predict_golec$predicted_m/df_predict_golec$predicted_eta

#### Abedon data ####

## Read and clean data ##

df_abedon <- read.csv('data/abedon_paper.csv')
df_abedon$m <- df_abedon$burst/(df_abedon$mid_latent/60)
df_abedon$mu <- log(2)/(df_abedon$doubling_time/60)
df_abedon$mu_rel <- df_abedon$mu/max(df_abedon$mu)
df_abedon$eta <- 1/((df_abedon$mid_latent)/60)
m_max_abedon <- df_abedon$m[which.max(df_abedon$mu)]
eta_max_abedon <- df_abedon$eta[which.max(df_abedon$mu)]

## Estimate maturation plasticity only 

estim_m_abedon <- estim_rho_m(c(0.5), df_abedon)
rho_m_abedon <- estim_m_abedon[1]
SE_rhoM_abedon <- estim_m_abedon[2]

## Estimate lysis rate plasticity only 

estim_eta_abedon <- estim_rho_eta(c(0.5), df_abedon)
rho_eta_abedon <- estim_eta_abedon[1]
SE_rhoEta_abedon <- estim_eta_abedon[2]

## Make trait predictions based on estimates
df_predict_abedon <- data.frame(mu_rel = seq(0,1,0.01))
df_predict_abedon$predicted_m <- m_max_abedon*(1 - rho_m_abedon) + m_max_abedon*rho_m_abedon*(df_predict_abedon$mu_rel)
df_predict_abedon$predicted_eta <- eta_max_abedon*(1 - rho_eta_abedon) + eta_max_abedon*rho_eta_abedon*(df_predict_abedon$mu_rel)
df_predict_abedon$predicted_burst <- df_predict_abedon$predicted_m/df_predict_abedon$predicted_eta

#### Nabergoj paper ####

df_naber <- read_excel('data/nabergoj_2017.xlsx')

df_naber$mu_rel <- df_naber$mu/max(df_naber$mu)
m_max_naber <- df_naber$m[which.max(df_naber$mu)]
eta_max_naber <- df_naber$eta[which.max(df_naber$mu)]

## Estimate maturation plasticity only 

estim_m_naber <- estim_rho_m(c(0.5), df_naber)
rho_m_naber <- estim_m_naber[1]
SE_rhoM_naber <- estim_m_naber[2]

## Estimate lysis rate plasticity only 

estim_eta_naber <- estim_rho_eta(c(0.5), df_naber)
rho_eta_naber <- estim_eta_naber[1]
SE_rhoEta_naber <- estim_eta_naber[2]

# Make predictions

df_predict_naber <- data.frame(mu_rel = seq(0,1,0.01))
df_predict_naber$predicted_m <- m_max_naber*(1 - rho_m_naber) + m_max_naber*rho_m_naber*(df_predict_naber$mu_rel)
df_predict_naber$predicted_eta <- eta_max_naber*(1 - rho_eta_naber) + eta_max_naber*rho_eta_naber*(df_predict_naber$mu_rel)
df_predict_naber$predicted_burst <- df_predict_naber$predicted_m/df_predict_naber$predicted_eta

#### Other papers ####

# Load all estimates from other papers from Excel sheets
yung <- read_excel('data/Yung_2025.xlsx')
maat_2016 <- read_excel('data/maat_brussaard_2016.xlsx')
maffei <- read_excel("data/maffei_2024.xlsx")
melo <- read_excel("data/melo_2018.xlsx")

rho <- tibble(rho_m = c(yung$rho_m, maat_2016$rho_m, maffei$rho_m, melo$rho_m, rho_m_golec, rho_m_abedon), 
              rho_eta = c(yung$rho_eta, maat_2016$rho_eta, maffei$rho_eta, melo$rho_eta, rho_eta_golec, rho_eta_abedon))

rho <- rho[!is.na(rho$rho_m),]

#### Plotting ####

## Plot Golec data and predictions

# Maturation rate against growth rate
ggplot(df_golec, aes(x = mu_rel, y = m)) +
  geom_point() +
  labs(x = bquote('Relative growth rate'), 
       y = bquote('Maturation rate '~(h^-1)),
       title = 'Golec et al.') +
  theme_bw()

# Lysis rate against relative growth rate
ggplot(df_golec, aes(x = mu_rel, y = eta)) +
  geom_point() +
  labs(x = 'Relative growth rate', y = bquote('Lysis rate '~(h^-1))) +
  xlim(c(0,1)) +
  #ylim(c(0,2.5)) +
  theme_bw()

# Maturation rate against growth rate with predicted maturation rate
m_plot_golec <- ggplot() +
  geom_point(data = df_golec, aes(x = mu_rel, y = m)) +
  geom_line(data = df_predict_golec, aes(x = mu_rel, y = predicted_m), linetype = 2 ) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Maturation rate, m '~(h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,NA)) +
  theme_bw() +
  annotate('text', x = 0.05, y = 8.5, 
           label = bquote(rho [m] == .(round(rho_m_golec,2))), hjust = 0) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  

#+
#annotate('text', x = 0.05, y = 7.5, 
#label = bquote(r[max] == .(round(rmax,2))), hjust = 0)

# Lysis rate against relative growth rate with predicted lysis rate
eta_plot_golec <- ggplot() +
  geom_point(data = df_golec, aes(x = mu_rel, y = eta)) +
  geom_line(data = df_predict_golec, aes(x = mu_rel, y = predicted_eta), linetype = 2 ) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Lysis rate, '~ eta~ (h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,1)) +
  theme_bw() + 
  annotate('text', x = 0.15, y = 0.85, 
           label = bquote(rho[eta] == .(round(rho_eta_golec,2))), hjust = 0) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())   #+
#annotate('text', x = 0.15, y = 0.75, 
#label = bquote(eta[max] == .(round(etamax_golec,2))), hjust = 0)

# Burst size against relative growth rate with predicted burst size
burst_plot_golec <- ggplot(df_predict_golec, aes(x = mu_rel, y = predicted_burst)) +
  geom_line(linetype = 2) +
  geom_point(data = df_golec, aes(x = mu_rel, y = burst)) +
  ylim(c(0,NA)) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Burst size, '~beta)) +
  theme_bw()


## Plot Abedon et al.

ggplot(df_abedon, aes(x = mu_rel, y = m)) +
  geom_point() +
  labs(x = bquote('Relative growth rate'), y = bquote('Maturation rate '~(h^-1))) +
  theme_bw()

ggplot(df_abedon, aes(x = mu_rel, y = eta)) +
  geom_point() +
  labs(x = 'Relative growth rate', y = bquote('Lysis rate, '~(h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,2.5)) +
  theme_bw()

m_plot_abedon <- ggplot() +
  geom_point(data = df_abedon, aes(x = mu_rel, y = m)) +
  geom_line(data = df_predict_abedon, aes(x = mu_rel, y = predicted_m), linetype = 2 ) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Maturation rate, m '~(h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,NA)) +
  theme_bw() +
  annotate('text', x = 0.1, y = 300, 
           label = bquote(rho [m] ==  .(round(rho_m_abedon,2))), hjust = 0) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  #+
# annotate('text', x = 0.1, y = 250, 
#label = bquote(r[max] == .(round(rmax,2))), hjust = 0)

eta_plot_abedon <- ggplot() +
  geom_point(data = df_abedon, aes(x = mu_rel, y = eta)) +
  geom_line(data = df_predict_abedon, aes(x = mu_rel, y = predicted_eta), linetype = 2 ) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Lysis rate, '~ eta~(h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,2.5)) +
  theme_bw() + 
  annotate('text', x = 0.15, y = 2.2, 
           label = bquote(rho [eta] == .(round(rho_eta_abedon,2))), hjust = 0) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())   #+
#annotate('text', x = 0.15, y = 1.9, 
#label = bquote(eta[max] == .(round(etamax,2))), hjust = 0)

burst_plot_abedon <- ggplot(df_predict_abedon, aes(x = mu_rel, y = predicted_burst)) +
  geom_line(linetype = 2) +
  ylim(c(0,NA)) +
  geom_point(data = df_abedon, aes(x = mu_rel, y = burst)) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Burst size, '~beta)) +
  theme_bw()

## Plot Nabergoj et al

m_plot_naber <- ggplot() +
  geom_point(data = df_naber, aes(x = mu_rel, y = m)) +
  geom_line(data = df_predict_naber, aes(x = mu_rel, y = predicted_m), linetype = 2 ) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Maturation rate, m '~(h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,NA)) +
  theme_bw() +
  annotate('text', x = 0.1, y = 175, 
           label = bquote(rho [m] ==  .(round(rho_m_naber,2))), hjust = 0) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  #+
# annotate('text', x = 0.1, y = 250, 
#label = bquote(r[max] == .(round(rmax,2))), hjust = 0)

eta_plot_naber <- ggplot() +
  geom_point(data = df_naber, aes(x = mu_rel, y = eta)) +
  geom_line(data = df_predict_naber, aes(x = mu_rel, y = predicted_eta), linetype = 2 ) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Lysis rate, '~ eta~(h^-1))) +
  xlim(c(0,1)) +
  ylim(c(0,2.5)) +
  theme_bw() + 
  annotate('text', x = 0.15, y = 0.1, 
           label = bquote(rho [eta] == .(round(rho_eta_naber,2))), hjust = 0) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())   

burst_plot_naber <- ggplot(df_predict_naber, aes(x = mu_rel, y = predicted_burst)) +
  geom_line(linetype = 2) +
  ylim(c(0,NA)) +
  geom_point(data = df_naber, aes(x = mu_rel, y = burst)) +
  labs(x = bquote('Relative growth rate, '~ mu[alpha]), y = bquote('Burst size, '~beta)) +
  theme_bw()

## Other papers

rho_estimates <- ggplot(rho, aes(x = rho_m,y = rho_eta)) +
  annotate('segment', x = 0, y = 0, xend = 2, yend = 2,
           color = "red3", linewidth = 0.5, linetype = "dashed") +
  geom_point(size = 2,alpha = 0.5) +
  ylab(expression(paste('Lysis rate plasticity ', rho[eta]))) +
  xlab(expression(paste('Maturation rate plasticity ', rho[m]))) +
  xlim(c(NA,2)) +
  ylim(c(NA,2)) +
  theme_bw() +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())  

# Combine plots

ggarrange(m_plot_abedon, eta_plot_abedon, m_plot_golec, eta_plot_golec, 
                         nrow = 1,ncol = 4, labels = c('(A)','(B)','(C)','(D)'), hjust = -0.2, 
                         font.label = list(size = 12, face = "plain", color = "black"))

ggarrange(burst_plot_abedon, burst_plot_golec, 
          nrow = 1, labels = c('(A)','(B)'), hjust = -0.1, font.label = list(size = 12, face = "plain", color = "black"))

