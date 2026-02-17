setwd("C:/Users/Stephen/Dropbox/Consultancy/Sequoia projects/lilly_prog")

#############################
# varying confounding structure
#############################

expit <- function(x) { return(exp(x)/(1+exp(x))) }
logit  <- function(x) { return(log(x/(1-x))) }
library(survival)
library(MendelianRandomization)
library(ColliderBias)
library(SlopeHunter)
set.seed(496)

parts = 1e5
vars  = 10
vars_ex = 10
vars_slope = 1000
times = 1000
sims  = 4

sim1 = c(+1, -1, +1, -1)
sim2 = c(0,   0, +1, +1)

 alpha0 = 0.15

 cox_beta   = array(NA, dim=c(times, sims)); cox_se    = array(NA, dim=c(times, sims)); cox_p    = array(NA, dim=c(times, sims))
 cox0_beta  = array(NA, dim=c(times, sims)); cox0_se   = array(NA, dim=c(times, sims)); cox0_p   = array(NA, dim=c(times, sims))
 cox1_beta  = array(NA, dim=c(times, sims)); cox1_se   = array(NA, dim=c(times, sims)); cox1_p   = array(NA, dim=c(times, sims))
 cox10_beta = array(NA, dim=c(times, sims)); cox10_se  = array(NA, dim=c(times, sims)); cox10_p  = array(NA, dim=c(times, sims))
 ipw0_beta  = array(NA, dim=c(times, sims)); ipw0_se   = array(NA, dim=c(times, sims)); ipw0_p   = array(NA, dim=c(times, sims)); ipw0_robustse   = array(NA, dim=c(times, sims))
 ipw1_beta  = array(NA, dim=c(times, sims)); ipw1_se   = array(NA, dim=c(times, sims)); ipw1_p   = array(NA, dim=c(times, sims)); ipw1_robustse   = array(NA, dim=c(times, sims))
 mv0_beta   = array(NA, dim=c(times, sims)); mv0_se    = array(NA, dim=c(times, sims)); mv0_p    = array(NA, dim=c(times, sims))
 mv1_beta   = array(NA, dim=c(times, sims)); mv1_se    = array(NA, dim=c(times, sims)); mv1_p    = array(NA, dim=c(times, sims))
 mvx0_beta  = array(NA, dim=c(times, sims)); mvx0_se   = array(NA, dim=c(times, sims)); mvx0_p   = array(NA, dim=c(times, sims))
 mvx1_beta  = array(NA, dim=c(times, sims)); mvx1_se   = array(NA, dim=c(times, sims)); mvx1_p   = array(NA, dim=c(times, sims))
 col0_beta  = array(NA, dim=c(times, sims)); col0_se   = array(NA, dim=c(times, sims)); col0_p   = array(NA, dim=c(times, sims))
 col1_beta  = array(NA, dim=c(times, sims)); col1_se   = array(NA, dim=c(times, sims)); col1_p   = array(NA, dim=c(times, sims))
 colx0_beta = array(NA, dim=c(times, sims)); colx0_se  = array(NA, dim=c(times, sims)); colx0_p  = array(NA, dim=c(times, sims))
 colx1_beta = array(NA, dim=c(times, sims)); colx1_se  = array(NA, dim=c(times, sims)); colx1_p  = array(NA, dim=c(times, sims))


 hunt0_beta  = array(NA, dim=c(times, sims)); hunt0_se   = array(NA, dim=c(times, sims)); hunt0_p   = array(NA, dim=c(times, sims))
 hunt1_beta  = array(NA, dim=c(times, sims)); hunt1_se   = array(NA, dim=c(times, sims)); hunt1_p   = array(NA, dim=c(times, sims))
 huno0_beta  = array(NA, dim=c(times, sims)); huno0_se   = array(NA, dim=c(times, sims)); huno0_p   = array(NA, dim=c(times, sims))
 huno1_beta  = array(NA, dim=c(times, sims)); huno1_se   = array(NA, dim=c(times, sims)); huno1_p   = array(NA, dim=c(times, sims))


for (l in 1:sims) {

for (j in 1:times) {

 set.seed((495+l)*j%%5303)

 ## data generation

 g = array(rnorm(parts*(vars+2*vars_ex)), dim=c(parts, vars+2*vars_ex))
 alpha = c(rnorm(vars, alpha0, 0.02), rep(0, 2*vars_ex))
 gamma_y = c(rep(0, vars), rnorm(vars_ex, 0.2, 0.05), rep(0, vars_ex))
 gamma_s = c(rep(0, vars), rep(0, vars_ex), rnorm(vars_ex, 0.2, 0.05))
 u1 = rnorm(parts)
 u2 = rnorm(parts)
 u3 = rnorm(parts)
 x  = rnorm(parts, g%*%alpha+u1+u2)
 y  = rbinom(parts, 1, expit(-2+0.6*x+sim1[l]*u1+sim2[l]*u3+g%*%gamma_y))

 gscore = g%*%c(rep(1, vars), rep(0, vars_ex*2))
 s   = rexp(parts, exp(-2+0.2*x+u1+u2+sim2[l]*u3+g%*%gamma_s))
 s0  = rexp(parts, exp(-2+u1+u2+sim2[l]*u3+g%*%gamma_s))
 s1  = ifelse(y==1, s, NA)
 s10 = ifelse(y==1, s0, NA)
 s2  = rep(1, parts)

 ## naive associations

 x_reg     = lm(x~gscore)$coef[2]
 cox_reg   = summary(coxph(Surv(s, s2)~gscore))
 cox0_reg  = summary(coxph(Surv(s0, s2)~gscore))
 cox1_reg  = summary(coxph(Surv(s1, s2)~gscore))
 cox10_reg = summary(coxph(Surv(s10, s2)~gscore))
 cox_beta[j,l]   = cox_reg$coef[1,1]/x_reg;   cox_se[j,l]   = cox_reg$coef[1,3]/x_reg;   cox_p[j,l]   = cox_reg$coef[1,5]
 cox0_beta[j,l]  = cox0_reg$coef[1,1]/x_reg;  cox0_se[j,l]  = cox0_reg$coef[1,3]/x_reg;  cox0_p[j,l]  = cox0_reg$coef[1,5]
 cox1_beta[j,l]  = cox1_reg$coef[1,1]/x_reg;  cox1_se[j,l]  = cox1_reg$coef[1,3]/x_reg;  cox1_p[j,l]  = cox1_reg$coef[1,5]
 cox10_beta[j,l] = cox10_reg$coef[1,1]/x_reg; cox10_se[j,l] = cox10_reg$coef[1,3]/x_reg; cox10_p[j,l] = cox10_reg$coef[1,5]

 ## bivariate method

 beta_s1 = NULL; se_s1 = NULL
 beta_s0 = NULL; se_s0 = NULL
 beta_x = NULL;  se_x = NULL
 beta_y = NULL;  se_y = NULL

 for (k in 1:(vars+2*vars_ex)) {
  reg_s1     = summary(coxph(Surv(s1, s2)~g[,k]))
  beta_s1[k] = reg_s1$coef[1,1]
  se_s1[k]   = reg_s1$coef[1,3]
  reg_s0     = summary(coxph(Surv(s10, s2)~g[,k]))
  beta_s0[k] = reg_s0$coef[1,1]
  se_s0[k]   = reg_s0$coef[1,3]
  reg_y      = summary(glm(y~g[,k], family="binomial"))
  beta_y[k]  = reg_y$coef[2,1]
  se_y[k]    = reg_y$coef[2,2]
  reg_x      = summary(lm(x~g[,k]))
  beta_x[k]  = reg_x$coef[2,1]
  se_x[k]    = reg_x$coef[2,2]
  }
 mv1_reg     = mr_mvivw(mr_mvinput(cbind(beta_y[1:vars], beta_x[1:vars]), cbind(se_y[1:vars], se_x[1:vars]), beta_s1[1:vars], se_s1[1:vars]))
 mv1_beta[j,l] = mv1_reg$Estimate[2]
 mv1_se[j,l]   = mv1_reg$StdError[2] 
 mv1_p[j,l]    = mv1_reg$Pvalue[2] 
 mv0_reg     = mr_mvivw(mr_mvinput(cbind(beta_y[1:vars], beta_x[1:vars]), cbind(se_y[1:vars], se_x[1:vars]), beta_s0[1:vars], se_s0[1:vars]))
 mv0_beta[j,l] = mv0_reg$Estimate[2]
 mv0_se[j,l]   = mv0_reg$StdError[2] 
 mv0_p[j,l]    = mv0_reg$Pvalue[2] 

 mvx1_reg     = mr_mvivw(mr_mvinput(cbind(beta_y[1:(vars+vars_ex)], beta_x[1:(vars+vars_ex)]), cbind(se_y[1:(vars+vars_ex)], se_x[1:(vars+vars_ex)]), beta_s1[1:(vars+vars_ex)], se_s1[1:(vars+vars_ex)]))
 mvx1_beta[j,l] = mvx1_reg$Estimate[2]
 mvx1_se[j,l]   = mvx1_reg$StdError[2] 
 mvx1_p[j,l]    = mvx1_reg$Pvalue[2] 
 mvx0_reg     = mr_mvivw(mr_mvinput(cbind(beta_y[1:(vars+vars_ex)], beta_x[1:(vars+vars_ex)]), cbind(se_y[1:(vars+vars_ex)], se_x[1:(vars+vars_ex)]), beta_s0[1:(vars+vars_ex)], se_s0[1:(vars+vars_ex)]))
 mvx0_beta[j,l] = mvx0_reg$Estimate[2]
 mvx0_se[j,l]   = mvx0_reg$StdError[2] 
 mvx0_p[j,l]    = mvx0_reg$Pvalue[2] 


 ## IPW method

 prop_score   = glm(y~x+gscore+x*gscore, family="binomial")$fitted
 ipw1_reg     = summary(coxph(Surv(s1, s2)~gscore, weights = prop_score^-1))
 ipw1_beta[j,l] = ipw1_reg$coef[1,1]/x_reg
 ipw1_se[j,l]   = ipw1_reg$coef[1,3]/x_reg
 ipw1_robustse[j,l]   = ipw1_reg$coef[1,4]/x_reg
 ipw1_p[j,l]    = ipw1_reg$coef[1,6]
 ipw0_reg     = summary(coxph(Surv(s10, s2)~gscore, weights = prop_score^-1))
 ipw0_beta[j,l] = ipw0_reg$coef[1,1]/x_reg
 ipw0_se[j,l]   = ipw0_reg$coef[1,3]/x_reg
 ipw0_robustse[j,l]   = ipw0_reg$coef[1,4]/x_reg
 ipw0_p[j,l]    = ipw0_reg$coef[1,6]

 ## corrected weighted least squares

 summ.data1 = data.frame(xbeta=beta_x[1:vars], xse=se_x[1:vars], dbeta=beta_y[1:vars], dse=se_y[1:vars], ybeta=beta_s1[1:vars], yse=se_s1[1:vars])
 CWBLS1 = CWBLS(summ.data1)
 col1_beta[j,l] = CWBLS1$b
 col1_se[j,l]   = CWBLS1$b.se
 col1_p[j,l]    = 2*pnorm(-abs(col1_beta[j,l]/col1_se[j,l]))

 summ.data0 = data.frame(xbeta=beta_x[1:vars], xse=se_x[1:vars], dbeta=beta_y[1:vars], dse=se_y[1:vars], ybeta=beta_s0[1:vars], yse=se_s0[1:vars])
 CWBLS0 = CWBLS(summ.data0)
 col0_beta[j,l] = CWBLS0$b
 col0_se[j,l]   = CWBLS0$b.se
 col0_p[j,l]    = 2*pnorm(-abs(col0_beta[j,l]/col0_se[j,l]))

 summ.data1x = data.frame(xbeta=beta_x[1:(vars+vars_ex)], xse=se_x[1:(vars+vars_ex)], dbeta=beta_y[1:(vars+vars_ex)], dse=se_y[1:(vars+vars_ex)], ybeta=beta_s1[1:(vars+vars_ex)], yse=se_s1[1:(vars+vars_ex)])
 CWBLS1x = CWBLS(summ.data1x)
 colx1_beta[j,l] = CWBLS1x$b
 colx1_se[j,l]   = CWBLS1x$b.se
 colx1_p[j,l]    = 2*pnorm(-abs(colx1_beta[j,l]/colx1_se[j,l]))

 summ.data0x = data.frame(xbeta=beta_x[1:(vars+vars_ex)], xse=se_x[1:(vars+vars_ex)], dbeta=beta_y[1:(vars+vars_ex)], dse=se_y[1:(vars+vars_ex)], ybeta=beta_s0[1:(vars+vars_ex)], yse=se_s0[1:(vars+vars_ex)])
 CWBLS0x = CWBLS(summ.data0x)
 colx0_beta[j,l] = CWBLS0x$b
 colx0_se[j,l]   = CWBLS0x$b.se
 colx0_p[j,l]    = 2*pnorm(-abs(colx0_beta[j,l]/colx0_se[j,l]))


 ## slope hunter

 betax_s1 = rnorm(vars_slope, 0, 0.2); sex_s1 = runif(vars_slope, 0.15, 0.25)
 betax_s0 = rnorm(vars_slope, 0, 0.2); sex_s0 = runif(vars_slope, 0.15, 0.25)
 betax_y  = rnorm(vars_slope, 0, 0.2); sex_y = runif(vars_slope, 0.15, 0.25)

 beta_s1plus = c(beta_s1, betax_s1);  se_s1plus = c(se_s1, sex_s1)
 beta_s0plus = c(beta_s0, betax_s0);  se_s0plus = c(se_s0, sex_s0)
 beta_yplus  = c(beta_y, betax_y);    se_yplus = c(se_y, sex_y)

 dat_assocs = data.frame(beta_s1plus, se_s1plus, beta_s0plus, se_s0plus, beta_yplus, se_yplus)

 hunt1 = hunt(dat=dat_assocs, xbeta_col = "beta_yplus", xse_col = "se_yplus", ybeta_col = "beta_s1plus", yse_col = "se_s1plus", show_adjustments=TRUE, Plot=FALSE, M=10)
 hunt0 = hunt(dat=dat_assocs, xbeta_col = "beta_yplus", xse_col = "se_yplus", ybeta_col = "beta_s0plus", yse_col = "se_s0plus", show_adjustments=TRUE, Plot=FALSE, M=10)

 beta_s1hunt = hunt1$est$ybeta_adj[1:vars]
   se_s1hunt = hunt1$est$yse_adj[1:vars]

 beta_s0hunt = hunt0$est$ybeta_adj[1:vars]
   se_s0hunt = hunt0$est$yse_adj[1:vars]

 ivw_hunt1 = mr_ivw(mr_input(beta_x[1:vars], se_x[1:vars], beta_s1hunt, se_s1hunt))
  hunt1_beta[j,l] = ivw_hunt1$Estimate
  hunt1_se[j,l]   = ivw_hunt1$StdError
  hunt1_p[j,l]    = ivw_hunt1$Pvalue

 ivw_hunt0 = mr_ivw(mr_input(beta_x[1:vars], se_x[1:vars], beta_s0hunt, se_s0hunt))
  hunt0_beta[j,l] = ivw_hunt0$Estimate
  hunt0_se[j,l]   = ivw_hunt0$StdError
  hunt0_p[j,l]    = ivw_hunt0$Pvalue

 ivw_huno1 = mr_ivw(mr_input(beta_x[1:vars], se_x[1:vars], beta_s1[1:vars], se_s1[1:vars]))
  huno1_beta[j,l] = ivw_huno1$Estimate
  huno1_se[j,l]   = ivw_huno1$StdError
  huno1_p[j,l]    = ivw_huno1$Pvalue

 ivw_huno0 = mr_ivw(mr_input(beta_x[1:vars], se_x[1:vars], beta_s0[1:vars], se_s0[1:vars]))
  huno0_beta[j,l] = ivw_huno0$Estimate
  huno0_se[j,l]   = ivw_huno0$StdError
  huno0_p[j,l]    = ivw_huno0$Pvalue


cat(paste0("Simulation:", l, ", iteration:", j))
 }
 }

apply(cox_beta, 2, median);     apply(cox_se, 2, median);     apply(cox_p<0.05, 2, sum)   # whole population (i.e. no collider bias), positive true effect
apply(cox0_beta, 2, median);    apply(cox0_se, 2, median);    apply(cox0_p<0.05, 2, sum)  # whole population (i.e. no collider bias), null true effect
apply(cox1_beta, 2, median);    apply(cox1_se, 2, median);    apply(cox1_p<0.05, 2, sum)  # selected population (i.e. collider bias), positive true effect
apply(cox10_beta, 2, median);   apply(cox10_se, 2, median);   apply(cox10_p<0.05, 2, sum) # selected population (i.e. collider bias), null true effect

apply(ipw1_beta, 2, median);    apply(ipw1_robustse, 2, median);    apply(ipw1_p<0.05, 2, sum)  # IPW method, positive true effect
apply(ipw0_beta, 2, median);    apply(ipw0_robustse, 2, median);    apply(ipw0_p<0.05, 2, sum)  # IPW method, null true effect

apply(hunt1_beta, 2, median);    apply(hunt1_se, 2, median);    apply(hunt1_p<0.05, 2, sum)  # CWBLS method, positive true effect
apply(hunt0_beta, 2, median);    apply(hunt0_se, 2, median);    apply(hunt0_p<0.05, 2, sum)  # CWBLS method, null true effect

apply(mv1_beta, 2, median);     apply(mv1_se, 2, median);     apply(mv1_p<0.05, 2, sum)   # MVMR method, positive true effect
apply(mv0_beta, 2, median);     apply(mv0_se, 2, median);     apply(mv0_p<0.05, 2, sum)   # MVMR method, null true effect

apply(col1_beta, 2, median);    apply(col1_se, 2, median);    apply(col1_p<0.05, 2, sum)  # CWBLS method, positive true effect
apply(col0_beta, 2, median);    apply(col0_se, 2, median);    apply(col0_p<0.05, 2, sum)  # CWBLS method, null true effect

apply(mvx1_beta, 2, median);     apply(mvx1_se, 2, median);     apply(mvx1_p<0.05, 2, sum)   # MVMR method, positive true effect
apply(mvx0_beta, 2, median);     apply(mvx0_se, 2, median);     apply(mvx0_p<0.05, 2, sum)   # MVMR method, null true effect

apply(colx1_beta, 2, median);    apply(colx1_se, 2, median);    apply(colx1_p<0.05, 2, sum)  # CWBLS method, positive true effect
apply(colx0_beta, 2, median);    apply(colx0_se, 2, median);    apply(colx0_p<0.05, 2, sum)  # CWBLS method, null true effect

apply(huno1_beta, 2, median);    apply(huno1_se, 2, median);    apply(huno1_p<0.05, 2, sum)  # CWBLS method, positive true effect
apply(huno0_beta, 2, median);    apply(huno0_se, 2, median);    apply(huno0_p<0.05, 2, sum)  # CWBLS method, null true effect

for (stop in 1) {
  cat("Ratio estimate, full sample                  & ", decimals(median(cox_beta[,1]), 3), "   & ", decimals(median(cox_se[,1]), 3), "   & ", decimals(sum(cox_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                            cat(decimals(median(cox_beta[,2]), 3), "   & ", decimals(median(cox_se[,2]), 3), "   & ", decimals(sum(cox_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox_beta[,3]), 3), "   & ", decimals(median(cox_se[,3]), 3), "   & ", decimals(sum(cox_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(cox_beta[,4]), 3), "   & ", decimals(median(cox_se[,4]), 3), "   & ", decimals(sum(cox_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Ratio estimate, selected sample            & ", decimals(median(cox1_beta[,1]), 3), "   & ", decimals(median(cox1_se[,1]), 3), "   & ", decimals(sum(cox1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox1_beta[,2]), 3), "   & ", decimals(median(cox1_se[,2]), 3), "   & ", decimals(sum(cox1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox1_beta[,3]), 3), "   & ", decimals(median(cox1_se[,3]), 3), "   & ", decimals(sum(cox1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(cox1_beta[,4]), 3), "   & ", decimals(median(cox1_se[,4]), 3), "   & ", decimals(sum(cox1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Inverse-probability weighting               & ", decimals(median(ipw1_beta[,1]), 3), "   & ", decimals(median(ipw1_robustse[,1]), 3), "   & ", decimals(sum(ipw1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(ipw1_beta[,2]), 3), "   & ", decimals(median(ipw1_robustse[,2]), 3), "   & ", decimals(sum(ipw1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(ipw1_beta[,3]), 3), "   & ", decimals(median(ipw1_robustse[,3]), 3), "   & ", decimals(sum(ipw1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(ipw1_beta[,4]), 3), "   & ", decimals(median(ipw1_robustse[,4]), 3), "   & ", decimals(sum(ipw1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Slope-Hunter                                         & ", decimals(median(hunt1_beta[,1]), 3), "   & ", decimals(median(hunt1_se[,1]), 3), "   & ", decimals(sum(hunt1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(hunt1_beta[,2]), 3), "   & ", decimals(median(hunt1_se[,2]), 3), "   & ", decimals(sum(hunt1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(hunt1_beta[,3]), 3), "   & ", decimals(median(hunt1_se[,3]), 3), "   & ", decimals(sum(hunt1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(hunt1_beta[,4]), 3), "   & ", decimals(median(hunt1_se[,4]), 3), "   & ", decimals(sum(hunt1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Multivariable IVW (IVs only)                 & ", decimals(median(mv1_beta[,1]), 3), "   & ", decimals(median(mv1_se[,1]), 3), "   & ", decimals(sum(mv1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mv1_beta[,2]), 3), "   & ", decimals(median(mv1_se[,2]), 3), "   & ", decimals(sum(mv1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mv1_beta[,3]), 3), "   & ", decimals(median(mv1_se[,3]), 3), "   & ", decimals(sum(mv1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(mv1_beta[,4]), 3), "   & ", decimals(median(mv1_se[,4]), 3), "   & ", decimals(sum(mv1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Corrected weighted bivariate (IVs)        & ", decimals(median(col1_beta[,1]), 3), "   & ", decimals(median(col1_se[,1]), 3), "   & ", decimals(sum(col1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(col1_beta[,2]), 3), "   & ", decimals(median(col1_se[,2]), 3), "   & ", decimals(sum(col1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(col1_beta[,3]), 3), "   & ", decimals(median(col1_se[,3]), 3), "   & ", decimals(sum(col1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(col1_beta[,4]), 3), "   & ", decimals(median(col1_se[,4]), 3), "   & ", decimals(sum(col1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Multivariable IVW (including disease)   & ", decimals(median(mvx1_beta[,1]), 3), "   & ", decimals(median(mvx1_se[,1]), 3), "   & ", decimals(sum(mvx1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mvx1_beta[,2]), 3), "   & ", decimals(median(mvx1_se[,2]), 3), "   & ", decimals(sum(mvx1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mvx1_beta[,3]), 3), "   & ", decimals(median(mvx1_se[,3]), 3), "   & ", decimals(sum(mvx1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(mvx1_beta[,4]), 3), "   & ", decimals(median(mvx1_se[,4]), 3), "   & ", decimals(sum(mvx1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Corrected weighted bivariate (disease) & ", decimals(median(colx1_beta[,1]), 3), "   & ", decimals(median(colx1_se[,1]), 3), "   & ", decimals(sum(colx1_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(colx1_beta[,2]), 3), "   & ", decimals(median(colx1_se[,2]), 3), "   & ", decimals(sum(colx1_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(colx1_beta[,3]), 3), "   & ", decimals(median(colx1_se[,3]), 3), "   & ", decimals(sum(colx1_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(colx1_beta[,4]), 3), "   & ", decimals(median(colx1_se[,4]), 3), "   & ", decimals(sum(colx1_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("############\n")
  cat("Ratio estimate, full sample                  & ", decimals(median(cox0_beta[,1]), 3), "   & ", decimals(median(cox0_se[,1]), 3), "   & ", decimals(sum(cox0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox0_beta[,2]), 3), "   & ", decimals(median(cox0_se[,2]), 3), "   & ", decimals(sum(cox0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox0_beta[,3]), 3), "   & ", decimals(median(cox0_se[,3]), 3), "   & ", decimals(sum(cox0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(cox0_beta[,4]), 3), "   & ", decimals(median(cox0_se[,4]), 3), "   & ", decimals(sum(cox0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Ratio estimate, selected sample            & ", decimals(median(cox10_beta[,1]), 3), "   & ", decimals(median(cox10_se[,1]), 3), "   & ", decimals(sum(cox10_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox10_beta[,2]), 3), "   & ", decimals(median(cox10_se[,2]), 3), "   & ", decimals(sum(cox10_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(cox10_beta[,3]), 3), "   & ", decimals(median(cox10_se[,3]), 3), "   & ", decimals(sum(cox10_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(cox10_beta[,4]), 3), "   & ", decimals(median(cox10_se[,4]), 3), "   & ", decimals(sum(cox10_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Inverse-probability weighting               & ", decimals(median(ipw0_beta[,1]), 3), "   & ", decimals(median(ipw0_robustse[,1]), 3), "   & ", decimals(sum(ipw0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(ipw0_beta[,2]), 3), "   & ", decimals(median(ipw0_robustse[,2]), 3), "   & ", decimals(sum(ipw0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(ipw0_beta[,3]), 3), "   & ", decimals(median(ipw0_robustse[,3]), 3), "   & ", decimals(sum(ipw0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(ipw0_beta[,4]), 3), "   & ", decimals(median(ipw0_robustse[,4]), 3), "   & ", decimals(sum(ipw0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Slope-Hunter                                         & ", decimals(median(hunt0_beta[,1]), 3), "   & ", decimals(median(hunt0_se[,1]), 3), "   & ", decimals(sum(hunt0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(hunt0_beta[,2]), 3), "   & ", decimals(median(hunt0_se[,2]), 3), "   & ", decimals(sum(hunt0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(hunt0_beta[,3]), 3), "   & ", decimals(median(hunt0_se[,3]), 3), "   & ", decimals(sum(hunt0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(hunt0_beta[,4]), 3), "   & ", decimals(median(hunt0_se[,4]), 3), "   & ", decimals(sum(hunt0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Multivariable IVW (IVs only)                 & ", decimals(median(mv0_beta[,1]), 3), "   & ", decimals(median(mv0_se[,1]), 3), "   & ", decimals(sum(mv0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mv0_beta[,2]), 3), "   & ", decimals(median(mv0_se[,2]), 3), "   & ", decimals(sum(mv0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mv0_beta[,3]), 3), "   & ", decimals(median(mv0_se[,3]), 3), "   & ", decimals(sum(mv0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(mv0_beta[,4]), 3), "   & ", decimals(median(mv0_se[,4]), 3), "   & ", decimals(sum(mv0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Corrected weighted bivariate (IVs)        & ", decimals(median(col0_beta[,1]), 3), "   & ", decimals(median(col0_se[,1]), 3), "   & ", decimals(sum(col0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(col0_beta[,2]), 3), "   & ", decimals(median(col0_se[,2]), 3), "   & ", decimals(sum(col0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(col0_beta[,3]), 3), "   & ", decimals(median(col0_se[,3]), 3), "   & ", decimals(sum(col0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(col0_beta[,4]), 3), "   & ", decimals(median(col0_se[,4]), 3), "   & ", decimals(sum(col0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Multivariable IVW (including disease)   & ", decimals(median(mvx0_beta[,1]), 3), "   & ", decimals(median(mvx0_se[,1]), 3), "   & ", decimals(sum(mvx0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mvx0_beta[,2]), 3), "   & ", decimals(median(mvx0_se[,2]), 3), "   & ", decimals(sum(mvx0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(mvx0_beta[,3]), 3), "   & ", decimals(median(mvx0_se[,3]), 3), "   & ", decimals(sum(mvx0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(mvx0_beta[,4]), 3), "   & ", decimals(median(mvx0_se[,4]), 3), "   & ", decimals(sum(mvx0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  cat("Corrected weighted bivariate (disease) & ", decimals(median(colx0_beta[,1]), 3), "   & ", decimals(median(colx0_se[,1]), 3), "   & ", decimals(sum(colx0_p[,1]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(colx0_beta[,2]), 3), "   & ", decimals(median(colx0_se[,2]), 3), "   & ", decimals(sum(colx0_p[,2]<0.05)/times*100, 1), "   & ", sep="")
                                                              cat(decimals(median(colx0_beta[,3]), 3), "   & ", decimals(median(colx0_se[,3]), 3), "   & ", decimals(sum(colx0_p[,3]<0.05)/times*100, 1), "   & ", sep="") # Added '&'
                                                              cat(decimals(median(colx0_beta[,4]), 3), "   & ", decimals(median(colx0_se[,4]), 3), "   & ", decimals(sum(colx0_p[,4]<0.05)/times*100, 1), "   \\\\\n ", sep="") # New scenario 4
  }
