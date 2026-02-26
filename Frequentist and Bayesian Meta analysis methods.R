############################################################
# 
# The following is the R code used to fit the frequentists and Bayesian 
# Meta analyses to the BCG-vaccine data which was obtained from metafor 
# Package in R
# 
# 
############################################################

############################
# 1. Package Installation
# 
# the following packages were required to run the necessary functions
#  and model fitting procedures. 
#  Version the avaliability and nature of packages may varry based on the 
#  version of R you are using

# This specific commands were paackages were run with R version 4.0.1
############################

required_packages <- c(
  "bayesmeta", "meta", "metafor",
  "dmetar", "devtools", "pkgdown"
)

installed <- required_packages %in% rownames(installed.packages())
if(any(!installed)){
  install.packages(required_packages[!installed])
}

# Install dmetar from GitHub if needed
if (!requireNamespace("dmetar", quietly = TRUE)) {
  if (!requireNamespace("devtools", quietly = TRUE)) {
    install.packages("devtools")
  }
  devtools::install_github("MathiasHarrer/dmetar") # this depends on github page 
  # of the publisher, hope not changed or updated.
}

library(bayesmeta)
library(meta)
library(metafor)
library(dmetar)

############################
# 2. Data Preparation
############################

data(dat.bcg)
BCGdat <- dat.bcg

BCGdat <- escalc(
  measure = "OR",
  ai = tpos, bi = tneg,
  ci = cpos, di = cneg,
  data = BCGdat,
  slab = paste(author, year, sep = ", ")
)

############################
# 3. Frequentist Meta-Analysis
#
# The following lines of  code were used to fit the frequentists
# Meta analysis to the data.
############################


# meta package (REML + HK)
frm <- metagen(
  TE = yi,
  seTE = sqrt(vi),
  studlab = paste(author, year, sep = ", "),
  data = BCGdat,
  sm = "OR",
  method.tau = "REML",
  method.random.ci = "HK",
  title = "BCG Vaccine Data"
)

summary(frm)

# metafor package (DL)
rma_dl <- rma(yi, vi, method = "DL", data = BCGdat)
print(rma_dl)

############################
# 4. Forest & Radial Plots

# Note that forest plot is  a powerful graphical procedure in MA
# used to display your MA results graphically with all numerical details 
# Included.'
# this days beside its dependence on single threshold p-value
# it remains to the most prominent method of reporting results in MA
############################

forest(frm,
       header = TRUE,
       layout = "RevMan",
       col.square = "blue",
       col.diamond.random = "red",
       col.diamond.fixed = "green",
       digits.stat = 2)

radial(rma_dl)

############################
# 5. Heterogeneity & Influence

# THIS IS THE MOST IMPORTANT META ANALYSIS STEP THAT MOST STUDIES IGNORE
# WE MUST TRUST OUR DATA WITH CAUTION.
# the end results of analysis might be affected by outliers, influentials
# or just extreme cases. 
# most of current meta analysis procedures ignores this steps even if
# its extremely important
############################

baujat(frm)

inf <- influence(rma_dl)
plot(inf)
plot(inf, layout = c(4,1))

############################
# 6. Funnel Plots
#
# --- One of the most important issue to consider in MA is to check
# the presence of publication bias.
# the most common graphical method to check the presence of 
# Publication bias is thorugh examining the funnel plot
# 
# even if the procedure is quite subjective to the reader,
# Funnel plot remains to be most popular graphical procedure in MA
# to check for the presence of publication bias in the underlying 
# Meta analysis results.

############################

par(mfrow = c(2,2))
funnel(rma_dl, main = "Standard Error")
funnel(rma_dl, yaxis = "vi", main = "Sampling Variance")
funnel(rma_dl, yaxis = "seinv", main = "Inverse SE")
funnel(rma_dl, yaxis = "vinv", main = "Inverse Variance")

par(mfrow = c(1,1))
funnel(rma_dl,
       level = c(90,95,99),
       shade = c("yellow","orange","pink"),
       refline = 0,
       legend = TRUE)

############################
# 7. Publication Bias
# Egger's regression test is a popular numerical method for testing 
# the significance of publication bias
############################

eggers.test(frm)

taf <- trimfill(frm)
funnel(taf)

############################
# 8. GOSH Plot
# This a powerfull statistical procedure used to test the presence of 
# Heterogeneity in our data.
# 
# it is graphical method aims at identifying the number of homogenous 
# subgroups in the data.
############################

sav <- gosh(rma_dl)
plot(sav, out = 13, breaks = 100)

############################
# 9. Subgroup Analysis
############################

frms <- metagen(
  TE = yi,
  seTE = sqrt(vi),
  subgroup = alloc,
  studlab = author,
  data = BCGdat,
  sm = "OR",
  method.tau = "REML",
  method.random.ci = "HK"
)

forest(frms, layout = "RevMan")

# Meta-regression for subgroup differences
srem_mod <- rma(yi, vi, mods = ~ alloc, data = BCGdat)
summary(srem_mod)
regtest(srem_mod)

############################
# 10. Bayesian Meta-Analysis
############################

# Vague prior
ma01 <- bayesmeta(
  y = BCGdat[, "yi"],
  sigma = sqrt(BCGdat[, "vi"]),
  mu.prior.mean = 0,
  mu.prior.sd = 4,
  tau.prior = function(t) dhalfnormal(t, scale = 0.5)
)

print(ma01$summary, digits = 4)

forestplot(ma01, addfit = TRUE, showweights = TRUE)

funnel(ma01,
       level = c(90,95,99),
       shade = c("white","gray55","gray75"),
       refline = 0,
       legend = TRUE)

############################
# 11. Prior Sensitivity
############################

# Jeffreys prior
ma011 <- bayesmeta(BCGdat, tau.prior = "Jeffreys")
print(ma011$summary, digits = 4)

# Half-Cauchy prior
ma012 <- bayesmeta(
  y = BCGdat[, "yi"],
  sigma = sqrt(BCGdat[, "vi"]),
  mu.prior = c(mean = 0, sd = 25),
  tau.prior = function(x) dhalfcauchy(x, scale = 10)
)

print(ma012$summary, digits = 4)

############################
# 12. Informative Prior
############################

tp <- TurnerEtAlPrior(
  outcome = "surgical",
  comparator1 = "pharmacological",
  comparator2 = "placebo / control"
)

ma014 <- bayesmeta(
  BCGdat,
  mu.prior.mean = 0,
  mu.prior.sd = 4,
  tau.prior = tp$dprior
)

print(ma014$summary, digits = 4)

############################
# 13. Posterior Inference
############################

ma014$post.interval(tau.level = 0.95)
ma014$post.interval(mu.level = 0.95)

plot(ma014, main = "Posterior Distribution")

ma014$rposterior(n = 10)

############################
# 14. Shrinkage Estimates
############################

she <- ma014$theta[,1:4]
print(she, digits = 4)

############################
# 15. Posterior Density Plot
############################

x <- seq(-3.5, 0.5, length = 200)

plot(x, ma012$dposterior(mu = x),
     type = "n",
     xlab = "Effect",
     ylab = "Density")

abline(h = 0, v = 0, col = "gray")

lines(x, ma012$dposterior(mu = x), col = "red")
lines(x, ma012$dposterior(mu = x, predict = TRUE), col = "blue")

############################################################
# End of Script
############################################################