# Latent class mixed modeling for PD-1 (FJComp-FL13)

library(tidyverse)
library(lcmm)
library(parallel)
source("R/helpers.R")

dir.create("output/models", recursive = TRUE, showWarnings = FALSE)

prep        <- readRDS("data/processed/preprocessed_data.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp
n_cores     <- max(1, detectCores() - 2)

# 1. Exploratory trajectory plot for PD-1 --------------------------------------
plot_sample_trajectories(trans_long, "FJComp-FL13")

# ==============================================================================
# 2. Model Set A: Random intercept, nwg = TRUE, ng = 1..4 (no cdstatus in fixed)
# ==============================================================================
m1_pd1 <- hlme(
  fixed    = `FJComp-FL13` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp
)

model2_pd1 <- hlme(
  fixed    = `FJComp-FL13` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = TRUE,
  B        = m1_pd1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model3_pd1 <- hlme(
  fixed    = `FJComp-FL13` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = TRUE,
  B        = m1_pd1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model4_pd1 <- hlme(
  fixed    = `FJComp-FL13` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = TRUE,
  B        = m1_pd1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

# Optional 5-class model (commented out as in original script):
# model5_pd1 <- hlme(
#   fixed    = `FJComp-FL13` ~ Cycle_fac,
#   mixture  = ~ Cycle_fac,
#   random   = ~ 1,
#   subject  = "cellId",
#   classmb  = ~ cdstatus,
#   ng       = 5,
#   nwg      = TRUE,
#   B        = m1_pd1,
#   var.time = "Cycle",
#   data     = latent_samp
# )

summary(m1_pd1)
summary(model2_pd1)
summary(model3_pd1)
summary(model4_pd1)
summarytable(m1_pd1, model2_pd1, model3_pd1, model4_pd1)

par(mfrow = c(1, 1))
plot_marginal_pred(m1_pd1,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_pd1, latent_samp, draws = FALSE)
plot_marginal_pred(model3_pd1, latent_samp, draws = FALSE)
plot_marginal_pred(model4_pd1, latent_samp, draws = FALSE)

plot(model4_pd1)
plot_residual_hists(model4_pd1, title_prefix = "PD-1 (ng=4, nwg=T)")

# ==============================================================================
# 3. Model Set B: Random slope on Cycle_fac  in fixed (ng = 4, nwg = T)
# ==============================================================================
model4_pd1_rslope_cdstatus <- hlme(
  fixed    = `FJComp-FL13` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = TRUE,
  var.time = "Cycle",
  data     = latent_samp
)

plot_marginal_pred(model4_pd1_rslope_cdstatus, latent_samp, draws = FALSE)

# ==============================================================================
# 4. Model Set C: Gridsearch random intercept + cdstatus (ng = 1, 4, 6, 8, nwg = F)
# ==============================================================================
m1_pd1_rint <- hlme(
  fixed    = `FJComp-FL13` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  nproc    = n_cores,
  var.time = "Cycle",
  data     = latent_samp
)

model4_pd1_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_pd1_rint,
  hlme(
    fixed    = `FJComp-FL13` ~ Cycle_fac + cdstatus,
    mixture  = ~ Cycle_fac,
    random   = ~ 1,
    subject  = "cellId",
    classmb  = ~ cdstatus,
    ng       = 4,
    nwg      = FALSE,
    nproc    = n_cores,
    var.time = "Cycle",
    data     = latent_samp
  )
)

model6_pd1_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_pd1_rint,
  hlme(
    fixed    = `FJComp-FL13` ~ Cycle_fac + cdstatus,
    mixture  = ~ Cycle_fac,
    random   = ~ 1,
    subject  = "cellId",
    classmb  = ~ cdstatus,
    ng       = 6,
    nwg      = FALSE,
    nproc    = n_cores,
    var.time = "Cycle",
    data     = latent_samp
  )
)

model8_pd1_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_pd1_rint,
  hlme(
    fixed    = `FJComp-FL13` ~ Cycle_fac + cdstatus,
    mixture  = ~ Cycle_fac,
    random   = ~ 1,
    subject  = "cellId",
    classmb  = ~ cdstatus,
    ng       = 8,
    nwg      = FALSE,
    nproc    = n_cores,
    var.time = "Cycle",
    data     = latent_samp
  )
)

summarytable(
  m1_pd1_rint,
  model4_pd1_rint,
  model6_pd1_rint,
  model8_pd1_rint,
  which = c("G", "loglik", "conv", "npm", "AIC", "BIC", "entropy", "%class")
)


check_duplicate_preds(model4_pd1_rint, digits = 3)

# 5. Save PD-1 models ----------------------------------------------------------
saveRDS(
  list(
    m1_pd1                     = m1_pd1,
    model2_pd1                 = model2_pd1,
    model3_pd1                 = model3_pd1,
    model4_pd1                 = model4_pd1,
    model4_pd1_rslope_cdstatus = model4_pd1_rslope_cdstatus,
    m1_pd1_rint                = m1_pd1_rint,
    model4_pd1_rint            = model4_pd1_rint,
    model6_pd1_rint            = model6_pd1_rint,
    model8_pd1_rint            = model8_pd1_rint
  ),
  file = "output/models/pd1_models.rds"
)