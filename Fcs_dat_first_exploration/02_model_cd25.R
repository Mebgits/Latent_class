# Latent class mixed modeling for CD25 (FJComp-FL3)

library(tidyverse)
library(lcmm)
library(parallel)
source("R/helpers.R")

dir.create("output/models", recursive = TRUE, showWarnings = FALSE)

prep        <- readRDS("data/processed/preprocessed_data.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp
n_cores     <- max(1, detectCores() - 2)

# 1. Exploratory plots for CD25 ------------------------------------------------
plot_sample_trajectories(trans_long, "FJComp-FL3")

ggplot(latent_samp, aes(x = `FJComp-FL3`)) +
  geom_density(colour = "red") +
  facet_wrap(~ Cycle_fac)

# ==============================================================================
# 2. Model Set A: Random intercept, nwg = TRUE, ng = 1..5 (no cdstatus in fixed)
# ==============================================================================
m1_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp
)

model2_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = TRUE,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp
)

model3_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = TRUE,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = TRUE,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp
)

model5_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 5,
  nwg      = TRUE,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp
)

summary(m1_cd25)
summary(model2_cd25)
summary(model3_cd25)
summary(model4_cd25)
summary(model5_cd25)
summarytable(m1_cd25, model2_cd25, model3_cd25, model4_cd25, model5_cd25)

par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd25,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model5_cd25, latent_samp, draws = FALSE)

plot_residual_hists(model4_cd25, title_prefix = "CD25 (ng=4, nwg=T)")

plot(model5_cd25)

# ==============================================================================
# 4. Model Set C: Gridsearch random intercept + cdstatus (ng = 1, 4, 6, 8, nwg = F)
# ==============================================================================
m1_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac + cdstatus,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  nproc    = n_cores,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd25_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd25_rint,
  hlme(
    fixed    = `FJComp-FL3` ~ Cycle_fac + cdstatus,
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

model6_cd25_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd25_rint,
  hlme(
    fixed    = `FJComp-FL3` ~ Cycle_fac + cdstatus,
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

model8_cd25_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd25_rint,
  hlme(
    fixed    = `FJComp-FL3` ~ Cycle_fac + cdstatus,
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
  m1_cd25_rint,
  model4_cd25_rint,
  model6_cd25_rint,
  model8_cd25_rint,
  which = c("G", "loglik", "conv", "npm", "AIC", "BIC", "entropy", "%class")
)

# Diagnostics for model4_cd25_rint: duplicates, random effects, cycle 0 pred_m4
plot(model4_cd25_rint)
check_duplicate_preds(model4_cd25_rint, digits = 3)

reffs_df <- model4_cd25_rint$pprob %>%
  dplyr::select(cellId, class) %>%
  left_join(model4_cd25_rint$classpredRE, by = c("cellId", "class")) %>%
  right_join(model4_cd25_rint$pred %>% dplyr::select(cellId, pred_ss, obs), by = "cellId") %>%
  as_tibble()

reffs_df %>% count(cellId, round(intercept, 3), sort = TRUE)

duplicated_preds <- reffs_df %>%
  mutate(round_pred = round(pred_ss, 2)) %>%
  count(round_pred, sort = TRUE)

tp <- reffs_df %>%
  mutate(rounded_pred = round(pred_ss, 2)) %>%
  filter(rounded_pred == duplicated_preds$round_pred[1]) %>%
  arrange(class)
print(tp, n = 20)

hist(model4_cd25_rint$pred$resid_ss)

first_cycle <- which(latent_samp$Cycle_fac == "0")
hist(model4_cd25_rint$pred$pred_m4[first_cycle], main = "CD25 rint: pred_m4 at Cycle 0")

# ==============================================================================
# 5. Model Set D: Gridsearch random intercept + numeric random slope (~ Cycle)
# ==============================================================================
m1_cd25_rint_rslope <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac + cdstatus,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 1,
  nproc    = n_cores,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd25_rint_rslope <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd25_rint_rslope,
  hlme(
    fixed    = `FJComp-FL3` ~ Cycle_fac + cdstatus,
    mixture  = ~ Cycle_fac,
    random   = ~ Cycle,
    subject  = "cellId",
    classmb  = ~ cdstatus,
    ng       = 4,
    nwg      = FALSE,
    nproc    = n_cores,
    var.time = "Cycle",
    data     = latent_samp
  )
)

# Diagnostics for model4_cd25_rint_rslope
plot_residual_hists(model4_cd25_rint_rslope, title_prefix = "CD25 (ng=4, rint+rslope)")
plot(model4_cd25_rint_rslope)
plot(density(model4_cd25_rint_rslope$predRE$intercept), main = "Random intercept density")
plot(density(model4_cd25_rint_rslope$predRE$Cycle),     main = "Random slope density")
plot(model4_cd25_rint_rslope$pred$pred_m, model4_cd25_rint_rslope$pred$resid_m)
postprob(model4_cd25_rint_rslope)

# Verify row alignment (should be ~0) before plotting fit curves
stopifnot(max(abs(latent_samp$`FJComp-FL3` - model4_cd25_rint_rslope$pred$obs), na.rm = TRUE) < 1e-8)

plot(
  model4_cd25_rint_rslope,
  which       = "fit",
  var.time    = "Cycle",
  marg        = FALSE,
  shades      = TRUE,
  break.times = c(-0.5, 0.5, 1.5, 2.5)
)

plot(
  model4_cd25_rint_rslope,
  which       = "fit",
  var.time    = "Cycle",
  marg        = TRUE,
  shades      = TRUE,
  break.times = c(-0.5, 0.5, 1.5, 2.5)
)


# Marginal class trajectories on clean 3-cycle grid (for cd4+)
plot_marginal_pred(model4_cd25_rint_rslope, latent_samp, draws = TRUE, cdstatus_level = "cd4+")
resid_df = model4_cd25_rint_rslope$pred$Cycle
resid_df$Cycle_f = as.factor(resid_df$Cycle)


ggplot(resid_df, aes(x = resid_ss, colour = Cycle_f)) + geom_density() +
  facet_wrap(~Cycle_f)

ggplot(resid_df, aes(x = resid_m, colour = Cycle_f)) + geom_density() +
  facet_wrap(~Cycle_f)


# 1. Confirm `pred_m` uses prior weights: at 3 cycles x 2 cdstatus levels,
#    pred_m takes at most 6 distinct values across all 30,000 rows
length(unique(round(model4_cd25_rint_rslope$pred$pred_m, 4)))

# 2. Compute posterior-weighted marginal residuals (uses pprob instead of prior)
p      <- model4_cd25_rint_rslope$pred
p_long <- model4_cd25_rint_rslope$pprob[
  match(p$cellId, model4_cd25_rint_rslope$pprob$cellId),
  paste0("prob", 1:4)
]
resid_m_post <- p$obs - rowSums(p[, paste0("pred_m", 1:4)] * p_long)

# Compare: `resid_m` stays bimodal; `resid_m_post` should be unimodal/normal
par(mfrow = c(1, 2))
hist(p$resid_m,    breaks = 100, main = "Prior-weighted (resid_m)")
hist(resid_m_post, breaks = 100, main = "Posterior-weighted (obs - pred_m_g)")
par(mfrow = c(1, 1))

plot(rep(model4_cd25_rint_rslope$predRE$Cycle,3), model4_cd25_rint_rslope$pred$resid_ss)


##Add interaction 

m1_cd25_rint_rslope_interact <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac * cdstatus,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 1,
  nproc    = n_cores,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd25_rint_rslope_interact <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd25_rint_rslope_interact,
  hlme(
    fixed    = `FJComp-FL3` ~ Cycle_fac * cdstatus,
    mixture  = ~ Cycle_fac,
    random   = ~ Cycle,
    subject  = "cellId",
    classmb  = ~ cdstatus,
    ng       = 4,
    nwg      = FALSE,
    nproc    = n_cores,
    var.time = "Cycle",
    data     = latent_samp
  )
)

# 6. Save CD25 models ----------------------------------------------------------
saveRDS(
  list(
    m1_cd25                     = m1_cd25,
    model2_cd25                 = model2_cd25,
    model3_cd25                 = model3_cd25,
    model4_cd25                 = model4_cd25,
    model5_cd25                 = model5_cd25,
    model4_cd25_rslope_cdstatus = model4_cd25_rslope_cdstatus,
    m1_cd25_rint                = m1_cd25_rint,
    model4_cd25_rint            = model4_cd25_rint,
    model6_cd25_rint            = model6_cd25_rint,
    model8_cd25_rint            = model8_cd25_rint,
    m1_cd25_rint_rslope         = m1_cd25_rint_rslope,
    model4_cd25_rint_rslope     = model4_cd25_rint_rslope
  ),
  file = "output/models/cd25_models.rds"
)