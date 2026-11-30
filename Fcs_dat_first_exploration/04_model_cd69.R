# Latent class mixed modeling for CD69 (FJComp-FL10)

library(tidyverse)
library(lcmm)
library(parallel)
source("R/helpers.R")

dir.create("output/models", recursive = TRUE, showWarnings = FALSE)

prep        <- readRDS("data/processed/preprocessed_data.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp
n_cores     <- max(1, detectCores() - 2)

# 1. Exploratory trajectory plot for CD69 --------------------------------------
plot_sample_trajectories(trans_long, "FJComp-FL10")

# ==============================================================================
# 2. Model Set A: Random intercept, nwg = TRUE, ng = 1..4 (no cdstatus in fixed)
# ==============================================================================
m1_cd69 <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp
)

model2_cd69 <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = TRUE,
  B        = m1_cd69,
  var.time = "Cycle",
  data     = latent_samp
)

model3_cd69 <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = TRUE,
  B        = m1_cd69,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd69 <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = TRUE,
  B        = m1_cd69,
  var.time = "Cycle",
  data     = latent_samp
)

summary(m1_cd69)
summary(model2_cd69)
summary(model3_cd69)
summary(model4_cd69)
summarytable(m1_cd69, model2_cd69, model3_cd69, model4_cd69)

par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd69,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd69, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd69, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd69, latent_samp, draws = FALSE)

plot(model4_cd69)
plot_residual_hists(model4_cd69, title_prefix = "CD69 (ng=4, nwg=T)")

# --- Deep-dive residual, random-effect, and duplicate-prediction diagnostics ---
pred_ss_mat <- as.matrix(model4_cd69$pred[, paste0("pred_ss", 1:4)])
assigned_cl <- rep(model4_cd69$pprob$class, each = 3)

pred_vs_resid_df <- data.frame(
  preds       = model4_cd69$pred$pred_ss,
  resids      = model4_cd69$pred$resid_ss,
  true        = model4_cd69$pred$obs,
  id          = model4_cd69$pred$cellId,
  class       = assigned_cl,
  cycle       = latent_samp$Cycle,
  nonweighted = pred_ss_mat[cbind(seq_len(nrow(pred_ss_mat)), assigned_cl)]
) %>%
  left_join(
    model4_cd69$classpredRE %>% dplyr::select(id = cellId, class, reffs = intercept),
    by = c("id", "class")
  ) %>%
  mutate(
    rounded           = round(preds, 3),
    resids_class      = true - nonweighted,
    rounded_nonweight = round(nonweighted, 3)
  )

plot(pred_vs_resid_df$preds, pred_vs_resid_df$resids)
abline(h = 0, col = "red")
abline(v = -7.65, col = "red")
abline(h = 2.5, col = "blue")
abline(v = -10, col = "blue")

hist(pred_vs_resid_df$resids, breaks = 200)
hist(pred_vs_resid_df$preds,  breaks = 200)
abline(v = 8.1)
pred_vs_resid_df %>% filter(between(preds, 8, 8.15))

reffs <- pred_vs_resid_df %>%
  group_by(reffs) %>%
  summarize(n = n(), .groups = "drop") %>%
  arrange(desc(n))
hist(reffs$reffs, breaks = 400)

# Duplicate weighted subject-specific predictions
vals_weighted <- pred_vs_resid_df %>%
  group_by(preds_round = round(preds, 3)) %>%
  summarize(n = n(), .groups = "drop") %>%
  arrange(desc(n))

pred_vs_resid_df %>%
  filter(rounded == vals_weighted$preds_round[1]) %>%
  mutate(reffround = round(reffs, 3))

pred_vs_resid_df %>%
  filter(rounded == vals_weighted$preds_round[5]) %>%
  mutate(reffround = round(reffs, 3))

# Class-specific (non-weighted) predictions & residuals
plot(pred_vs_resid_df$nonweighted, pred_vs_resid_df$resids_class)
hist(pred_vs_resid_df$resids_class)

vals_nonweight <- pred_vs_resid_df %>%
  group_by(preds_round_class = round(nonweighted, 2), cycle) %>%
  summarize(n = n(), .groups = "drop") %>%
  arrange(desc(n))

for (k in 1:6) {
  sub_k <- pred_vs_resid_df %>%
    filter(round(nonweighted, 2) == vals_nonweight$preds_round_class[k]) %>%
    mutate(roundreff = round(reffs, 3)) %>%
    dplyr::select(true, rounded, rounded_nonweight, roundreff, class, cycle)
  if (k <= 3) print(summarize(sub_k, rank = k, nclass4 = sum(class == 4)))
  if (k >= 3) print(head(sub_k))
}

# Individual trajectories for 10 cells in class 2
class2  <- pred_vs_resid_df %>% filter(class == 2)
set.seed(123)
id_c2   <- sample(unique(class2$id), 10)
c2_samp <- class2[class2$id %in% id_c2, ]

ggplot(c2_samp, aes(x = cycle, y = true, colour = as.factor(id), group = as.factor(id))) +
  geom_line() +
  labs(title = "CD69 Class 2: Observed trajectories")

ggplot(c2_samp, aes(x = cycle, y = nonweighted, colour = as.factor(id), group = as.factor(id))) +
  geom_line() +
  labs(title = "CD69 Class 2: Non-weighted predicted trajectories")

# Check boundary pile-up near lower tail & low posterior probability cells
pred_vs_resid_df %>%
  mutate(
    rounded_true = round(true, 2),
    in_band      = between(rounded_true, -7.6, -7.4)
  ) %>%
  count(cycle, in_band, sort = TRUE)

pred_vs_resid_df %>%
  summarize(
    min_val = min(true, na.rm = TRUE),
    n       = sum(between(true, min_val, -7.4), na.rm = TRUE)
  )

maxs <- apply(model4_cd69$pprob[, 3:6], 1, max)
sum(maxs < 0.8)

# ==============================================================================
# 3. Model Set B: Random slope on Cycle_fac (ng = 1..4, nwg = T, no cdstatus in fixed)
# ==============================================================================
m1_cd69_rslope <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp
)

model2_cd69_rslope <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = TRUE,
  B        = m1_cd69_rslope,
  var.time = "Cycle",
  data     = latent_samp
)

model3_cd69_rslope <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = TRUE,
  B        = m1_cd69_rslope,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd69_rslope <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = TRUE,
  B        = m1_cd69_rslope,
  var.time = "Cycle",
  data     = latent_samp
)

summary(m1_cd69_rslope)
summary(model2_cd69_rslope)
summary(model3_cd69_rslope)
summary(model4_cd69_rslope)
summarytable(m1_cd69_rslope, model2_cd69_rslope, model3_cd69_rslope, model4_cd69_rslope)

par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd69_rslope,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd69_rslope, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd69_rslope, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd69_rslope, latent_samp, draws = FALSE)

plot(model3_cd69_rslope)
plot(model4_cd69_rslope)
plot(model4_cd69_rslope$pred$pred_ss, model4_cd69_rslope$pred$resid_ss)
hist(model4_cd69_rslope$pred$resid_ss)
check_duplicate_preds(model4_cd69_rslope, digits = 2)

# ==============================================================================
# 4. Model Set C: Random slope on Cycle_fac + cdstatus in fixed (ng = 1..4, nwg = T)
# ==============================================================================
m1_cd69_rslope_cdstatus <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp
)

model2_cd69_rslope_cdstatus <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = TRUE,
  B        = m1_cd69_rslope_cdstatus,
  var.time = "Cycle",
  data     = latent_samp
)

model3_cd69_rslope_cdstatus <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = TRUE,
  B        = m1_cd69_rslope_cdstatus,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd69_rslope_cdstatus <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle_fac,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = TRUE,
  B        = m1_cd69_rslope_cdstatus,
  var.time = "Cycle",
  data     = latent_samp
)

summary(m1_cd69_rslope_cdstatus)
summary(model2_cd69_rslope_cdstatus)
summary(model3_cd69_rslope_cdstatus)
summary(model4_cd69_rslope_cdstatus)

summarytable(
  m1_cd69_rslope_cdstatus,
  model2_cd69_rslope_cdstatus,
  model3_cd69_rslope_cdstatus,
  model4_cd69_rslope_cdstatus
)

summarytable(
  m1_cd69_rslope,          model2_cd69_rslope,          model3_cd69_rslope,          model4_cd69_rslope,
  m1_cd69_rslope_cdstatus, model2_cd69_rslope_cdstatus, model3_cd69_rslope_cdstatus, model4_cd69_rslope_cdstatus
)

par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd69_rslope_cdstatus,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd69_rslope_cdstatus, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd69_rslope_cdstatus, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd69_rslope_cdstatus, latent_samp, draws = FALSE)

# ==============================================================================
# 5. Model Set D: Gridsearch random intercept + cdstatus (ng = 1, 4, 6, 8, nwg = F)
# ==============================================================================
m1_cd69_rint <- hlme(
  fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  nproc    = n_cores,
  var.time = "Cycle",
  data     = latent_samp
)

model4_cd69_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd69_rint,
  hlme(
    fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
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

model6_cd69_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd69_rint,
  hlme(
    fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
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

model8_cd69_rint <- gridsearch(
  rep     = 30,
  maxiter = 15,
  minit   = m1_cd69_rint,
  hlme(
    fixed    = `FJComp-FL10` ~ Cycle_fac + cdstatus,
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
  m1_cd69_rint,
  model4_cd69_rint,
  model6_cd69_rint,
  model8_cd69_rint,
  which = c("G", "loglik", "conv", "npm", "AIC", "BIC", "entropy", "%class")
)

plot(model4_cd69_rint)
check_duplicate_preds(model4_cd69_rint, digits = 3)

# 6. Save CD69 models ----------------------------------------------------------
saveRDS(
  list(
    m1_cd69                     = m1_cd69,
    model2_cd69                 = model2_cd69,
    model3_cd69                 = model3_cd69,
    model4_cd69                 = model4_cd69,
    m1_cd69_rslope              = m1_cd69_rslope,
    model2_cd69_rslope          = model2_cd69_rslope,
    model3_cd69_rslope          = model3_cd69_rslope,
    model4_cd69_rslope          = model4_cd69_rslope,
    m1_cd69_rslope_cdstatus     = m1_cd69_rslope_cdstatus,
    model2_cd69_rslope_cdstatus = model2_cd69_rslope_cdstatus,
    model3_cd69_rslope_cdstatus = model3_cd69_rslope_cdstatus,
    model4_cd69_rslope_cdstatus = model4_cd69_rslope_cdstatus,
    m1_cd69_rint                = m1_cd69_rint,
    model4_cd69_rint            = model4_cd69_rint,
    model6_cd69_rint            = model6_cd69_rint,
    model8_cd69_rint            = model8_cd69_rint
  ),
  file = "output/models/cd69_models.rds"
)