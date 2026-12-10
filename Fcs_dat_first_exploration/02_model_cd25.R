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

m1_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model2_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model3_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model4_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model5_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 5,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model6_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 6,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


model7_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 7,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model8_cd25_rint <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 8,
  nwg      = F,
  B        = m1_cd25_rint,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


summarytable(m1_cd25_rint, model2_cd25_rint, model3_cd25_rint, model4_cd25_rint, model5_cd25_rint,
             model6_cd25_rint, model7_cd25_rint, model8_cd25_rint)


par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd25_rint,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd25_rint, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd25_rint, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25_rint, latent_samp, draws = FALSE)
plot_marginal_pred(model5_cd25_rint, latent_samp, draws = FALSE)
plot_marginal_pred(model6_cd25_rint,latent_samp, draws = FALSE)
plot_marginal_pred(model7_cd25_rint,latent_samp, draws = FALSE)
plot_marginal_pred(model8_cd25_rint,latent_samp, draws = FALSE)


plot_residual_hists(model4_cd25_rint, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model5_cd25_rint, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model6_cd25_rint, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model7_cd25_rint, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model8_cd25_rint, title_prefix = "CD25 (ng=4, nwg=T)")

plot(model4_cd25_rint)
plot(model5_cd25_rint)
plot(model6_cd25_rint)
plot(model7_cd25_rint)
plot(model8_cd25_rint)


#############################################

m1_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model2_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model3_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model4_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model5_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 5,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model6_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 6,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


model7_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 7,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model8_cd25 <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 8,
  nwg      = F,
  B        = m1_cd25,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

summary(m1_cd25)
summary(model2_cd25)
summary(model3_cd25)
summary(model4_cd25)
summary(model5_cd25)
summarytable(m1_cd25, model2_cd25, model3_cd25, model4_cd25, model5_cd25,
             model6_cd25, model7_cd25, model8_cd25)


par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd25,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model5_cd25, latent_samp, draws = FALSE)
plot_marginal_pred(model6_cd25,latent_samp, draws = FALSE)
plot_marginal_pred(model7_cd25,latent_samp, draws = FALSE)
plot_marginal_pred(model8_cd25,latent_samp, draws = FALSE)


plot_residual_hists(model4_cd25, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model5_cd25, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model6_cd25, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model7_cd25, title_prefix = "CD25 (ng=4, nwg=T)")
plot_residual_hists(model8_cd25, title_prefix = "CD25 (ng=4, nwg=T)")

plot(model4_cd25)
plot(model5_cd25)
plot(model6_cd25)
plot(model7_cd25)
plot(model8_cd25)


summarytable(model4_cd25, model4_cd25_rint,
             model5_cd25, model5_cd25_rint,
             model6_cd25, model6_cd25_rint,
             model7_cd25, model7_cd25_rint,
             model8_cd25, model8_cd25_rint)




























# Diagnostics for model4_cd25_rint: duplicates, random effects, cycle 0 pred_m4
plot(model8_cd25_rint)
check_duplicate_preds(model6_cd25_rint, digits = 3) %>% mutate(s = sum(n))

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

######plot vs observed


plot(
  model5_cd25,
  which       = "fit",
  var.time    = "Cycle",
  marg        = TRUE,
  shades      = TRUE,
  break.times = c(-0.5, 0.5, 1.5, 2.5),
  cex = 0.4,
  legend.loc = "topleft"
)


pred_wClass = model5_cd25$pprob %>% select(cellId,class) %>% 
  right_join(model5_cd25$pred,join_by("cellId")) %>% 
  select(cellId, class, Cycle,obs,pred_ss1:pred_ss5)
  



weighted_w = model5_cd25$pprob %>% select(prob1:prob5) %>% 
             apply(2,function(x) x/sum(x))



w_m = pred_wClass %>%
  arrange(Cycle, match(cellId, model5_cd25$pprob$cellId)) %>%
  group_by(Cycle) %>%
  reframe(
    class        = 1:5,
    w_means_obs  = as.numeric(obs %*% weighted_w),
    w_means_pred = as.numeric(colSums(as.matrix(pick(pred_ss1:pred_ss5)) * weighted_w))
  )

w_m





ggplot(w_m, aes(x = Cycle, y = w_means_pred,
                         group = as.factor(class), colour = as.factor(class))) +
  geom_line() + geom_point(data = w_m, 
                           aes(x = Cycle, y = w_means_obs, 
                               group = as.factor(class),
                               colour = as.factor(class)))



plot(
  model2_cd25,
  which       = "fit",
  var.time    = "Cycle",
  marg        = FALSE,
  shades      = TRUE,
  break.times = c(-0.5, 0.5, 1.5, 2.5),
  cex = 0.4,
  legend.loc = "topleft"
)








#########################
postprob(model5_cd25)
postprob(model6_cd25)
postprob(model7_cd25)
postprob(model8_cd25)

plot_marginal_pred(model4_cd25, data = latent_samp)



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