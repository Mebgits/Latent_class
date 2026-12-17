# Latent class mixed modeling for CD25 (FJComp-FL3)

library(tidyverse)
library(lcmm)
library(parallel)
setwd(this.path::here())
source("R/helpers.R")

dir.create("output/models", recursive = TRUE, showWarnings = FALSE)

prep        <- readRDS("data/processed/biexp_processed.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp
n_cores     <- max(1, detectCores() - 2)

latent_samp <- prep$latent_samp %>%
  rename("cd25" = `FJComp-FL3`, "pd1" = `FJComp-FL13`, "cd69" = `FJComp-FL10`)

# ==============================================================================
# 2. Model Set A: Random intercept, nwg = F, ng = 1..5 (no cdstatus in fixed)
# ==============================================================================

m1_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model2_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model3_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model4_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model5_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 5,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model6_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 6,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


model7_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 7,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model8_cd25_rint_biexp <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 8,
  nwg      = F,
  B        = m1_cd25_rint_biexp,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


summarytable(m1_cd25_rint_biexp, model2_cd25_rint_biexp, model3_cd25_rint_biexp, model4_cd25_rint_biexp, model5_cd25_rint_biexp,
             model6_cd25_rint_biexp, model7_cd25_rint_biexp, model8_cd25_rint_biexp)


par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd25_rint_biexp,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd25_rint_biexp, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd25_rint_biexp, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25_rint_biexp, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25_rint_biexp, latent_samp, draws = FALSE)
plot_marginal_pred(model5_cd25_rint_biexp, latent_samp, draws = FALSE)
plot_marginal_pred(model6_cd25_rint_biexp, latent_samp, draws = FALSE)
plot_marginal_pred(model7_cd25_rint_biexp, latent_samp, draws = FALSE)

plot_residual_hists(model2_cd25_rint_biexp)
plot_residual_hists(model3_cd25_rint_biexp)
plot_residual_hists(model4_cd25_rint_biexp, title_prefix = "CD25 (ng=4, nwg=T)")


plot(model4_cd25_rint_biexp)




############################################# Why do we get predictions in between?



model4_cd25_rint_biexp$pred$class = rep(model4_cd25_rint_biexp$pprob$class, each = 3)

model4_cd25_rint_biexp_c1c2 = model4_cd25_rint_biexp$pred %>% filter(class %in% c(1))

samp_ids = sample(unique(model4_cd25_rint_biexp_c1c2$cellId),10)
sub = model4_cd25_rint_biexp_c1c2[model4_cd25_rint_biexp_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))

model4_cd25_rint_biexp_c1c2 = model4_cd25_rint_biexp$pred %>% filter(class %in% c(3))

samp_ids = sample(unique(model4_cd25_rint_biexp_c1c2$cellId),10)
sub = model4_cd25_rint_biexp_c1c2[model4_cd25_rint_biexp_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))


###################################### Make grid search to be sure


model4_cd25_rint_biexp <- gridsearch(
  m = hlme(
    fixed    = `FJComp-FL3` ~ Cycle_fac,
    mixture  = ~ Cycle_fac,
    random   = ~ 1,
    subject  = "cellId",
    classmb  = ~ cdstatus,
    ng       = 4,
    nwg      = T,
    var.time = "Cycle",
    data     = latent_samp,
    nproc    = n_cores
  ),
  rep     = 100,          # number of random starting points
  maxiter = 30,           # max iterations for each preliminary run
  minit   = m1_cd25_rint_biexp  # 1-class model used to generate random starts
)

summary(model4_cd25_rint_biexp)

plot_marginal_pred(model4_cd25_rint_biexp, latent_samp, draws = FALSE)

model4_cd25_rint_biexp$pred$class = rep(model4_cd25_rint_biexp$pprob$class, each = 3)

model4_cd25_rint_biexp_c1c2 = model4_cd25_rint_biexp$pred %>% filter(class %in% c(2))

samp_ids = sample(unique(model4_cd25_rint_biexp_c1c2$cellId),10)
sub = model4_cd25_rint_biexp_c1c2[model4_cd25_rint_biexp_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))

model4_cd25_rint_biexp_c1c2 = model4_cd25_rint_biexp$pred %>% filter(class %in% c(4))

samp_ids = sample(unique(model4_cd25_rint_biexp_c1c2$cellId),10)
sub = model4_cd25_rint_biexp_c1c2[model4_cd25_rint_biexp_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))


plot(model4_cd25_rint_biexp)
############################## arcsinh

prep        <- readRDS("data/processed/arcsinh_processed.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp


m1_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model2_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model3_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model4_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model5_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 5,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model6_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 6,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


model7_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 7,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model8_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 8,
  nwg      = F,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


summarytable(m1_cd25_rint_arcsinh, model2_cd25_rint_arcsinh, model3_cd25_rint_arcsinh, model4_cd25_rint_arcsinh, model5_cd25_rint_arcsinh,
             model6_cd25_rint_arcsinh, model7_cd25_rint_arcsinh, model8_cd25_rint_arcsinh)


par(mfrow = c(1, 1))
plot_marginal_pred(m1_cd25_rint_arcsinh,     latent_samp, draws = FALSE)
plot_marginal_pred(model2_cd25_rint_arcsinh, latent_samp, draws = FALSE)
plot_marginal_pred(model3_cd25_rint_arcsinh, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25_rint_arcsinh, latent_samp, draws = FALSE)
plot_marginal_pred(model4_cd25_rint_arcsinh, latent_samp, draws = FALSE)
plot_marginal_pred(model5_cd25_rint_arcsinh, latent_samp, draws = FALSE)
plot_marginal_pred(model6_cd25_rint_arcsinh, latent_samp, draws = FALSE)
plot_marginal_pred(model7_cd25_rint_arcsinh, latent_samp, draws = FALSE)

plot_residual_hists(model2_cd25_rint_arcsinh)
plot_residual_hists(model3_cd25_rint_arcsinh)
plot_residual_hists(model4_cd25_rint_arcsinh, title_prefix = "CD25 (ng=4, nwg=T)")


plot(model4_cd25_rint_arcsinh)



############### nwg true

model4_cd25_rint_arcsinh <- hlme(
  fixed    = `FJComp-FL3` ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = T,
  B        = m1_cd25_rint_arcsinh,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

plot_marginal_pred(model4_cd25_rint_arcsinh, latent_samp, draws = FALSE)



#######

model4_cd25_rint_arcsinh$pred$class = rep(model4_cd25_rint_arcsinh$pprob$class, each = 3)

model4_cd25_rint_arcsinh_c1c2 = model4_cd25_rint_arcsinh$pred %>% filter(class %in% c(1))

samp_ids = sample(unique(model4_cd25_rint_arcsinh_c1c2$cellId),10)
sub = model4_cd25_rint_arcsinh_c1c2[model4_cd25_rint_arcsinh_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))



model4_cd25_rint_arcsinh_c1c2 = model4_cd25_rint_arcsinh$pred %>% filter(class %in% c(2))

samp_ids = sample(unique(model4_cd25_rint_arcsinh_c1c2$cellId),10)
sub = model4_cd25_rint_arcsinh_c1c2[model4_cd25_rint_arcsinh_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))



model4_cd25_rint_arcsinh_c1c2 = model4_cd25_rint_arcsinh$pred %>% filter(class %in% c(3))

samp_ids = sample(unique(model4_cd25_rint_arcsinh_c1c2$cellId),10)
sub = model4_cd25_rint_arcsinh_c1c2[model4_cd25_rint_arcsinh_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))




model4_cd25_rint_arcsinh_c1c2 = model4_cd25_rint_arcsinh$pred %>% filter(class %in% c(4))

samp_ids = sample(unique(model4_cd25_rint_arcsinh_c1c2$cellId),10)
sub = model4_cd25_rint_arcsinh_c1c2[model4_cd25_rint_arcsinh_c1c2$cellId %in% samp_ids,]


ggplot(sub, aes(x = as.factor(Cycle), y = pred_ss, group = as.factor(cellId), 
                col = "red")) + 
  geom_line() + 
  geom_line(data = sub, aes(x = as.factor(Cycle), y = obs, col = "blue"))

############################## Spline transformation 

prep        <- readRDS("data/processed/biexp_processed.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp
n_cores     <- max(1, detectCores() - 2)

latent_samp <- prep$latent_samp %>%
  rename("cd25" = `FJComp-FL3`, "pd1" = `FJComp-FL13`, "cd69" = `FJComp-FL10`) %>%
  select(-c(`FJComp-FL2`, `FJComp-FL7`, `FJComp-FL6`))






m1_cd25_rint_lcmm <- lcmm(
  fixed    = cd25 ~ factor(Cycle),
  random   = ~ 1,
  subject  = "cellId",
  ng       = 1,
  var.time = "Cycle",
  data     = latent_samp,
  link = "5-quant-splines",
  nproc = n_cores
)

model2_cd25_rint_lcmm <- lcmm(
  fixed    = cd25 ~ factor(Cycle),
  mixture  = ~ factor(Cycle),
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 2,
  nwg      = F,
  link = "5-quant-splines",
  B        = m1_cd25_rint_lcmm,
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model3_cd25_rint_lcmm <- lcmm(
  fixed    = cd25 ~ factor(Cycle),
  mixture  = ~ factor(Cycle),
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 3,
  nwg      = F,
  B        = m1_cd25_rint_lcmm,
  link = "5-quant-splines",
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model4_cd25_rint_lcmm <- lcmm(
  fixed    = cd25 ~ factor(Cycle),
  mixture  = ~ factor(Cycle),
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 4,
  nwg      = F,
  B        = m1_cd25_rint_lcmm,
  link = "5-quant-splines",
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)

model5_cd25_rint_lcmm <- lcmm(
  fixed    = cd25 ~ factor(Cycle),
  mixture  = ~ factor(Cycle),
  random   = ~ 1,
  subject  = "cellId",
  classmb  = ~ cdstatus,
  ng       = 5,
  nwg      = F,
  B        = m1_cd25_rint_lcmm,
  link = "5-quant-splines",
  var.time = "Cycle",
  data     = latent_samp,
  nproc = n_cores
)


summarytable(m1_cd25_rint_lcmm, model2_cd25_rint_lcmm, model3_cd25_rint_lcmm, model4_cd25_rint_lcmm, model5_cd25_rint_lcmm)


# 1. Create a clean grid with one row per unique Cycle
newdata_grid <- latent_samp %>%
  distinct(Cycle, Cycle_fac) %>%
  filter(!is.na(Cycle), !is.na(Cycle_fac)) %>%
  arrange(Cycle) %>% mutate(cdstatus = "cd4+")

# 2. Predict class-specific trajectories
prds_4 <- predictY(
  model4_cd25_rint_lcmm,
  newdata = newdata_grid,
  draws = FALSE,
  var.time = "Cycle",
  methInteg = 1
)

# 3. Plot
plot(prds_4, col = 1:4, lty = 1, lwd = 2, legend.loc = "topleft")

plot(predl4)

prds_5 = predictY(model5_cd25_rint_lcmm, 
                  newdata = newdata_grid, 
                  draws =F, var.time = "Cycle", methInteg = 1)
plot(prds_5)

##### Check actual vs predicted 

prds_4_df = as.data.frame(cbind(prds_4$times,prds_4$pred)) %>% pivot_longer(!Cycle,
                                                                            names_to = "Class",
                                                                            values_to = "preds")

ggplot(latent_samp, aes(x = cd25)) + geom_histogram() + facet_wrap(~Cycle)
model4_cd25_rint_lcmm$pred$class = rep(model4_cd25_rint_lcmm$pprob$class, each = 3)

# Class 1
model4_cd25_rint_lcmm_c1 = model4_cd25_rint_lcmm$pred %>% filter(class %in% c(1))
samp_ids_1 = sample(unique(model4_cd25_rint_lcmm_c1$cellId), 10)
sub_1 = latent_samp[latent_samp$cellId %in% samp_ids_1, ]

ggplot() + 
  geom_line(data = sub_1, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_4_df %>% filter(Class == "Ypred_class1"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 2
model4_cd25_rint_lcmm_c2 = model4_cd25_rint_lcmm$pred %>% filter(class %in% c(2))
samp_ids_2 = sample(unique(model4_cd25_rint_lcmm_c2$cellId), 10)
sub_2 = latent_samp[latent_samp$cellId %in% samp_ids_2, ]

ggplot() + 
  geom_line(data = sub_2, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_4_df %>% filter(Class == "Ypred_class2"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 3
model4_cd25_rint_lcmm_c3 = model4_cd25_rint_lcmm$pred %>% filter(class %in% c(3))
samp_ids_3 = sample(unique(model4_cd25_rint_lcmm_c3$cellId), 10)
sub_3 = latent_samp[latent_samp$cellId %in% samp_ids_3, ]

ggplot() + 
  geom_line(data = sub_3, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_4_df %>% filter(Class == "Ypred_class3"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 4
model4_cd25_rint_lcmm_c4 = model4_cd25_rint_lcmm$pred %>% filter(class %in% c(4))
samp_ids_4 = sample(unique(model4_cd25_rint_lcmm_c4$cellId), 10)
sub_4 = latent_samp[latent_samp$cellId %in% samp_ids_4, ]

ggplot() + 
  geom_line(data = sub_4, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_4_df %>% filter(Class == "Ypred_class4"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))
############### 5 class model

prds_5_df = as.data.frame(cbind(prds_5$times, prds_5$pred)) %>% pivot_longer(!Cycle,
                                                                             names_to = "Class",
                                                                             values_to = "preds")

model5_cd25_rint_lcmm$pred$class = rep(model5_cd25_rint_lcmm$pprob$class, each = 3)

# Class 1
model5_cd25_rint_lcmm_c1 = model5_cd25_rint_lcmm$pred %>% filter(class %in% c(1))
samp_ids_1 = sample(unique(model5_cd25_rint_lcmm_c1$cellId), 10)
sub_1 = latent_samp[latent_samp$cellId %in% samp_ids_1, ]

ggplot() + 
  geom_line(data = sub_1, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_5_df %>% filter(Class == "Ypred_class1"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 2
model5_cd25_rint_lcmm_c2 = model5_cd25_rint_lcmm$pred %>% filter(class %in% c(2))
samp_ids_2 = sample(unique(model5_cd25_rint_lcmm_c2$cellId), 10)
sub_2 = latent_samp[latent_samp$cellId %in% samp_ids_2, ]

ggplot() + 
  geom_line(data = sub_2, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_5_df %>% filter(Class == "Ypred_class2"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 3
model5_cd25_rint_lcmm_c3 = model5_cd25_rint_lcmm$pred %>% filter(class %in% c(3))
samp_ids_3 = sample(unique(model5_cd25_rint_lcmm_c3$cellId), 10)
sub_3 = latent_samp[latent_samp$cellId %in% samp_ids_3, ]

ggplot() + 
  geom_line(data = sub_3, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_5_df %>% filter(Class == "Ypred_class3"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 4
model5_cd25_rint_lcmm_c4 = model5_cd25_rint_lcmm$pred %>% filter(class %in% c(4))
samp_ids_4 = sample(unique(model5_cd25_rint_lcmm_c4$cellId), 10)
sub_4 = latent_samp[latent_samp$cellId %in% samp_ids_4, ]

ggplot() + 
  geom_line(data = sub_4, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_5_df %>% filter(Class == "Ypred_class4"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))

# Class 5
model5_cd25_rint_lcmm_c5 = model5_cd25_rint_lcmm$pred %>% filter(class %in% c(5))
samp_ids_5 = sample(unique(model5_cd25_rint_lcmm_c5$cellId), 10)
sub_5 = latent_samp[latent_samp$cellId %in% samp_ids_5, ]

ggplot() + 
  geom_line(data = sub_5, aes(x = as.factor(Cycle), y = cd25, group = as.factor(cellId),
                              colour = "red")) + 
  geom_point(data = prds_5_df %>% filter(Class == "Ypred_class5"), aes(x = as.factor(Cycle), y = preds, colour = "blue"))



###################################################################



##################################################################




# 6. Save CD25 models ----------------------------------------------------------
saveRDS(
  list(
    m1_cd25                     = m1_cd25,
    model2_cd25                 = model2_cd25,
    model3_cd25                 = model3_cd25,
    model4_cd25                 = model4_cd25,
    model5_cd25                 = model5_cd25,
    model4_cd25_rslope_cdstatus = model4_cd25_rslope_cdstatus,
    m1_cd25_rint_biexp                = m1_cd25_rint_biexp,
    model4_cd25_rint_biexp            = model4_cd25_rint_biexp,
    model6_cd25_rint_biexp            = model6_cd25_rint_biexp,
    model8_cd25_rint_biexp            = model8_cd25_rint_biexp,
    m1_cd25_rint_biexp_rslope         = m1_cd25_rint_biexp_rslope,
    model4_cd25_rint_biexp_rslope     = model4_cd25_rint_biexp_rslope
  ),
  file = "output/models/cd25_models.rds"
)