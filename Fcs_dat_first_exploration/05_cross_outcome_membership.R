# Joint latent class membership comparison across CD69, CD25, and PD-1

library(tidyverse)

cd25_mods <- readRDS("output/models/cd25_models.rds")
pd1_mods  <- readRDS("output/models/pd1_models.rds")
cd69_mods <- readRDS("output/models/cd69_models.rds")

summarize_joint_membership <- function(mod_cd69, mod_cd25, mod_pd1) {
  memberships <- mod_cd69$pprob %>%
    dplyr::select(cellId, cd69 = class) %>%
    inner_join(mod_cd25$pprob %>% dplyr::select(cellId, cd25 = class), by = "cellId") %>%
    inner_join(mod_pd1$pprob  %>% dplyr::select(cellId, pd1  = class), by = "cellId") %>%
    mutate(traject = cd25 + (pd1 - 1) * 4) %>%
    as_tibble()
  
  traj_sum <- memberships %>%
    count(cd69, cd25, pd1, traject) %>%
    mutate(percentage = n / sum(n), .by = cd69) %>%
    arrange(cd69, desc(percentage))
  
  list(memberships = memberships, summary = traj_sum)
}

# 1. Cross-outcome membership: random-slope + cdstatus models (ng = 4, nwg = T)
joint_rslope <- summarize_joint_membership(
  mod_cd69 = cd69_mods$model4_cd69_rslope_cdstatus,
  mod_cd25 = cd25_mods$model4_cd25_rslope_cdstatus,
  mod_pd1  = pd1_mods$model4_pd1_rslope_cdstatus
)
print(joint_rslope$summary, n = 40)

# 2. Cross-outcome membership: gridsearch random-intercept models (ng = 4, nwg = F)
joint_rint <- summarize_joint_membership(
  mod_cd69 = cd69_mods$model4_cd69_rint,
  mod_cd25 = cd25_mods$model4_cd25_rint,
  mod_pd1  = pd1_mods$model4_pd1_rint
)
print(joint_rint$summary, n = 40)

# Inspect CD69 class 1
joint_rint$summary %>% filter(cd69 == 1)