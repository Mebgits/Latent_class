library(flowCore)
library(tidyverse)
setwd(this.path::here())

biexp_dat = readRDS("data/processed/biexp_processed.rds")

samp = biexp_dat$latent_samp
samp_wide = samp


samp = samp %>% select(cd25,cd69,pd1,Cycle) %>% 
      group_by(Cycle) %>% 
      mutate(cd25bin = case_when(
      cd25 > median(cd25) ~ 1,
      cd25 < median(cd25) ~ 0),
      cd69bin = case_when(
        cd69 > median(cd25) ~ 1,
        cd69 < median(cd25) ~ 0),
      pd1bin = case_when(
        pd1 > median(cd25) ~ 1,
        pd1 < median(cd25) ~ 0))%>%  ungroup() %>%
  select(cd25bin,cd69bin,pd1bin,Cycle) 



grid <- expand.grid(
  cd25bin = unique(samp$cd25bin),
  cd69bin = unique(samp$cd69bin),
  pd1bin  = unique(samp$pd1bin)
) |>
  mutate(combination = row_number())

samp <- left_join(samp, grid, by = c("cd25bin", "cd69bin", "pd1bin"))

grid

grid$perc = table(samp$combination)/sum(table(samp$combination))



samp_wide = samp %>% mutate(id = rep(1:10000, each = 3)) %>%
  pivot_wider(id_cols = id,  names_from = Cycle, values_from = c(cd25bin,cd69bin,pd1bin))


wide_grid = samp_wide[1,-1]
wide_grid[1,] = 1
wide_grid = rbind(wide_grid,0)

whole_grid = expand.grid(wide_grid$cd25bin_0,wide_grid$cd25bin_1,wide_grid$cd25bin_2,
            wide_grid$cd69bin_0,wide_grid$cd69bin_1,wide_grid$cd69bin_2,
            wide_grid$pd1bin_0,wide_grid$pd1bin_1,wide_grid$pd1bin_2)


names(whole_grid) = names(samp_wide)[2:10]

whole_grid = whole_grid %>% mutate(traject = row_number())


traj_res = samp_wide %>% left_join(whole_grid, by = names(whole_grid)[1:9])

res_tab = table(traj_res$traject)/sum(table(traj_res$traject))

whole_grid$val = 0



for(i in 1:nrow(whole_grid)){
  if(whole_grid$traject[i] %in% names(res_tab)){
    whole_grid$val[i] = res_tab[names(res_tab) == whole_grid$traject[i]] 
  }
  else whole_grid$val[i] = 0 
}


whole_grid = whole_grid %>% arrange(desc(val))


ratios = sapply(1:nrow(whole_grid), function(x) sum(whole_grid$val[1:x])/sum(whole_grid$val))

hist(ratios, breaks = 256)

ratios



















































