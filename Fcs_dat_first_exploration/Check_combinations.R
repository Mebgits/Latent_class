library(flowCore)
library(tidyverse)
setwd(this.path::here())

biexp_dat = readRDS("data/processed/biexp_processed.rds")

samp = biexp_dat$latent_samp
samp = samp %>% select(cd25,cd69,pd1) %>% mutate(cd25bin = case_when(
      cd25 > median(cd25) ~ 1,
      cd25 < median(cd25) ~ 0),
      cd69bin = case_when(
        cd69 > median(cd25) ~ 1,
        cd69 < median(cd25) ~ 0),
      pd1bin = case_when(
        pd1 > median(cd25) ~ 1,
        pd1 < median(cd25) ~ 0))


samp = samp %>% select(cd25bin,cd69bin,pd1bin)

grid = expand.grid(unique(samp$cd25bin),unique(samp$cd69bin),unique(samp$pd1bin))

samp$combination = 0

for(i in 1:nrow(samp)){
  for(p in 1:nrow(grid)){
    if(sum(samp[i,1:3] == grid[p,])==3){
    samp$combination[i] = p
    }
  }
}

sumtab = table(samp$combination)/sum(table(samp$combination))

grid$perc = sumtab

grid = grid %>% arrange(desc(perc))

grid = grid %>% rename("cd25" = Var1, "cd69" = Var2, "pd1" = Var3)

grid

