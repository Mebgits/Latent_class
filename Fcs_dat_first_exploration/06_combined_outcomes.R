### 
setwd(this.path::here())
library(tidyverse)
library(lcmm)
library(parallel)
source("R/helpers.R")



prep        <- readRDS("data/processed/preprocessed_data.rds")
trans_long  <- prep$trans_long
latent_samp <- prep$latent_samp
n_cores     <- max(1, detectCores() - 2)

##Rename should be done in pre-processing but alas

trans_long = trans_long %>% 
  rename("cd25" = `FJComp-FL3`, "pd1" = `FJComp-FL13` , "cd69" = `FJComp-FL10`)

latent_samp = latent_samp %>% 
  rename("cd25" = `FJComp-FL3`, "pd1" = `FJComp-FL13` , "cd69" = `FJComp-FL10`)


# Step 1: Fit 1-class univariate submodels (one per distinct outcome/process)
sub1_cd25 <- hlme(cd25 ~ Cycle_fac+ cdstatus, random = ~ Cycle, subject = "cellId", ng = 1, data = latent_samp)
sub1_cd69 <- hlme(cd69 ~ Cycle_fac+ cdstatus, random = ~ Cycle, subject = "cellId", ng = 1, data = latent_samp)
sub1_pd1 <- hlme(pd1 ~ Cycle_fac+ cdstatus, random = ~ Cycle, subject = "cellId", ng = 1, data = latent_samp)


# Combine into a 1-class joint model (used as minit for starting values)
m1_joint <- mpjlcmm(
  longitudinal = list(sub1_cd25, sub1_cd69,sub1_pd1),
  subject      = "cellId",
  ng           = 1,
  data         = latent_samp
)

# Step 2: Define 3-class submodel templates WITHOUT running them (maxiter = 0)
sub2_cd25 <- hlme(
  fixed   = cd25 ~ Cycle_fac + cdstatus,
  mixture = ~ cdstatus,
  random  = ~ Cycle,
  subject = "cellId",
  ng      = 4,
  data    = latent_samp,
  B       = sub1_cd25,
  maxiter = 0
)


sub2_cd69 <- hlme(
  fixed   = cd69 ~ Cycle_fac + cdstatus,
  mixture = ~ cdstatus,
  random  = ~ Cycle,
  subject = "cellId",
  ng      = 4,
  data    = latent_samp,
  B       = sub1_cd69,
  maxiter = 0
)

sub2_pd1 <- hlme(
  fixed   = pd1 ~ Cycle_fac + cdstatus,
  mixture = ~ cdstatus,
  random  = ~ Cycle,
  subject = "cellId",
  ng      = 4,
  data    = latent_samp,
  B       = sub1_pd1,
  maxiter = 0
)
# Step 3: Estimate the joint 3-class multivariate model




m3_joint <- gridsearch(
  m = mpjlcmm(
    longitudinal = list(sub2_cd25, sub2_cd69, sub2_pd1),
    subject      = "cellId",
    ng           = 4,
    classmb      = ~ cdstatus,
    data         = latent_samp
  ),
  rep     = 30,
  maxiter = 15,
  minit   = m1_joint,
  cl = n_cores
)
