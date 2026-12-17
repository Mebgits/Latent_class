setwd(this.path::here())
library(tidyverse)
library(lcmm)
library(parallel)
source("R/helpers.R")

# ------------------------------------------------------------------------------
# 0. Load data, tune settings & minimize RAM footprint early
# ------------------------------------------------------------------------------
prep        <- readRDS("data/processed/preprocessed_data.rds")
latent_samp <- prep$latent_samp %>%
  rename("cd25" = `FJComp-FL3`, "pd1" = `FJComp-FL13`, "cd69" = `FJComp-FL10`) %>% 
  select(-`FJComp-FL2`,-`FJComp-FL7`,-`FJComp-FL6`)
# Drop unused copies immediately to stay under R's vector memory cap
rm(prep)
gc()

# Lock full-data range & single interior knot (3 knots total = 5 spline params/marker)
safe_median_knot <- function(x, rng) {
  med <- unname(quantile(x, probs = 0.5, na.rm = TRUE))
  if (med <= rng[1] || med >= rng[2]) mean(rng) else med
}

range_cd25 <- range(latent_samp$cd25, na.rm = TRUE)
range_cd69 <- range(latent_samp$cd69, na.rm = TRUE)
range_pd1  <- range(latent_samp$pd1,  na.rm = TRUE)

nodes_cd25 = safe_median_knot(latent_samp$cd25, range_cd25)
nodes_cd69 = safe_median_knot(latent_samp$cd69, range_cd25)
nodes_pd1 = safe_median_knot(latent_samp$pd1, range_cd25)


cat(sprintf("CD25 knots: [%.3f, %.3f, %.3f]\n", range_cd25[1], nodes_cd25, range_cd25[2]))
cat(sprintf("CD69 knots: [%.3f, %.3f, %.3f]\n", range_cd69[1], nodes_cd69, range_cd69[2]))
cat(sprintf("PD1  knots: [%.3f, %.3f, %.3f]\n", range_pd1[1],  nodes_pd1,  range_pd1[2]))

# Tunable speed / memory controls
sub_frac       <- 0.25                          # fraction of cells for gridsearch (0.15 - 0.30)
grid_rep       <- 15L                           # random starts on subsample
grid_maxiter   <- 15L                           # screening iterations per start (nonlinear link)
n_cores        <- max(1L, detectCores() - 2L)
n_grid_workers <- n_cores              # workers for subsample gridsearch(cl = ...)
n_fit_cores    <- n_cores            # cores for full-data mpjlcmm(nproc = ...)

use_fork    <- .Platform$OS.type == "unix"
mla_cluster <- if (use_fork) "FORK" else "SOCK" # clustertype for mpjlcmm(nproc = ...)

# ------------------------------------------------------------------------------
# Step 1: Build a representative cell-level subsample (preserves all levels)
# ------------------------------------------------------------------------------
set.seed(123)

all_cells <- unique(latent_samp$cellId)
n_sub     <- max(200L, as.integer(round(length(all_cells) * sub_frac)))

# Guarantee every Cycle_fac level (and categorical cdstatus level for classmb)
# is included so the subsample design matrix has the exact same parameter vector as full data
must_keep <- unique(c(
  latent_samp$cellId[!duplicated(latent_samp$Cycle_fac)],
  if (is.factor(latent_samp$cdstatus) || length(unique(latent_samp$cdstatus)) <= 20L) {
    latent_samp$cellId[!duplicated(latent_samp$cdstatus)]
  }
))

pool       <- setdiff(all_cells, must_keep)
extra_n    <- min(length(pool), max(0L, n_sub - length(must_keep)))
sub_cells  <- c(must_keep, sample(pool, extra_n))
latent_sub <- latent_samp[latent_samp$cellId %in% sub_cells, ]

stopifnot(
  "Subsample is missing Cycle_fac levels" =
    setequal(unique(latent_sub$Cycle_fac), unique(latent_samp$Cycle_fac))
)
cat(sprintf(
  "Subsample: %d / %d cells (%.1f%%), %d rows\n",
  length(sub_cells), length(all_cells),
  100 * length(sub_cells) / length(all_cells), nrow(latent_sub)
))

# ------------------------------------------------------------------------------
# Step 2: Fit 1-class baseline & 4-class minimal I-spline templates on subsample
# ------------------------------------------------------------------------------
sub1_cd25_sub <- lcmm(
  fixed    = cd25 ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 1,
  link     = "3-manual-splines",
  intnodes = nodes_cd25,
  range    = range_cd25,
  data     = latent_sub,
  maxiter  = 200
)
summary(sub1_cd25_sub)


sub1_cd69_sub <- lcmm(
  fixed    = cd69 ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 1,
  link     = "3-manual-splines",
  intnodes = nodes_cd69,
  range    = range_cd69,
  data     = latent_sub,
  maxiter  = 200
)

summary(sub1_cd69_sub)

sub1_pd1_sub <- lcmm(
  fixed    = pd1 ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 1,
  link     = "3-manual-splines",
  intnodes = nodes_pd1,
  range    = nodes_pd1,
  data     = latent_sub,
  maxiter  = 200
)

summary(sub1_pd1_sub)

stopifnot(
  "sub1_cd25_sub did not converge" = sub1_cd25_sub$conv == 1,
  "sub1_cd69_sub did not converge" = sub1_cd69_sub$conv == 1,
  "sub1_pd1_sub did not converge"  = sub1_pd1_sub$conv == 1
)

m1_sub <- mpjlcmm(
  longitudinal = list(sub1_cd25_sub, sub1_cd69_sub, sub1_pd1_sub),
  subject      = "cellId",
  ng           = 1,
  data         = latent_sub,
  maxiter      = 200,
  nproc        = n_fit_cores,
  clustertype  = mla_cluster
)

stopifnot("m1_sub did not converge (required for gridsearch)" = m1_sub$conv == 1)

sub2_cd25_sub <- lcmm(
  fixed    = cd25 ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 4,
  link     = "3-manual-splines",
  intnodes = nodes_cd25,
  range    = range_cd25,
  data     = latent_sub,
  B        = sub1_cd25_sub,
  maxiter  = 0
)

sub2_cd69_sub <- lcmm(
  fixed    = cd69 ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 4,
  link     = "3-manual-splines",
  intnodes = nodes_cd69,
  range    = range_cd69,
  data     = latent_sub,
  B        = sub1_cd69_sub,
  maxiter  = 0
)

sub2_pd1_sub <- lcmm(
  fixed    = pd1 ~ Cycle_fac,
  mixture  = ~ Cycle_fac,
  random   = ~ Cycle,
  subject  = "cellId",
  ng       = 4,
  link     = "3-manual-splines",
  intnodes = nodes_pd1,
  range    = range_pd1,
  data     = latent_sub,
  B        = sub1_pd1_sub,
  maxiter  = 0
)

rm(sub1_cd25_sub, sub1_cd69_sub, sub1_pd1_sub)
gc()

# ------------------------------------------------------------------------------
# Step 3: Stage 1 — Parallel gridsearch() on subsample to find starting values
# ------------------------------------------------------------------------------
t_sub <- proc.time()

cl <- if (n_grid_workers > 1L) {
  makeCluster(n_grid_workers, type = if (use_fork) "FORK" else "PSOCK")
} else {
  NULL
}

# On Windows (PSOCK), export subsample objects AND knot/range symbols used in stored calls
if (!is.null(cl) && !use_fork) {
  clusterExport(
    cl,
    c(
      "sub2_cd25_sub", "sub2_cd69_sub", "sub2_pd1_sub",
      "latent_sub", "m1_sub",
      "range_cd25", "range_cd69", "range_pd1",
      "nodes_cd25", "nodes_cd69", "nodes_pd1"
    )
  )
}

# Keep `longitudinal` as 1st arg; do NOT set nproc inside gridsearch()
m_sub <- tryCatch(
  gridsearch(
    m = mpjlcmm(
      longitudinal = list(sub2_cd25_sub, sub2_cd69_sub, sub2_pd1_sub),
      subject      = "cellId",
      ng           = 4,
      classmb      = ~ cdstatus,
      data         = latent_sub,
      maxiter      = 200
    ),
    rep     = grid_rep,
    maxiter = grid_maxiter,
    minit   = m1_sub,
    cl      = cl
  ),
  finally = {
    if (!is.null(cl)) stopCluster(cl)
  }
)

cat(sprintf(
  "\nSubsample gridsearch done in %.1f min | conv = %d | loglik = %.2f\n",
  (proc.time() - t_sub)[["elapsed"]] / 60, m_sub$conv, m_sub$loglik
))
saveRDS(m_sub, "m_sub_grid_splines3.rds")

rm(m1_sub, latent_sub)
gc()

# ------------------------------------------------------------------------------
# Step 4: Stage 2 — Single full-data mpjlcmm() fit using nproc
# ------------------------------------------------------------------------------
t_full <- proc.time()

m <- mpjlcmm(
  longitudinal = list(sub2_cd25_sub, sub2_cd69_sub, sub2_pd1_sub),
  subject      = "cellId",
  ng           = 4,
  classmb      = ~ cdstatus,
  data         = latent_samp,
  B            = m_sub$best,
  maxiter      = 200,
  nproc        = n_fit_cores,
  clustertype  = mla_cluster,
  verbose      = TRUE,
  partialH = TRUE
)

# If final fit still hit maxiter (conv == 2), resume directly from m$best
if (m$gconv[1] > 1e-4 & m$gconv[2] >1e-4) {
  message("Fit not complete; continuing from m$best...")
  m <- mpjlcmm(
    longitudinal = list(sub2_cd25_sub, sub2_cd69_sub, sub2_pd1_sub),
    subject      = "cellId",
    ng           = 4,
    classmb      = ~ cdstatus,
    data         = latent_samp,
    B            = m$best,
    maxiter      = 200,
    nproc        = n_fit_cores,
    clustertype  = mla_cluster,
    verbose      = TRUE
  )
}

if (m$gconv[1] > 1e-4 & m$gconv[2] >1e-4) {
  message("Fit not complete; continuing from m$best...")
  m <- mpjlcmm(
    longitudinal = list(sub2_cd25_sub, sub2_cd69_sub, sub2_pd1_sub),
    subject      = "cellId",
    ng           = 4,
    classmb      = ~ cdstatus,
    data         = latent_samp,
    B            = m$best,
    maxiter      = 500,
    nproc        = n_fit_cores,
    clustertype  = mla_cluster,
    verbose      = TRUE
  )
}

cat(sprintf(
  "\nFull-data fit done in %.1f min | conv = %d | loglik = %.2f\n",
  (proc.time() - t_full)[["elapsed"]] / 60, m$conv, m$loglik
))
saveRDS(m, "m_joint_splines3.rds")

# ------------------------------------------------------------------------------
# Step 5: Convergence & class diagnostics
# ------------------------------------------------------------------------------
cat("\nConvergence code (1 = converged):", m$conv, "\n")
cat("gconv (B, L, G):", m$gconv, "\n")
cat("Log-likelihood:", m$loglik, "\n\n")
postprob(m)

if (m$conv != 1) {
  warning("Model still did not strictly converge. Inspect m$best for near-zero I-splines* weights, near-zero varcov terms, or large classmb betas.")
}

# ------------------------------------------------------------------------------
# Step 6: Inject joint estimates into lightweight templates (bypasses update(m))
# ------------------------------------------------------------------------------
inject_submodels <- function(m, sub_list) {
  n_long <- vapply(sub_list, function(s) as.integer(length(s$best) - s$N[1]), integer(1))
  offset <- as.integer(length(m$best) - sum(n_long))
  
  if (offset != as.integer(m$N[1])) {
    warning(sprintf(
      "Parameter count mismatch: offset = %d, m$N[1] = %d. Inspect the table below.",
      offset, as.integer(m$N[1])
    ))
  }
  
  out <- vector("list", length(sub_list))
  pos <- offset
  
  for (k in seq_along(sub_list)) {
    s <- sub_list[[k]]
    idx_m <- (pos + 1L):(pos + n_long[k])
    idx_s <- (as.integer(s$N[1]) + 1L):length(s$best)
    
    cat(sprintf("\n--- Submodel %d (%d longitudinal params) ---\n", k, n_long[k]))
    print(data.frame(
      submodel = names(s$best)[idx_s],
      joint_m  = names(m$best)[idx_m]
    ))
    
    s$best[idx_s] <- m$best[idx_m]
    s$conv <- m$conv
    out[[k]] <- s
    pos <- pos + n_long[k]
  }
  out
}

submodels <- inject_submodels(m, list(sub2_cd25_sub, sub2_cd69_sub, sub2_pd1_sub))

# ------------------------------------------------------------------------------
# Step 7: Compute & plot class-specific trajectories on a compact cycle grid
# ------------------------------------------------------------------------------
cycle_map <- unique(latent_samp[, c("Cycle", "Cycle_fac")])
cycle_map <- cycle_map[order(cycle_map$Cycle), ]

newdat <- data.frame(
  Cycle     = cycle_map$Cycle,
  Cycle_fac = cycle_map$Cycle_fac
)

summary(m)

pred_cd25 <- predictY(submodels[[1]], newdata = newdat, var.time = "Cycle", draws = FALSE)
pred_cd69 <- predictY(submodels[[2]], newdata = newdat, var.time = "Cycle", draws = FALSE)
pred_pd1  <- predictY(submodels[[3]], newdata = newdat, var.time = "Cycle", draws = FALSE)

par(mfrow = c(1, 3))
plot(pred_cd25, main = "CD25 (3-knot spline)", xlab = "Cycle", ylab = "Predicted CD25", legend.loc = "topleft", cex = 0.5)
plot(pred_cd69, main = "CD69 (3-knot spline)", xlab = "Cycle", ylab = "Predicted CD69", legend.loc = "topleft", cex = 0.5)
plot(pred_pd1,  main = "PD1 (3-knot spline)",  xlab = "Cycle", ylab = "Predicted PD1",  legend.loc = "topleft", cex = 0.5)