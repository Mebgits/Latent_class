# Preprocessing pipeline:
# 1. Read raw FCS & filter FL2_0-A outliers
# 2. Gate CD4+ / CD8+ cells and assign cdstatus
# 3. Sequentially trim quantiles & apply biexponential transforms (CD25 -> PD-1 -> CD69)
# 4. Reshape to long format & draw a reproducible 10,000-cell modeling sample
# 5. Save `trans_long` and sorted base data.frame `latent_samp` to disk

library(flowCore)
library(ggcyto)
library(tidyverse)

dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# Helper for sequential quantile trimming on a flowFrame
trim_quantiles <- function(ff, col, probs = c(0.01, 0.99)) {
  vals <- exprs(ff)[, col]
  q    <- quantile(vals, probs = probs, na.rm = TRUE)
  exprs(ff) <- exprs(ff)[vals >= q[1] & vals <= q[2], , drop = FALSE]
  ff
}

# 1. Read FCS & gate CD4+ / CD8+ -----------------------------------------------
fcs_path <- "/Users/miroeb/Downloads/Sample.fcs"
fcs_dat  <- read.FCS(fcs_path, transformation = FALSE, truncate_max_range = FALSE)

pData(parameters(fcs_dat))

fcs_dat@exprs <- fcs_dat@exprs[fcs_dat@exprs[, "FJComp-FL2_0-A"] < 30000, ]
expr_df       <- as.data.frame(fcs_dat@exprs)

sub_idx     <- which(expr_df$`FJComp-FL7_0-A` > 2000 | expr_df$`FJComp-FL2_0-A` > 5000)
cdgated     <- expr_df[sub_idx, ]
cdgated_fcs <- fcs_dat
exprs(cdgated_fcs) <- exprs(fcs_dat)[sub_idx, ]

cdgated$cdstatus_num <- ifelse(cdgated$`FJComp-FL2_0-A` > 5000, 1, 0)
cdgated$cdstatus     <- factor(cdgated$cdstatus_num, levels = c(1, 0), labels = c("cd4+", "cd8+"))

cdgated_fcs <- fr_append_cols(
  cdgated_fcs,
  matrix(cdgated$cdstatus_num, ncol = 1, dimnames = list(NULL, "cdstatus"))
)

# 2. Sequential trimming & biexponential transformation ------------------------
# Markers: CD25 = FJComp-FL3, PD-1 = FJComp-FL13, CD69 = FJComp-FL10
transform_dat <- cdgated_fcs

# --- 2a. CD25 (FJComp-FL3): trim [0.01, 0.99], biexp(w = -10) ---
round(sum(exprs(transform_dat)[, "FJComp-FL3_0-A"] > 1e+05) / nrow(exprs(transform_dat)), 4)

transform_dat <- transform_dat %>%
  trim_quantiles("FJComp-FL3_0-A", probs = c(0.01, 0.99)) %>%
  trim_quantiles("FJComp-FL3_1-A", probs = c(0.01, 0.99)) %>%
  trim_quantiles("FJComp-FL3_2-A", probs = c(0.01, 0.99))

biexp_neg10 <- biexponentialTransform("myTransform", w = -10)

after_cd25 <- transform(
  transform_dat,
  transformList(c("FJComp-FL3_0-A", "FJComp-FL3_1-A", "FJComp-FL3_2-A"), biexp_neg10)
)

par(mfrow = c(1, 3))
plot(density(exprs(after_cd25)[, "FJComp-FL3_0-A"]), main = "CD25 Cycle 0")
plot(density(exprs(after_cd25)[, "FJComp-FL3_1-A"]), main = "CD25 Cycle 1")
plot(density(exprs(after_cd25)[, "FJComp-FL3_2-A"]), main = "CD25 Cycle 2")

# --- 2b. PD-1 (FJComp-FL13): trim [0.0001, 0.99] at C0 and [0.01, 0.99] at C1-C2, biexp(w = -10) ---
par(mfrow = c(1, 3))
hist(exprs(transform_dat)[, "FJComp-FL13_0-A"], breaks = 200, main = "Raw PD-1 C0")
hist(exprs(transform_dat)[, "FJComp-FL13_1-A"], breaks = 200, main = "Raw PD-1 C1")
hist(exprs(transform_dat)[, "FJComp-FL13_2-A"], breaks = 200, main = "Raw PD-1 C2")

after_cd25 <- after_cd25 %>%
  trim_quantiles("FJComp-FL13_0-A", probs = c(0.0001, 0.99)) %>%
  trim_quantiles("FJComp-FL13_1-A", probs = c(0.01, 0.99)) %>%
  trim_quantiles("FJComp-FL13_2-A", probs = c(0.01, 0.99))

par(mfrow = c(1, 3))
hist(exprs(after_cd25)[, "FJComp-FL13_0-A"], breaks = 200, main = "Trimmed PD-1 C0")
hist(exprs(after_cd25)[, "FJComp-FL13_1-A"], breaks = 200, main = "Trimmed PD-1 C1")
hist(exprs(after_cd25)[, "FJComp-FL13_2-A"], breaks = 200, main = "Trimmed PD-1 C2")

after_pd1 <- transform(
  after_cd25,
  transformList(c("FJComp-FL13_0-A", "FJComp-FL13_1-A", "FJComp-FL13_2-A"), biexp_neg10)
)

par(mfrow = c(1, 3))
plot(density(exprs(after_pd1)[, "FJComp-FL13_0-A"]), main = "PD-1 Cycle 0")
plot(density(exprs(after_pd1)[, "FJComp-FL13_1-A"]), main = "PD-1 Cycle 1")
plot(density(exprs(after_pd1)[, "FJComp-FL13_2-A"]), main = "PD-1 Cycle 2")

# --- 2c. CD69 (FJComp-FL10): trim [0.01, 0.99], biexp(w = 0) ---
par(mfrow = c(1, 3))
hist(exprs(transform_dat)[, "FJComp-FL10_0-A"], breaks = 200, main = "Raw CD69 C0")
hist(exprs(transform_dat)[, "FJComp-FL10_1-A"], breaks = 200, main = "Raw CD69 C1")
hist(exprs(transform_dat)[, "FJComp-FL10_2-A"], breaks = 200, main = "Raw CD69 C2")

after_pd1 <- after_pd1 %>%
  trim_quantiles("FJComp-FL10_0-A", probs = c(0.01, 0.99)) %>%
  trim_quantiles("FJComp-FL10_1-A", probs = c(0.01, 0.99)) %>%
  trim_quantiles("FJComp-FL10_2-A", probs = c(0.01, 0.99))

par(mfrow = c(1, 3))
hist(exprs(after_pd1)[, "FJComp-FL10_0-A"], breaks = 200, main = "Trimmed CD69 C0")
hist(exprs(after_pd1)[, "FJComp-FL10_1-A"], breaks = 200, main = "Trimmed CD69 C1")
hist(exprs(after_pd1)[, "FJComp-FL10_2-A"], breaks = 200, main = "Trimmed CD69 C2")

biexp_zero <- biexponentialTransform("myTransform", w = 0)

after_cd69 <- transform(
  after_pd1,
  transformList(c("FJComp-FL10_0-A", "FJComp-FL10_1-A", "FJComp-FL10_2-A"), biexp_zero)
)

par(mfrow = c(1, 3))
plot(density(exprs(after_cd69)[, "FJComp-FL10_0-A"]), main = "CD69 Cycle 0")
plot(density(exprs(after_cd69)[, "FJComp-FL10_1-A"]), main = "CD69 Cycle 1")
plot(density(exprs(after_cd69)[, "FJComp-FL10_2-A"]), main = "CD69 Cycle 2")
par(mfrow = c(1, 1))

# 3. Reshape to long format ----------------------------------------------------
transdf          <- as.data.frame(exprs(after_cd69))
transdf$cdstatus <- factor(transdf$cdstatus, levels = c(1, 0), labels = c("cd4+", "cd8+"))
transdf$cellId   <- seq_len(nrow(transdf))

trans_rel <- transdf %>% dplyr::select(`FJComp-FL2_0-A`:`FJComp-FL10_2-A`)

trans_long <- trans_rel %>%
  pivot_longer(
    cols      = 1:18,
    names_to  = c(".value", "block"),
    names_sep = "_"
  ) %>%
  arrange(block)

trans_long$Cycle     <- as.numeric(rep(c(0, 1, 2), each = nrow(trans_long) / 3))
trans_long$cellId    <- rep(transdf$cellId, 3)
trans_long$cdstatus  <- rep(transdf$cdstatus, 3)
trans_long$Cycle_fac <- as.factor(trans_long$Cycle)

# 4. Draw 10,000-cell sample, sort by (cellId, Cycle), and store as data.frame -
set.seed(123)
sampled_ids <- sample(unique(trans_long$cellId), 10000)

latent_samp <- trans_long %>%
  filter(cellId %in% sampled_ids) %>%
  arrange(cellId, Cycle) %>%
  as.data.frame()

# 5. Save processed data for all downstream outcome scripts --------------------
saveRDS(
  list(trans_long = trans_long, latent_samp = latent_samp),
  file = "data/processed/preprocessed_data.rds"
)