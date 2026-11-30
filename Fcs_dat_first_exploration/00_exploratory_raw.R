# Exploratory checks on raw FCS data (untransformed):
# - Structure, SampleID duplicates, 10-cell raw trajectories
# - Cycle 3 PCA
# - Raw lme4 mixed models & duplicate-value checks
# - Raw biomarker histograms across cycles 0-2

library(flowCore)
library(ggcyto)
library(tidyverse)
library(patchwork)
library(lme4)

# 1. Load raw FCS --------------------------------------------------------------
fcs_path <- "/Users/miroeb/Downloads/Sample.fcs"
fcs_dat  <- read.FCS(fcs_path, transformation = FALSE, truncate_max_range = FALSE)

# Notes on channel structure:
# - 0, 1, 2 = repeated measurement cycles; 3 = last time point (functionality; kills cell)
# - 1-16 = physical parameters (FCS = cell size, SSC = granularity; linear scale)
# - 17+  = 6 molecular markers per time point (POPO-1: negative = alive, positive = dead)

summary(fcs_dat)
colnames(fcs_dat)
pData(parameters(fcs_dat))

expr_df <- as.data.frame(fcs_dat@exprs)

# 2. Check for early SampleID duplicates ---------------------------------------
tdub <- expr_df %>%
  dplyr::select(SampleID) %>%
  group_by(SampleID) %>%
  summarise(n = n(), .groups = "drop") %>%
  arrange(desc(n))

sum(tdub[tdub$n > 1, ]$n)

ggplot(expr_df, aes(x = `FJComp-FL2_0-A`)) +
  geom_density()

# 3. Split by time point (_0, _1, _2, _3) --------------------------------------
relevant   <- expr_df %>% dplyr::select(starts_with("FJC"))
split_list <- map(set_names(c("_0", "_1", "_2", "_3")), ~ dplyr::select(relevant, contains(.x)))

for (i in seq_along(split_list)) {
  split_list[[i]]$Time <- i - 1
  split_list[[i]]$Id   <- seq_len(nrow(relevant))
}

split_list <- lapply(split_list, function(x) {
  colnames(x) <- colnames(split_list[[1]])
  x
})

comb <- do.call(rbind, split_list[1:3])
colnames(comb) <- sub("_0", "", colnames(comb))

# 4. Sample trajectories (10 cells) across 6 markers ---------------------------
set.seed(123)
s      <- sample(unique(comb$Id), 10)
subsub <- comb[comb$Id %in% s, ]

plts <- lapply(colnames(subsub)[1:6], function(col_name) {
  ggplot(subsub, aes(x = Time, y = .data[[col_name]], col = as.factor(Id))) +
    geom_line() +
    theme(legend.position = "none")
})
wrap_plots(plts)

# 5. PCA at last time point (Cycle 3) ------------------------------------------
last   <- split_list[[4]] %>% dplyr::select(!c(Time, Id, `FJComp-FL6_0-A`))
mat    <- as.data.frame(as.matrix(t(last)))
s_last <- scale(mat)
colMeans(s_last)

pca <- prcomp(s_last)
summary(pca)
biplot(pca)
pca$rotation
pca$x

# 6. Raw linear mixed models (lme4) & residual checks --------------------------
names(comb) <- gsub("-", "_", names(comb))
comb$Id     <- as.factor(comb$Id)

lmes  <- list()
plots <- list()

for (idx in seq_along(colnames(comb)[1:6])) {
  col_name <- colnames(comb)[idx]
  filtered <- comb %>%
    filter(
      .data[[col_name]] <= quantile(.data[[col_name]], 0.95) &
        .data[[col_name]] >= quantile(.data[[col_name]], 0.025)
    )
  
  form <- reformulate(c("Time", "(Time|Id)"), response = col_name)
  lmes[[idx]] <- lmer(
    form,
    data = filtered,
    control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))
  )
  plots[[idx]] <- plot(lmes[[idx]], resid(., type = "working") ~ fitted(.))
}

plots[[4]]
plot(lmes[[6]], resid(.) ~ fitted(.))

col6      <- colnames(comb)[6]
filtered6 <- comb %>%
  filter(.data[[col6]] <= quantile(.data[[col6]], 0.95) & .data[[col6]] >= -100)

plot(lmes[[6]], resid(., scaled = TRUE) ~ fitted(.), col = as.factor(filtered6$Time))
plot(lmes[[6]], resid(., scaled = TRUE) ~ fitted(.) | Time)

lapply(lmes, summary)

# 7. Duplicate value checks on raw FJComp_FL6_A and Id/Time --------------------
n_val <- comb %>%
  dplyr::select(FJComp_FL6_A) %>%
  group_by(FJComp_FL6_A) %>%
  summarize(n = n(), .groups = "drop")

n_val[n_val$n > 1, ]
n_val[n_val$n > 2, ]

n_time <- comb %>%
  dplyr::select(FJComp_FL6_A, Time) %>%
  group_by(FJComp_FL6_A, Time) %>%
  summarize(n = n(), .groups = "drop")

n_time[n_time$n > 1, ]
n_time[n_time$n > 2, ]
n_time[n_time$n > 3, ]

n_id <- comb %>%
  dplyr::select(Time, Id) %>%
  group_by(Id, Time) %>%
  summarize(n = n(), .groups = "drop")

dup <- n_id %>% filter(Time == 1 & n > 1) %>% arrange(desc(n))
comb[comb$Id == 152917.34375, ]

# 8. Raw scatter & biomarker histograms across 3 cycles ------------------------
s1000 <- sample(unique(comb$Id), 1000)
ggplot(comb[comb$Id %in% s1000, ], aes(x = Time, y = FJComp_FL2_A)) +
  geom_point()

comb_named <- comb
colnames(comb_named)[1:6] <- c("CD4-PerCP", "CD25-APC", "CD8", "POPO-1", "PD1", "CD69P")

comb_dense <- lapply(colnames(comb_named)[1:6], function(col_name) {
  filtered <- comb_named %>%
    filter(
      .data[[col_name]] <= quantile(.data[[col_name]], 0.95) &
        .data[[col_name]] >= quantile(.data[[col_name]], 0.025)
    )
  ggplot(filtered, aes(x = .data[[col_name]])) +
    geom_histogram(bins = 2^7) +
    facet_wrap(vars(as.factor(Time))) +
    labs(title = paste("Biomarker Expression Across 3 Cycles:", col_name))
})

comb_dense[[1]]
wrap_plots(comb_dense)