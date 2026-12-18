library(flowCore)
library(ggcyto)
library(tidyverse)
setwd(this.path::here())
# Safe helper for sequential quantile trimming on a flowFrame
trim_quantiles <- function(ff, col, probs = c(0.01, 0.99)) {
  vals <- exprs(ff)[, col]
  q    <- quantile(vals, probs = probs, na.rm = TRUE)
  keep <- !is.na(vals) & vals >= q[1] & vals <= q[2]
  exprs(ff) <- exprs(ff)[keep, , drop = FALSE]
  ff
}

#' Preprocess flow cytometry FCS file
#'
#' @param fcs_path Path to the raw .fcs file.
#' @param transform_method Either "arcsinh" or "biexp".
#' @param cofactor Numeric scalar (e.g., 150) or named vector for arcsinh
#'   transformation: c(cd25 = 150, pd1 = 150, cd69 = 150). Ignored for "biexp".
#' @param trim Logical; if TRUE, sequentially trims cells outside `trim_probs`
#'   across all marker-cycle columns before transformation.
#' @param trim_probs Length-2 numeric vector of lower and upper quantiles to keep.
#'   Default c(0.01, 0.99) removes the bottom 1% and top 1%. Use c(0.0001, 0.99)
#'   to remove the bottom 0.01% and top 1%.
#' @param sample_n Number of unique cells to draw for `latent_samp`.
#' @param seed Random seed for reproducible sampling.
#' @param output_path File path to save the .rds output. Set to NULL to skip saving.
#' @param plot_diagnostics Logical; if TRUE, plots post-transform density curves.
#'
#' @return A list containing `trans_long`, `latent_samp`, and the transformed `flow_frame`.
preprocess_fcs <- function(
    fcs_path,
    transform_method = c("arcsinh", "biexp"),
    cofactor         = 150,
    trim             = TRUE,
    trim_probs       = c(0.01, 0.99),
    sample_n         = 10000,
    seed             = 123,
    output_path      = "data/processed/preprocessed_data.rds",
    plot_diagnostics = FALSE
) {
  transform_method <- match.arg(transform_method)
  
  # Marker channel definitions
  marker_cols <- list(
    cd25 = c("FJComp-FL3_0-A",  "FJComp-FL3_1-A",  "FJComp-FL3_2-A"),
    pd1  = c("FJComp-FL13_0-A", "FJComp-FL13_1-A", "FJComp-FL13_2-A"),
    cd69 = c("FJComp-FL10_0-A", "FJComp-FL10_1-A", "FJComp-FL10_2-A")
  )
  
  # Helper to resolve scalar or per-marker arcsinh cofactors
  get_cofactor <- function(cf, marker) {
    if (length(cf) == 1 && is.null(names(cf))) return(cf)
    if (!marker %in% names(cf)) stop("Missing cofactor for marker: ", marker)
    unname(cf[[marker]])
  }
  
  # 1. Read FCS & gate CD4+ / CD8+ --------------------------------------------
  fcs_path = paste0(getwd(),fcs_path)
  fcs_dat <- read.FCS(fcs_path, transformation = FALSE, truncate_max_range = FALSE)
  
  keep_fl2      <- exprs(fcs_dat)[, "FJComp-FL2_0-A"] < 30000
  exprs(fcs_dat) <- exprs(fcs_dat)[keep_fl2, , drop = FALSE]
  expr_df       <- as.data.frame(exprs(fcs_dat))
  
  sub_idx <- which(
    expr_df$`FJComp-FL7_0-A` > 2000 | expr_df$`FJComp-FL2_0-A` > 5000
  )
  
  cdgated     <- expr_df[sub_idx, , drop = FALSE]
  cdgated_fcs <- fcs_dat
  exprs(cdgated_fcs) <- exprs(fcs_dat)[sub_idx, , drop = FALSE]
  
  cdgated$cdstatus_num <- ifelse(cdgated$`FJComp-FL2_0-A` > 5000, 1, 0)
  
  cdgated_fcs <- fr_append_cols(
    cdgated_fcs,
    matrix(cdgated$cdstatus_num, ncol = 1, dimnames = list(NULL, "cdstatus"))
  )
  
  # 2. Optional percentile trimming & transformation --------------------------
  # Standard arcsinh(x / cofactor) uses a = 0, b = 1 / cofactor, c = 0
  if (transform_method == "arcsinh") {
    transforms <- list(
      cd25 = arcsinhTransform("arcsinh_cd25", a = 0, b = 1 / get_cofactor(cofactor, "cd25"), c = 0),
      pd1  = arcsinhTransform("arcsinh_pd1",  a = 0, b = 1 / get_cofactor(cofactor, "pd1"),  c = 0),
      cd69 = arcsinhTransform("arcsinh_cd69", a = 0, b = 1 / get_cofactor(cofactor, "cd69"), c = 0)
    )
  } else {
    transforms <- list(
      cd25 = biexponentialTransform("biexp_cd25", w = 0),
      pd1  = biexponentialTransform("biexp_pd1",  w = 0),
      cd69 = biexponentialTransform("biexp_cd69", w = 0, b = 0.75, d = 0.75)
    )
  }
  
  processed_ff <- cdgated_fcs
  
  if (plot_diagnostics) {
    old_par <- par(no.readonly = TRUE)
    on.exit(par(old_par), add = TRUE)
  }
  
  for (marker in names(marker_cols)) {
    cols <- marker_cols[[marker]]
    
    if (trim) {
      for (col in cols) {
        processed_ff <- trim_quantiles(processed_ff, col, probs = trim_probs)
      }
    }
    
    processed_ff <- transform(
      processed_ff,
      transformList(cols, transforms[[marker]])
    )
    
    if (plot_diagnostics) {
      par(mfrow = c(1, 3))
      for (i in seq_along(cols)) {
        plot(
          density(exprs(processed_ff)[, cols[i]]),
          main = sprintf("%s Cycle %d (%s)", toupper(marker), i - 1, transform_method)
        )
      }
    }
  }
  
  # 3. Reshape to long format -------------------------------------------------
  transdf          <- as.data.frame(exprs(processed_ff))
  transdf$cdstatus <- factor(transdf$cdstatus, levels = c(1, 0), labels = c("cd4+", "cd8+"))
  transdf$cellId   <- seq_len(nrow(transdf))
  
  trans_long <- transdf %>%
    dplyr::select(cellId, cdstatus, `FJComp-FL2_0-A`:`FJComp-FL10_2-A`) %>%
    pivot_longer(
      cols      = -c(cellId, cdstatus),
      names_to  = c(".value", "block"),
      names_sep = "_"
    ) %>%
    arrange(block, cellId) %>%
    mutate(
      Cycle     = as.numeric(sub("-A$", "", block)),
      Cycle_fac = factor(Cycle)
    )
  
  trans_long = trans_long %>% rename("cd25" = `FJComp-FL3`, "cd4"= `FJComp-FL2`,
                                     "cd8" = `FJComp-FL7`,"POPO" = `FJComp-FL6`,
                                     "cd69" = `FJComp-FL10`, "pd1" = `FJComp-FL13`)
  # 4. Draw reproducible cell sample, sort by (cellId, Cycle) -----------------
  set.seed(seed)
  unique_ids <- unique(trans_long$cellId)
  
  if (length(unique_ids) < sample_n) {
    warning(sprintf(
      "Only %d cells remain after gating/trimming (requested %d); using all available cells.",
      length(unique_ids), sample_n
    ))
    sample_n <- length(unique_ids)
  }
  
  sampled_ids <- sample(unique_ids, sample_n)
  
  latent_samp <- trans_long %>%
    dplyr::filter(cellId %in% sampled_ids) %>%
    arrange(cellId, Cycle) %>%
    as.data.frame()
  
  result <- list(
    trans_long  = trans_long,
    latent_samp = latent_samp,
    flow_frame  = processed_ff
  )
  
  # 5. Save processed data ----------------------------------------------------
  if (!is.null(output_path)) {
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    saveRDS(result[c("trans_long", "latent_samp")], file = output_path)
  }
  
  result
}


preprocess_fcs(transform_method = "arcsinh", fcs_path ="/data/Sample.fcs", output_path = "data/processed/arcsinh_processed.rds")
preprocess_fcs(transform_method = "biexp", fcs_path ="/data/Sample.fcs", output_path = "data/processed/biexp_processed.rds")


