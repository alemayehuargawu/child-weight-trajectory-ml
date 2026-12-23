# ==============================================================================
# R00_config_and_data.R
# - Package loading, constants, path resolution (non-destructive), and panel prep
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(stringr)
  library(readr)
  library(ggplot2)
})

has_e1071 <- requireNamespace("e1071", quietly = TRUE)
has_rf    <- requireNamespace("randomForest", quietly = TRUE)
has_gbm   <- requireNamespace("gbm", quietly = TRUE)
has_mgcv  <- requireNamespace("mgcv", quietly = TRUE)
has_pdp   <- requireNamespace("pdp", quietly = TRUE)

if (has_e1071) library(e1071)
if (has_rf)    library(randomForest)
if (has_gbm)   library(gbm)
if (has_mgcv)  library(mgcv)

if (!exists("SEED_MAIN", envir = .GlobalEnv)) {
  SEED_MAIN <- as.integer(Sys.getenv("YL_SEED", unset = "20261202"))
}
if (!exists("N_BOOT", envir = .GlobalEnv)) {
  N_BOOT <- as.integer(Sys.getenv("YL_N_BOOT", unset = "1000"))
}
if (!exists("N_WORKERS", envir = .GlobalEnv)) {
  N_WORKERS <- max(1L, as.integer(Sys.getenv("YL_WORKERS", unset = "1")))
}

if (!exists("DATA_FILE", envir = .GlobalEnv) || !nzchar(DATA_FILE)) {
  env_csv <- Sys.getenv("YL_DATA_CSV", unset = "")
  DATA_FILE <- if (nzchar(env_csv)) env_csv else file.path("data", "Mydata35700.csv")
}

BIRTH_ANCHOR_KG <- c(
  Ethiopia = 3.0,
  India    = 3.0,
  Peru     = 3.2,
  Vietnam  = 3.1
)

out_dir   <- "revision_outputs"
fig_dir   <- file.path(out_dir, "figures")
cache_dir <- file.path(out_dir, "cache")
dir.create(out_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(fig_dir,   showWarnings = FALSE, recursive = TRUE)
dir.create(cache_dir, showWarnings = FALSE, recursive = TRUE)

writeLines(capture.output(sessionInfo()), file.path(out_dir, "session_info.txt"))

prepare_yl_base <- function(raw_df) {
  nm <- names(raw_df)
  map_col <- function(target, candidates) {
    if (!target %in% names(raw_df)) {
      hit <- candidates[candidates %in% nm]
      if (length(hit) > 0) raw_df[[target]] <<- raw_df[[hit[1]]]
    }
  }
  
  map_col("ChildID",             c("Childid", "childid", "child_id", "id"))
  map_col("Age",                 c("Age_yr", "age", "age_yrs"))
  map_col("Residence",           c("Residence_Area", "residence", "area"))
  map_col("Father.Age",          c("Father_Age"))
  map_col("Mother.Age",          c("Mother_Age"))
  map_col("Father.Edu",          c("Father_EducL"))
  map_col("Mother.Edu",          c("Mother_EducL"))
  map_col("AccesstoSafeWater",   c("Dwater_Qlty"))
  map_col("AccesstoSanitation",  c("Toilet_Qlty"))
  map_col("AccesstoElectricity", c("Elec_Qlty"))
  
  stopifnot("ChildID" %in% names(raw_df))
  
  df <- raw_df %>%
    mutate(
      ChildID   = as.character(ChildID),
      Round_chr = as.character(Round),
      Round_num = suppressWarnings(as.numeric(str_extract(Round_chr, "\\d+"))),
      Round     = factor(paste0("Round ", Round_num), levels = paste0("Round ", 1:5)),
      Country   = factor(as.character(Country)),
      Gender    = factor(as.character(Gender)),
      Residence = if ("Residence" %in% names(.)) factor(as.character(Residence)) else factor("Unknown"),
      Age       = suppressWarnings(as.numeric(Age)),
      Weight    = suppressWarnings(as.numeric(Weight))
    ) %>%
    filter(
      !is.na(ChildID),
      !is.na(Round_num),
      Round_num %in% 1:5,
      !is.na(Age),
      !is.na(Weight),
      Weight > 0
    ) %>%
    arrange(ChildID, Round_num) %>%
    distinct(ChildID, Round_num, .keep_all = TRUE)
  
  pool_rare <- function(x, min_prop = 0.01) {
    if (is.null(x)) return(x)
    xc   <- as.character(x)
    tab  <- prop.table(table(xc[!is.na(xc)]))
    rare <- names(tab)[tab < min_prop]
    xc[!is.na(xc) & xc %in% rare] <- "Other_Rare"
    factor(xc)
  }
  
  fac_candidates <- intersect(
    c("Residence", "Father.Edu", "Mother.Edu",
      "AccesstoSafeWater", "AccesstoSanitation", "AccesstoElectricity"),
    names(df)
  )
  for (col in fac_candidates) df[[col]] <- pool_rare(df[[col]])
  
  num_candidates <- intersect(c("Wealth", "HHSize", "Father.Age", "Mother.Age"), names(df))
  for (col in num_candidates) df[[col]] <- suppressWarnings(as.numeric(df[[col]]))
  
  df
}

build_leakage_free_panel <- function(base_df, use_birth_anchor_r2 = TRUE) {
  panel <- base_df %>%
    group_by(ChildID) %>%
    arrange(Round_num, .by_group = TRUE) %>%
    mutate(
      w_tm1   = lag(Weight, 1),
      w_tm2   = lag(Weight, 2),
      age_tm1 = lag(Age, 1),
      age_tm2 = lag(Age, 2),
      r_tm1   = lag(Round_num, 1),
      r_tm2   = lag(Round_num, 2)
    ) %>%
    ungroup() %>%
    filter(Round_num >= 2)
  
  if (use_birth_anchor_r2) {
    anchor_val <- unname(BIRTH_ANCHOR_KG[as.character(panel$Country)])
    anchor_val[is.na(anchor_val)] <- 3.05
    need_r2_anchor <- (panel$Round_num == 2) & is.na(panel$w_tm2) & !is.na(panel$w_tm1)
    panel$w_tm2[need_r2_anchor]   <- anchor_val[need_r2_anchor]
    panel$age_tm2[need_r2_anchor] <- 0.0
    panel$r_tm2[need_r2_anchor]   <- 0
  }
  
  lag_cols <- intersect(
    c("Wealth", "HHSize", "Father.Age", "Mother.Age",
      "Residence", "Father.Edu", "Mother.Edu",
      "AccesstoSafeWater", "AccesstoSanitation", "AccesstoElectricity"),
    names(panel)
  )
  
  panel <- panel %>%
    group_by(ChildID) %>%
    arrange(Round_num, .by_group = TRUE) %>%
    mutate(across(all_of(lag_cols), ~ lag(.x, 1), .names = "{.col}_tm1")) %>%
    ungroup()
  
  dt_hist  <- panel$age_tm1 - panel$age_tm2
  valid_dt <- !is.na(dt_hist) & (dt_hist > 0.05) & !is.na(panel$w_tm1) & !is.na(panel$w_tm2)
  
  panel <- panel %>%
    mutate(
      y_target      = Weight,
      lagged_weight = w_tm1,
      growth_rate   = ifelse(valid_dt, (w_tm1 - w_tm2) / dt_hist, NA_real_),
      horizon_yr    = pmax(Age - age_tm1, 0.1)
    ) %>%
    filter(
      !is.na(y_target),
      !is.na(lagged_weight),
      !is.na(growth_rate),
      is.finite(growth_rate),
      !is.na(Age),
      !is.na(Country),
      !is.na(Gender)
    )
  
  if ("Wealth_tm1" %in% names(panel) && any(!is.na(panel$Wealth_tm1))) {
    panel <- panel %>%
      mutate(
        wealth_tercile = factor(
          dplyr::ntile(Wealth_tm1, 3),
          levels = 1:3,
          labels = c("Tercile 1 (Lowest)", "Tercile 2 (Middle)", "Tercile 3 (Highest)")
        )
      )
  }
  
  panel
}

make_subject_splits <- function(df, test_prop = 0.20, n_folds = 10, seed = SEED_MAIN) {
  set.seed(seed)
  
  strata_tbl <- df %>%
    group_by(ChildID) %>%
    summarise(
      Country   = dplyr::first(as.character(Country)),
      Residence = dplyr::first(as.character(Residence)),
      .groups = "drop"
    ) %>%
    mutate(stratum = paste(Country, Residence, sep = "_"))
  
  test_ids <- character(0)
  for (st in unique(strata_tbl$stratum)) {
    sub_ids <- strata_tbl$ChildID[strata_tbl$stratum == st]
    if (length(sub_ids) > 1L) {
      n_te <- max(1L, min(length(sub_ids) - 1L, round(length(sub_ids) * test_prop)))
      test_ids <- c(test_ids, sample(sub_ids, size = n_te, replace = FALSE))
    }
  }
  
  train_ids <- setdiff(unique(df$ChildID), test_ids)
  stopifnot(length(intersect(train_ids, test_ids)) == 0L)
  
  fold_map <- tibble(
    ChildID = train_ids,
    fold_id = sample(rep(seq_len(n_folds), length.out = length(train_ids)))
  )
  
  train_df <- df %>% filter(ChildID %in% train_ids) %>% left_join(fold_map, by = "ChildID")
  test_df  <- df %>% filter(ChildID %in% test_ids)
  stopifnot(length(intersect(unique(train_df$ChildID), unique(test_df$ChildID))) == 0L)
  
  list(train = train_df, test = test_df)
}