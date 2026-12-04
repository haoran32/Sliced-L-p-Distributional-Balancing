## ---- configuration -------------------------------------------------------

MAX_REPS        <- 1000L
MAD_MULT        <- 5
TRUE_ATE_MAIN   <- 0   
TRUE_ATE_STRESS <- 6   

METHOD_LABEL <- c(
  IPW       = "IPW",
  CBPS      = "CBPS",
  EBAL      = "Entropy",
  ENTROPY   = "Entropy",
  HAL       = "HAL-IPW",
  `HAL-IPW` = "HAL-IPW",
  HAL_IPW   = "HAL-IPW",
  AIPW      = "AIPW",
  GAUSSIAN  = "MMD-G",
  `MMD-G`   = "MMD-G",
  EBW       = "MMD-EB",
  EB        = "MMD-EB",
  `MMD-EB`  = "MMD-EB",
  SKB       = "MMD-SKB",
  `MMD-SKB` = "MMD-SKB",
  SL1DB     = "SL1DB",
  SL2DB     = "SL2DB"
)
N_ORDER   <- c(1000, 2000, 4000)
INF_ORDER <- c("Wald", "SS", "Boot")

mean_na <- function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE)

fmt_num <- function(v, digits) {
  out <- formatC(round(v, digits), format = "f", digits = digits)
  out[is.na(v) | is.nan(v)] <- "-"
  out
}

## ---- schema harmonization for main & stress ------------------------------

standardize_schema <- function(df, default_ate_true = 0) {
  names(df) <- trimws(names(df))
  
  rename_map <- c(
    Method     = "method",
    Process_ID = "SEED",
    ATE        = "ATE_Est",
    Lower      = "CI_Lower",
    Upper      = "CI_Upper",
    SE         = "SE_AsymptoticNormality",
    Time_CI    = "Time_Interval"
  )
  for (old_nm in names(rename_map)) {
    new_nm <- rename_map[[old_nm]]
    if (old_nm %in% names(df) && !(new_nm %in% names(df))) {
      names(df)[names(df) == old_nm] <- new_nm
    }
  }
  
  df$method <- toupper(sub("_(main|stress)$", "", trimws(as.character(df$method)), ignore.case = TRUE))
  
  if (!("ATE_True" %in% names(df))) {
    df$ATE_True <- default_ate_true
  }
  if (!("Length" %in% names(df))) {
    df$Length <- df$CI_Upper - df$CI_Lower
  }
  if (!("Cover" %in% names(df))) {
    if ("Cover_Length" %in% names(df) && all(df$Cover_Length %in% c(0, 1, TRUE, FALSE, NA))) {
      df$Cover <- as.numeric(df$Cover_Length)
    } else {
      df$Cover <- as.numeric(df$ATE_True >= df$CI_Lower & df$ATE_True <= df$CI_Upper)
    }
  } else {
    df$Cover <- as.numeric(as.logical(df$Cover) | df$Cover == 1)
  }
  if (!("inference" %in% names(df))) {
    df$inference <- ifelse(
      df$method %in% c("IPW", "CBPS", "EBAL", "ENTROPY", "SKB", "MMD-SKB"), "Boot",
      ifelse(df$method %in% c("GAUSSIAN", "MMD-G", "EBW", "EB", "MMD-EB"), "SS", "Wald")
    )
  } else {
    df$inference <- trimws(as.character(df$inference))
  }
  
  for (col in c("SE_AsymptoticNormality", "SEB", "Time_Point", "Time_Interval")) {
    if (!(col %in% names(df))) df[[col]] <- NA_real_
  }
  
  canonical_cols <- c(
    "method", "N", "SEED", "inference", "ATE_Est", "ATE_True",
    "CI_Lower", "CI_Upper", "Cover", "Length",
    "SE_AsymptoticNormality", "SEB", "Time_Point", "Time_Interval"
  )
  df[, canonical_cols]
}

## ---- merged DGP processing function --------------------------------------

process_dgp_group <- function(dgp_name, file_paths, ate_true, apply_filter, out_dir = "Sim_Results_Raw") {
  existing_files <- file_paths[file.exists(file_paths)]
  if (!length(existing_files)) {
    warning("No files found for DGP: ", dgp_name)
    return(invisible(NULL))
  }
  
  cat("\n======================================================\n")
  cat("Processing DGP:", dgp_name,
      "| Files:", paste(basename(existing_files), collapse = " + "),
      "| 5-MAD Filtering:", ifelse(apply_filter, "ON", "OFF (Log Only)"), "\n")
  cat("======================================================\n")
  
  RESULT <- do.call(rbind, lapply(existing_files, function(fp) {
    raw_df <- read.csv(fp, stringsAsFactors = FALSE)
    standardize_schema(raw_df, default_ate_true = ate_true)
  }))
  
  RESULT$Estimator <- factor(METHOD_LABEL[RESULT$method],
                             levels = unique(unname(METHOD_LABEL)))
  RESULT$N         <- factor(RESULT$N, levels = N_ORDER)
  
  ## 1. Filter first 1000 valid replications per cell (Pre-5-MAD baseline)
  RESULT <- RESULT[!is.na(RESULT$Estimator) & !is.na(RESULT$N) &
                     !is.na(RESULT$ATE_Est) & !is.na(RESULT$Cover), ]
  
  if (!nrow(RESULT)) {
    warning("No valid rows left after filtering for DGP: ", dgp_name)
    return(invisible(NULL))
  }
  
  RESULT <- RESULT[order(RESULT$N, RESULT$Estimator, RESULT$inference, RESULT$SEED), ]
  RESULT <- RESULT[!duplicated(RESULT[, c("N", "Estimator", "inference", "SEED")]), ]
  
  RESULT <- do.call(rbind, lapply(
    split(RESULT, list(RESULT$N, RESULT$Estimator, RESULT$inference), drop = TRUE),
    function(df) head(df, MAX_REPS)
  ))
  rownames(RESULT) <- NULL
  
  RESULT_PRE <- RESULT
  
  ## 2. 5-MAD outlier filtering & logging
  outlier_logs <- list()
  filtered_list <- lapply(
    split(RESULT, list(RESULT$N, RESULT$Estimator), drop = TRUE),
    function(d) {
      pt <- d[!duplicated(d$SEED), ]
      pt <- head(pt[order(pt$SEED), ], MAX_REPS)
      
      med_val <- median(pt$ATE_Est, na.rm = TRUE)
      mad_val <- mad(pt$ATE_Est, constant = 1.4826, na.rm = TRUE)
      
      if (apply_filter) {
        keep_idx   <- abs(pt$ATE_Est - med_val) <= MAD_MULT * mad_val
        keep_seeds <- pt$SEED[keep_idx]
        dropped_n  <- sum(!keep_idx)
      } else {
        keep_seeds <- pt$SEED
        dropped_n  <- 0L
      }
      
      outlier_logs[[length(outlier_logs) + 1L]] <<- data.frame(
        n           = as.integer(as.character(pt$N[1])),
        Estimator   = as.character(pt$Estimator[1]),
        Initial     = nrow(pt),
        Dropped     = dropped_n,
        Kept        = length(keep_seeds),
        Median      = round(med_val, 4),
        MAD         = round(mad_val, 4),
        Lower_Bound = round(med_val - MAD_MULT * mad_val, 4),
        Upper_Bound = round(med_val + MAD_MULT * mad_val, 4),
        stringsAsFactors = FALSE
      )
      
      d[d$SEED %in% keep_seeds, ]
    }
  )
  
  RESULT      <- do.call(rbind, filtered_list)
  OUTLIER_LOG <- do.call(rbind, outlier_logs)
  rownames(RESULT)      <- NULL
  rownames(OUTLIER_LOG) <- NULL
  
  OUTLIER_LOG <- OUTLIER_LOG[order(OUTLIER_LOG$n,
                                   match(OUTLIER_LOG$Estimator, levels(RESULT$Estimator))), ]
  log_file <- paste0("Outlier_log_", dgp_name, ".csv")
  write.csv(OUTLIER_LOG, log_file, row.names = FALSE)
  cat("Saved:", log_file, "\n")
  
  ## 3. Assemble & format Summary table
  SUMMARY <- do.call(rbind, lapply(
    split(RESULT, list(RESULT$N, RESULT$Estimator), drop = TRUE),
    function(block) {

      pt    <- block[!duplicated(block$SEED), ]
      pt    <- head(pt[order(pt$SEED), ], MAX_REPS)
      bias  <- mean_na(pt$ATE_Est) - mean_na(pt$ATE_True)
      rmse  <- sqrt(mean_na((pt$ATE_Est - pt$ATE_True)^2))
      seb   <- mean_na(pt$SEB)
      est   <- as.character(pt$Estimator[1])
      n_val <- as.integer(as.character(pt$N[1]))
      
      block_pre   <- RESULT_PRE[RESULT_PRE$N == pt$N[1] & RESULT_PRE$Estimator == est, ]
      pt_pre      <- block_pre[!duplicated(block_pre$SEED), ]
      pt_pre      <- head(pt_pre[order(pt_pre$SEED), ], MAX_REPS)
      time_pt_pre <- mean_na(pt_pre$Time_Point)
      
      do.call(rbind, lapply(split(block, block$inference, drop = TRUE), function(d) {
        inf          <- d$inference[1]
        is_sldb_wald <- (est %in% c("SL1DB", "SL2DB")) && (inf == "Wald")
        pse          <- if (is_sldb_wald) mean_na(d$SE_AsymptoticNormality) else NA_real_
        seb_wald     <- if (is_sldb_wald) mean_na(d$SEB) else seb
        
        d_pre        <- block_pre[block_pre$inference == inf, ]
        time_int_pre <- mean_na(d_pre$Time_Interval)
        
        data.frame(
          n                = n_val,
          Estimator        = est,
          Inference        = inf,
          Reps             = nrow(pt),
          `Valid CIs`      = sum(!is.na(d$Cover)),
          Bias             = fmt_num(bias * 100, 3),
          RMSE             = fmt_num(rmse * 100, 3),
          `RMSE/SEB`       = fmt_num(rmse / seb, 3),
          `Oracle SEB`     = fmt_num(seb * 100, 3),
          PSE              = fmt_num(pse * 100, 3),
          `PSE/SEB`        = fmt_num(pse / seb_wald, 3),
          Coverage         = fmt_num(mean_na(d$Cover), 3),
          `CI Length`      = fmt_num(mean_na(d$Length) * 100, 3),
          `Time Point`     = fmt_num(time_pt_pre, 2),
          `Time Interval`  = fmt_num(time_int_pre, 2),
          check.names      = FALSE,
          row.names        = NULL,
          stringsAsFactors = FALSE
        )
      }))
    }
  ))
  
  SUMMARY <- SUMMARY[order(SUMMARY$n,
                           match(SUMMARY$Estimator, levels(RESULT$Estimator)),
                           match(SUMMARY$Inference, INF_ORDER)), ]
  
  sum_file <- file.path(out_dir, paste0("summary_", dgp_name, ".csv"))
  write.csv(SUMMARY, sum_file, row.names = FALSE)
  cat("Saved:", sum_file, "\n")
  
  invisible(list(summary = SUMMARY, outlier_log = OUTLIER_LOG))
}

## ---- run merged summaries for main & stress ------------------------------

res_main   <- process_dgp_group("main",
                                file.path("Sim_Results_Raw", c("group1_main.csv", "group2_main.csv")),
                                ate_true = TRUE_ATE_MAIN, apply_filter = FALSE)

res_stress <- process_dgp_group("stress",
                                file.path("Sim_Results_Raw", c("group1_stress.csv", "group2_stress.csv")),
                                ate_true = TRUE_ATE_STRESS, apply_filter = TRUE)