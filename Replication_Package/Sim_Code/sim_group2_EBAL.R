args       <- commandArgs(trailingOnly = TRUE)
process_id <- if (length(args) >= 1L) as.numeric(args[1L]) else 0
dgp_type   <- if (length(args) >= 2L) tolower(args[2L]) else "main"

if (!(dgp_type %in% c("main", "stress"))) {
  stop("Invalid dgp_type (args[2]): must be 'main' or 'stress'.")
}

suppressPackageStartupMessages({
  library(WeightIt)
})

Hyperparameter <- expand.grid(
  N    = c(1000, 2000, 4000),
  SEED = 1:1100
)

current_row <- process_id + 1
if (current_row > nrow(Hyperparameter)) {
  stop("Process ID exceeds the number of hyperparameter rows.")
}

current_N    <- Hyperparameter$N[current_row]
current_SEED <- Hyperparameter$SEED[current_row]

generate_dgp <- function(n, seed, dgp = "main", kappa = 1) {
  set.seed(seed)
  
  if (dgp == "main") {
    X <- matrix(runif(n * 10), nrow = n, ncol = 10)
    colnames(X) <- paste0("X", 1:10)
    
    C_X <- (X[, 3] - 0.5)^2 - (X[, 4] - 0.5)^2
    linear_pred_e <- 0.2 - 0.3 * X[, 1] + 0.3 * X[, 2] + 6 * C_X +
      0.05 * rowSums(X[, 5:10, drop = FALSE] - 0.5)
    e_true <- plogis(linear_pred_e)
    
    A <- rbinom(n, size = 1L, prob = e_true)
    
    mu0 <- 0.4 * X[, 1] + 0.4 * X[, 2] + 0.2 * rowSums(X[, 5:10, drop = FALSE])
    mu1 <- mu0 + 1.5 * C_X
    eps <- rnorm(n, mean = 0, sd = 1)
    Y <- ifelse(A == 1L, mu1, mu0) + eps
    ate_true <- 0
    
  } else if (dgp == "stress") {
    X <- matrix(rnorm(n * 10), nrow = n, ncol = 10)
    colnames(X) <- paste0("X", 1:10)
    
    X[, 1] <- X[, 1] + 1        # X1 ~ N(1, 1)
    X[, 2] <- rt(n, df = 5)     # X2 ~ t_5
    
    linear_pred_e <- -as.numeric(X[, 1] > 1) +
      as.numeric(X[, 2] > 0) +
      0.4 * X[, 3]^2 -
      0.4 * X[, 4]^2 +
      0.2 * rowSums(X[, 5:10, drop = FALSE])
    e_true <- plogis(linear_pred_e)
    
    A <- rbinom(n, size = 1L, prob = e_true)
    
    mu0 <- X[, 2]^2 + 0.5 * X[, 2] * X[, 3] + 0.5 * X[, 1] * X[, 4] +
      0.25 * rowSums(X[, 5:10, drop = FALSE])
    mu1 <- mu0 + 6 * kappa * X[, 1]
    
    eps0 <- rnorm(n, mean = 0, sd = 1)
    eps1 <- rnorm(n, mean = 0, sd = 1)
    Y <- ifelse(A == 1L, mu1 + eps1, mu0 + eps0)
    ate_true <- 6 * kappa
  }
  
  psi_oracle <- (A * (Y - mu1) / e_true) -
    ((1 - A) * (Y - mu0) / (1 - e_true)) +
    (mu1 - mu0)
  seb <- sd(psi_oracle) / sqrt(n)
  
  return(list(
    Data     = data.frame(Y = Y, A = A, X),
    SEB      = seb,
    ATE_TRUE = ate_true
  ))
}

weighted_contrast <- function(w, A, Y) {
  w1 <- w * A
  w0 <- w * (1 - A)
  s1 <- sum(w1)
  s0 <- sum(w0)
  if (!is.finite(s1) || !is.finite(s0) || s1 <= 0 || s0 <= 0) return(NA_real_)
  sum(w1 * Y) / s1 - sum(w0 * Y) / s0
}

ebal_point <- function(Data, locY = 1, locA = 2, locX = 3:ncol(Data)) {
  Y <- Data[, locY]
  A <- Data[, locA]
  if (sum(A == 1L) == 0L || sum(A == 0L) == 0L) return(NA_real_)
  
  df_w <- Data[, c(locA, locX), drop = FALSE]
  colnames(df_w)[1] <- "A"
  
  w <- tryCatch(
    suppressWarnings(
      WeightIt::weightit(
        A ~ ., data = df_w, method = "ebal",
        estimand = "ATE", moments = 1, int = FALSE
      )$weights
    ),
    error = function(e) NULL
  )
  if (is.null(w) || length(w) != nrow(Data) || anyNA(w)) return(NA_real_)
  weighted_contrast(as.numeric(w), A, Y)
}

EBAL_boot <- function(Data, true_ate, locY = 1, locA = 2, locX = 3:ncol(Data),
                      B = 500, seed = 1) {
  t0_point <- Sys.time()
  ate_est <- ebal_point(Data, locY = locY, locA = locA, locX = locX)
  t1_point <- Sys.time()
  time_point <- as.numeric(difftime(t1_point, t0_point, units = "secs"))
  
  t0_ci <- Sys.time()
  set.seed(seed)
  n <- nrow(Data)
  boot_vals <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(n, size = n, replace = TRUE)
    boot_vals[b] <- ebal_point(Data[idx, , drop = FALSE],
                               locY = locY, locA = locA, locX = locX)
  }
  
  se_est <- sd(boot_vals, na.rm = TRUE)
  if (is.finite(ate_est) && is.finite(se_est) && se_est > 0) {
    ci_lower <- ate_est - 1.96 * se_est
    ci_upper <- ate_est + 1.96 * se_est
    cover    <- as.integer(ci_lower <= true_ate && true_ate <= ci_upper)
  } else {
    ci_lower <- NA_real_
    ci_upper <- NA_real_
    cover    <- NA_integer_
  }
  t1_ci <- Sys.time()
  time_ci <- as.numeric(difftime(t1_ci, t0_ci, units = "secs"))
  
  return(c(
    ATE        = ate_est,
    SE         = se_est,
    Lower      = ci_lower,
    Upper      = ci_upper,
    Cover      = cover,
    Time_Point = time_point,
    Time_CI    = time_ci
  ))
}

sim_env <- generate_dgp(n = current_N, seed = current_SEED, dgp = dgp_type, kappa = 1)

res <- EBAL_boot(
  Data     = sim_env$Data,
  true_ate = sim_env$ATE_TRUE,
  B        = 500,
  seed     = current_SEED
)

result_df <- data.frame(
  Method     = "EBAL",
  Process_ID = process_id,
  N          = current_N,
  SEED       = current_SEED,
  ATE        = unname(res["ATE"]),
  ATE_True   = sim_env$ATE_TRUE,
  SE         = unname(res["SE"]),
  SEB        = sim_env$SEB,
  Lower      = unname(res["Lower"]),
  Upper      = unname(res["Upper"]),
  Cover      = unname(res["Cover"]),
  Time_Point = unname(res["Time_Point"]),
  Time_CI    = unname(res["Time_CI"])
)

out_file <- paste0("EBAL_", dgp_type, "_Result_", process_id, ".csv")
write.csv(result_df, out_file, row.names = FALSE)