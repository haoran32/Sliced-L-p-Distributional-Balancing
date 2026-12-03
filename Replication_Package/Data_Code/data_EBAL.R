suppressPackageStartupMessages({
  library(data.table)
  library(DoubleML)
  library(WeightIt)
  library(foreach)
  library(doParallel)
  library(doRNG)
})

method    <- "EBAL"
inference <- "Boot"
SEED      <- 1111L
LEVEL     <- 0.95
B_BOOT    <- 500L
N_CORES   <- 5L

prepare_401k <- function() {
  d <- DoubleML::fetch_401k(return_type = "data.table", instrument = TRUE)
  features <- c("age", "inc", "educ", "fsize", "marr", "twoearn",
                "db", "pira", "hown")
  X <- scale(as.matrix(d[, features, with = FALSE]))
  list(
    Y = as.numeric(d$net_tfa),
    A = as.numeric(d$p401),
    Z = as.integer(d$e401),
    X = X,
    n = nrow(d)
  )
}

weighted_contrast <- function(w, Z, outcome) {
  w1 <- w * Z
  w0 <- w * (1 - Z)
  s1 <- sum(w1)
  s0 <- sum(w0)
  if (!is.finite(s1) || !is.finite(s0) || s1 <= 0 || s0 <= 0) return(NA_real_)
  sum(w1 * outcome) / s1 - sum(w0 * outcome) / s0
}

ebal_late <- function(Y, A, Z, X) {
  if (sum(Z == 1L) == 0L || sum(Z == 0L) == 0L) {
    return(c(late = NA_real_, delta_Y = NA_real_, first_stage = NA_real_))
  }
  
  df_w <- data.frame(Z = Z, X)
  
  w <- tryCatch(
    suppressWarnings(
      WeightIt::weightit(
        Z ~ ., data = df_w, method = "ebal",
        estimand = "ATE", moments = 1, int = FALSE
      )$weights
    ),
    error = function(e) NULL
  )
  
  if (is.null(w) || length(w) != length(Z) || anyNA(w)) {
    return(c(late = NA_real_, delta_Y = NA_real_, first_stage = NA_real_))
  }
  
  w <- as.numeric(w)
  delta_Y     <- weighted_contrast(w, Z, Y)
  first_stage <- weighted_contrast(w, Z, A)
  
  if (!is.finite(delta_Y) || !is.finite(first_stage) || abs(first_stage) < 1e-8) {
    return(c(late = NA_real_, delta_Y = delta_Y, first_stage = first_stage))
  }
  
  c(
    late        = delta_Y / first_stage,
    delta_Y     = delta_Y,
    first_stage = first_stage
  )
}

D <- prepare_401k()
X <- D$X; Z <- D$Z; Y <- D$Y; A <- D$A; n <- D$n

set.seed(SEED)

## 1. 点估计
t0_point <- Sys.time()
pt <- ebal_late(Y = Y, A = A, Z = Z, X = X)
late_est    <- unname(pt["late"])
first_stage <- unname(pt["first_stage"])
t1_point   <- Sys.time()
time_point <- as.numeric(difftime(t1_point, t0_point, units = "secs"))

## 2. 并行 Bootstrap 推断 (B = 500)
t0_inf <- Sys.time()

cl <- makeCluster(N_CORES)
registerDoParallel(cl)

boot_vals <- foreach(
  b = seq_len(B_BOOT),
  .combine = c,
  .packages = c("WeightIt"),
  .export = c("ebal_late", "weighted_contrast")
) %dorng% {
  idx <- sample.int(n, size = n, replace = TRUE)
  res_b <- ebal_late(
    Y = Y[idx], A = A[idx], Z = Z[idx],
    X = X[idx, , drop = FALSE]
  )
  unname(res_b["late"])
}

stopCluster(cl)

se_late  <- sd(boot_vals, na.rm = TRUE)
crit     <- qnorm(1 - (1 - LEVEL) / 2)
ci_lower <- late_est - crit * se_late
ci_upper <- late_est + crit * se_late
ci_len   <- ci_upper - ci_lower

t1_inf        <- Sys.time()
time_interval <- as.numeric(difftime(t1_inf, t0_inf, units = "secs"))

cat(sprintf("Valid bootstrap replicates: %d / %d\n",
            sum(is.finite(boot_vals)), B_BOOT))

RESULT <- data.frame(
  Method        = method,
  Inference     = inference,
  Estimate      = round(late_est, 2),
  First_Stage   = round(first_stage, 4),
  CI_Lower      = round(ci_lower, 2),
  CI_Upper      = round(ci_upper, 2),
  Length        = round(ci_len, 2),
  Time_Point    = round(time_point, 2),
  Time_Interval = round(time_interval, 2),
  stringsAsFactors = FALSE
)

print(RESULT)