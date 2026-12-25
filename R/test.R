
#' Sup-Wald test for regime effects in nonlinear threshold regression
#'
#' @description
#' Performs a Sup-Wald test for the existence of regime effects in a
#' nonlinear threshold regression model with a regime boundary approximated
#' by random Fourier features. Critical values and p-values are obtained
#' using a dependent wild bootstrap.
#'
#' @param Y A numeric response vector of length \code{n}.
#' @param X An \code{n x d} matrix of regression covariates.
#' @param Z An \code{n x p} matrix of state variables entering the nonlinear
#' regime boundary.
#' @param U A numeric threshold variable of length \code{n}.
#' @param rff_dim Number of random Fourier features. Default is \code{20}.
#' @param sigma_h Positive multiplier on standard Gaussian frequencies.
#' @param n_grid Number of candidate boundary functions used to approximate
#' the supremum. Default is \code{25}.
#' @param B Number of dependent wild bootstrap replications.
#' Default is \code{399}.
#' @param hac_lag Bartlett truncation lag. Default is max(1, floor(log(n))).
#' @param dwb_bandwidth Bartlett multiplier bandwidth. The default is the
#' integer part of the cube root of n. The simulation uses hac_lag + 1.
#' @param trim Optional minimum full-sample share in each regime, in [0, 0.5).
#' Zero disables this candidate filter.
#' @param c_pi Nonnegative multiplier for candidate-specific boundary trimming
#' as in \code{\link{TRM.RFF}}. Zero uses full-sample Wald statistics
#' (default). Use 0.1 for the three-state simulation. Candidate masks are
#' held fixed across draws and scores retain the original time indices.
#' @param rff_seed Random seed used to generate the random Fourier features.
#' Default is \code{1}.
#' @param grid_seed Random seed used to generate the candidate boundary grid.
#' Default is \code{999}.
#' @param bootstrap_seed Optional random seed for the bootstrap. If
#' \code{NULL}, the current random-number state is used.
#' @param parallel Logical indicating whether the bootstrap replications
#' should be computed in parallel. Default is \code{FALSE}.
#' @param n_cores Number of parallel workers. If \code{NULL}, the number of
#' available cores minus one is used. This argument is ignored when
#' \code{parallel = FALSE}.
#' @param keep_boot Logical indicating whether bootstrap statistics should
#' be included in the returned object. Default is \code{FALSE}.
#' @param ... Additional arguments (currently unused).
#'
#' @return An object of class \code{"supWald.RFF"} containing:
#' \itemize{
#'   \item \code{statistic}: the observed Sup-Wald statistic.
#'   \item \code{p.value}: the dependent-wild-bootstrap p-value.
#'   \item \code{parameter}: the number of tested regime-shift coefficients.
#'   \item \code{B}: the number of bootstrap replications.
#'   \item \code{valid_grid}: the number of valid candidate regime partitions.
#'   \item \code{max_index}: the candidate-grid index attaining the observed
#'   supremum.
#'   \item \code{pi_T}, \code{trim_rate}: common half-width and mean fraction
#'   discarded across grid candidates.
#'   \item \code{candidate_trim_rate}: discarded fraction for each candidate.
#'   \item \code{tuning}: lag, bandwidth, share filter and boundary multiplier.
#'   \item \code{candidate_gamma}, \code{rff}: unit-norm grid columns including
#'   the boundary intercept, and the fitted feature map.
#'   \item \code{wald}: the candidate-specific Wald statistics.
#'   \item \code{boot_stats}: bootstrap Sup-Wald statistics when
#'   \code{keep_boot = TRUE}.
#'   \item \code{parallel}: whether parallel computation was used.
#'   \item \code{n_cores}: number of workers used for the bootstrap.
#'   \item \code{call}: the matched function call.
#' }
#'
#' @details
#' The null hypothesis is
#' \deqn{
#' H_0: \beta_0 = 0,
#' }
#' corresponding to the absence of regime effects. Under the null, the
#' nonlinear regime boundary is not identified. The test therefore computes
#' Wald statistics over a collection of candidate regime boundaries and uses
#' their maximum as the test statistic.
#'
#' Candidate boundaries are constructed using random Fourier features.
#' For each candidate boundary, observations are classified into two regimes,
#' and a HAC covariance estimator is used to construct the corresponding
#' Wald statistic for the regime-shift coefficients.
#'
#' Because the boundary is unidentified under the null, the null distribution
#' of the Sup-Wald statistic is approximated using a dependent wild bootstrap.
#' Bootstrap samples are generated from the null-restricted regression
#' \deqn{
#' Y_t = X_t^\top \alpha_0 + \varepsilon_t.
#' }
#'
#' The null regression uses all rows. The bootstrap p-value is
#' \code{(1 + sum(boot_stats >= statistic))/(B + 1)}.
#' Candidates retaining fewer than 10 percent of rows, with fewer than
#' one residual degree of freedom or singular designs are excluded.
#' Parallel computation is implemented using a multisession backend and is
#' therefore supported on both Windows and Unix-like operating systems.
#'
#' @export
#'
#' @examples
#' dat <- generate_AR(n = 500, seed = 123)
#'
#' ## Sequential computation
#' test <- supWald.RFF(
#'   Y = dat$Y,
#'   X = dat$X,
#'   Z = dat$Z,
#'   U = dat$U,
#'   rff_dim = 15,
#'   sigma_h = 1,
#'   n_grid = 25,
#'   B = 39, bootstrap_seed = 123, keep_boot = TRUE,
#'   parallel = FALSE
#' )
#'
#' test
#'
#' \dontrun{
#' ## Parallel computation using 4 workers
#' test_parallel <- supWald.RFF(
#'   Y = dat$Y,
#'   X = dat$X,
#'   Z = dat$Z,
#'   U = dat$U,
#'   rff_dim = 15,
#'   sigma_h = 1,
#'   n_grid = 25,
#'   B = 399,
#'   parallel = TRUE,
#'   n_cores = 4,
#'   bootstrap_seed = 123
#' )
#'
#' test_parallel
#' }
supWald.RFF <- function(
    Y,
    X,
    Z,
    U,
    rff_dim = 20L,
    sigma_h = 0.5,
    n_grid = 25L,
    B = 399L,
    hac_lag = max(1L, floor(log(length(Y)))),
    dwb_bandwidth = max(1L, floor(length(Y)^(1/3) + 1e-10)),
    trim = 0,
    rff_seed = 1L,
    grid_seed = 999L,
    bootstrap_seed = NULL,
    parallel = FALSE,
    n_cores = NULL,
    keep_boot = FALSE,
    c_pi = 0,
    ...
) {

  ## ------------------------------------------------------------
  ## Input checks
  ## ------------------------------------------------------------

  Y <- as.numeric(Y)
  U <- as.numeric(U)
  X <- as.matrix(X)
  Z <- as.matrix(Z)

  n <- length(Y)
  p_x <- ncol(X)

  validate_inputs(Y, X, Z, U, rff_dim, sigma_h)
  check_count(B, "B")
  check_count(n_grid, "n_grid")
  check_count(hac_lag, "hac_lag", 0, n - 1)
  pi_T <- get_pi_T(n, ncol(Z), c_pi)
  stopifnot(length(trim) == 1L, is.finite(trim),
            length(dwb_bandwidth) == 1L, is.finite(dwb_bandwidth),
            is.logical(keep_boot), length(keep_boot) == 1L, !is.na(keep_boot))
  if (trim < 0 || trim >= 0.5)
    stop("trim must lie in [0, 0.5).")

  if (dwb_bandwidth <= 0)
    stop("dwb_bandwidth must be positive.")

  if (!is.logical(parallel) || length(parallel) != 1L || is.na(parallel))
    stop("parallel must be TRUE or FALSE.")

  ## ------------------------------------------------------------
  ## Number of workers
  ## ------------------------------------------------------------

  check_count(grid_seed, "grid_seed", 0)
  check_count(rff_seed, "rff_seed", 0)
  if (!is.null(bootstrap_seed)) check_count(bootstrap_seed, "bootstrap_seed", 0)
  if (parallel) {

    if (!requireNamespace("future", quietly = TRUE) ||
        !requireNamespace("future.apply", quietly = TRUE)) {
      stop(
        "Packages 'future' and 'future.apply' are required ",
        "for parallel computation."
      )
    }

    if (is.null(n_cores)) {

      available <- future::availableCores()

      n_cores <- max(1L, as.integer(available) - 1L)

    } else {
      check_count(n_cores, "n_cores")
      if (length(n_cores) != 1L ||
          !is.finite(n_cores) ||
          n_cores < 1L) {
        stop("n_cores must be a positive integer.")
      }

      n_cores <- as.integer(n_cores)
    }

  } else {

    n_cores <- 1L
  }

  ## ------------------------------------------------------------
  ## Random Fourier features
  ## ------------------------------------------------------------

  rff <- get_rffs(
    Z,
    rff_dim = rff_dim,
    sigma = sigma_h,
    seed = rff_seed
  )

  Psi <- rff$Z
  L_features <- ncol(Psi)

  ## ------------------------------------------------------------
  ## Candidate boundary grid
  ## ------------------------------------------------------------

  candidate_gamma <- withr::with_seed(grid_seed, matrix(
    stats::rnorm(L_features * n_grid),
    nrow = L_features,
    ncol = n_grid
  ))

  gamma_norm <- sqrt(colSums(candidate_gamma^2))

  candidate_gamma <- sweep(
    candidate_gamma,
    2L,
    gamma_norm,
    "/"
  )

  boundaries <- Psi %*% candidate_gamma
  candidate_D_list <- lapply(seq_len(n_grid), function(k) as.integer(boundaries[, k] >= U))
  candidate_keep <- lapply(seq_len(n_grid), function(k)
    pi_T == 0 | abs(U - boundaries[, k]) > pi_T)

  ## ------------------------------------------------------------
  ## Precompute candidate regressions
  ## ------------------------------------------------------------

  proj_info <- prepare_candidate_projections(
    X,
    candidate_D_list,
    candidate_keep,
    trim = trim
  )

  valid_grid <- sum(
    vapply(
      proj_info,
      function(x) isTRUE(x$valid),
      logical(1)
    )
  )

  if (valid_grid == 0L)
    stop("No valid candidate regime partitions were found.")

  ## ------------------------------------------------------------
  ## Observed Sup-Wald statistic
  ## ------------------------------------------------------------

  observed <- calc_sup_wald_fast(
    Y = Y,
    proj_info = proj_info,
    n = n,
    hac_lag = hac_lag
  )

  ## ------------------------------------------------------------
  ## Null-restricted model
  ## ------------------------------------------------------------

  fit_null <- stats::lm.fit(X, Y)

  res_null <- fit_null$residuals
  pred_null <- fit_null$fitted.values

  ## ------------------------------------------------------------
  ## Bootstrap function
  ## ------------------------------------------------------------

  distances <- abs(outer(seq_len(n), seq_len(n), "-"))
  root <- chol(pmax(1 - distances / dwb_bandwidth, 0) + diag(1e-10, n))
  bootstrap_one <- function(b) {
    eta <- as.numeric(crossprod(root, rnorm(n)))
    Y_star <- pred_null + res_null * eta

    calc_sup_wald_fast(
      Y = Y_star,
      proj_info = proj_info,
      n = n,
      hac_lag = hac_lag
    )$statistic
  }

  ## ------------------------------------------------------------
  ## Dependent wild bootstrap
  ## ------------------------------------------------------------

  if (!is.null(bootstrap_seed))
    set.seed(bootstrap_seed)

  if (parallel && n_cores > 1L) {

    ## Save current future strategy
    old_plan <- future::plan()

    ## Restore it when leaving this function
    on.exit(
      future::plan(old_plan),
      add = TRUE
    )

    ## Multisession works on Windows, Linux, and macOS
    future::plan(
      future::multisession,
      workers = n_cores
    )

    boot_stats <- unlist(
      future.apply::future_lapply(
        seq_len(B),
        bootstrap_one,
        future.seed = TRUE
      ),
      use.names = FALSE
    )

  } else {

    boot_stats <- unlist(
      lapply(
        seq_len(B),
        bootstrap_one
      ),
      use.names = FALSE
    )
  }

  ## ------------------------------------------------------------
  ## Finite-bootstrap p-value
  ## ------------------------------------------------------------

  p_value <- (
    1 + sum(boot_stats >= observed$statistic)
  ) / (B + 1)

  ## ------------------------------------------------------------
  ## Output
  ## ------------------------------------------------------------

  out <- list(
    pi_T = pi_T, trim_rate = 1 - mean(unlist(candidate_keep)),
    candidate_trim_rate = 1 - vapply(candidate_keep, mean, numeric(1)),
    tuning = list(hac_lag = hac_lag, dwb_bandwidth = dwb_bandwidth,
                  c_pi = c_pi, trim = trim),
    statistic = observed$statistic,
    p.value = p_value,
    parameter = p_x,
    B = B,
    valid_grid = valid_grid,
    max_index = observed$index,
    wald = observed$wald,
    candidate_gamma = candidate_gamma,
    rff = rff,
    boot_stats = if (keep_boot) boot_stats else NULL,
    parallel = parallel && n_cores > 1L,
    n_cores = n_cores,
    method = paste(
      "Sup-Wald test for regime effects",
      "with dependent wild bootstrap"
    ),
    call = match.call()
  )

  class(out) <- "supWald.RFF"

  out
}



#' Print a Sup-Wald test
#'
#' @param x An object of class \code{"supWald.RFF"}.
#' @param digits Number of significant digits to print.
#' @param ... Additional arguments (currently unused).
#'
#' @return The object \code{x}, invisibly.
#'
#' @export
print.supWald.RFF <- function(
    x,
    digits = max(3L, getOption("digits") - 3L),
    ...
) {

  cat("\n")
  cat(x$method, "\n")
  cat("====================================================\n\n")

  cat("Call:\n")
  print(x$call)

  cat("\nNull hypothesis:\n")
  cat("  No regime effects (beta = 0)\n\n")

  cat(
    "Sup-Wald statistic:",
    format(x$statistic, digits = digits),
    "\n"
  )

  cat(
    "Bootstrap p-value:",
    format.pval(x$p.value, digits = digits),
    "\n"
  )

  cat(
    "Bootstrap replications:",
    x$B,
    "\n"
  )

  cat(
    "Valid candidate boundaries:",
    x$valid_grid,
    "\n"
  )

  invisible(x)
}



# ==============================================================================
#' Prepare candidate regime projections
#'
#' @keywords internal
prepare_candidate_projections <- function(
    X,
    candidate_D_list,
    candidate_keep,
    trim = 0
) {

  n <- nrow(X)
  p <- ncol(X)

  proj_info <- vector("list", length(candidate_D_list))

  for (k in seq_along(candidate_D_list)) {

    D_k <- candidate_D_list[[k]]
    p_regime <- mean(D_k)

    if (p_regime < trim || p_regime > 1 - trim) {
      proj_info[[k]] <- list(valid = FALSE)
      next
    }

    idx <- which(candidate_keep[[k]])
    W_k <- cbind(X, X * D_k)[idx, , drop = FALSE]
    if (length(idx) <= 2 * p || length(idx) < n / 10 || qr(W_k)$rank < 2 * p) {
      proj_info[[k]] <- list(valid = FALSE)
      next
    }

    A_mat <- crossprod(W_k) / n

    A_inv <- tryCatch(
      solve(A_mat),
      error = function(e) NULL
    )

    if (is.null(A_inv)) {
      proj_info[[k]] <- list(valid = FALSE)
      next
    }

    P_W <- (A_inv %*% t(W_k)) / n

    proj_info[[k]] <- list(
      valid = TRUE, idx = idx,
      W_k = W_k,
      A_inv = A_inv,
      P_W = P_W,
      beta_idx = (p + 1L):(2L * p)
    )
  }

  proj_info
}

# ==============================================================================
# 2. Quickly compute the Sup-Wald statistic for a given Y.
# ==============================================================================
#' Compute the Sup-Wald statistic
#'
#' @keywords internal
calc_sup_wald_fast <- function(
    Y,
    proj_info,
    n,
    hac_lag = 2L
) {

  wald_vals <- rep(NA_real_, length(proj_info))

  for (k in seq_along(proj_info)) {

    info <- proj_info[[k]]

    if (!info$valid)
      next

    ## OLS coefficients
    coef_hat <- as.numeric(info$P_W %*% Y[info$idx])
    beta_hat <- coef_hat[info$beta_idx]

    ## Residuals and scores
    res <- Y[info$idx] - as.numeric(info$W_k %*% coef_hat)
    scores <- matrix(0, n, ncol(info$W_k))
    scores[info$idx, ] <- info$W_k * res
    Omega_hat <- compute_bartlett_hac(scores, hac_lag)

    ## Covariance of regression coefficients
    V_hac <-
      info$A_inv %*%
      Omega_hat %*%
      info$A_inv / n

    V_beta <- V_hac[
      info$beta_idx,
      info$beta_idx,
      drop = FALSE
    ]

    V_beta_inv <- tryCatch(
      solve(V_beta),
      error = function(e) NULL
    )

    if (is.null(V_beta_inv) || any(!is.finite(V_beta_inv)))
      next

    wald_vals[k] <- as.numeric(
      crossprod(beta_hat, V_beta_inv %*% beta_hat)
    )
  }

  if (all(is.na(wald_vals)))
    stop("No valid candidate regime partitions were found.")

  list(
    statistic = max(wald_vals, na.rm = TRUE),
    wald = wald_vals,
    index = which.max(replace(wald_vals, is.na(wald_vals), -Inf))
  )
}
