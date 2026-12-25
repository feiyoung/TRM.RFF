check_count <- function(x, name, min_value = 1, max_value = .Machine$integer.max) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) ||
      x != floor(x) || x < min_value || x > max_value)
    stop(name, " must be an integer in [", min_value, ", ", max_value, "].")
}

validate_inputs <- function(Y, X, Z, U, rff_dim, sigma_h) {
  n <- length(Y)
  if (nrow(X) != n || nrow(Z) != n || length(U) != n)
    stop("Y, X, Z, and U must have the same number of observations.")
  if (!ncol(X) || !ncol(Z) || n <= 2 * ncol(X) ||
      !is.numeric(X) || !is.numeric(Z) || !all(is.finite(c(Y, X, Z, U))))
    stop("Supply finite numeric data with n > 2 * ncol(X) and nonempty X and Z.")
  check_count(rff_dim, "rff_dim")
  stopifnot(length(sigma_h) == 1L, is.finite(sigma_h), sigma_h > 0)
}

get_pi_T <- function(T_obs, p_z, c_pi = 0.1) {
  stopifnot(length(T_obs) == 1L, is.finite(T_obs), T_obs > 1,
            length(p_z) == 1L, is.finite(p_z), p_z >= 1,
            length(c_pi) == 1L, is.finite(c_pi), c_pi >= 0)
  q_T <- T_obs^(-1 / 4) * sqrt(log(T_obs))
  as.numeric(c_pi * q_T^(1 / (8 * (p_z + 1))))
}

# Bartlett HAC using the original time index. Deleted observations have zero score;
# they are NOT removed and the time series is never compressed.
compute_bartlett_hac <- function(scores, lag_order) {
  scores <- as.matrix(scores)
  T_obs <- nrow(scores)
  lag_order <- min(as.integer(lag_order), T_obs - 1L)
  if (lag_order < 0L) stop("lag_order must be nonnegative")

  Omega <- crossprod(scores) / T_obs
  if (lag_order >= 1L) {
    for (j in seq_len(lag_order)) {
      Gamma_j <- crossprod(
        scores[(j + 1L):T_obs, , drop = FALSE],
        scores[seq_len(T_obs - j), , drop = FALSE]
      ) / T_obs
      weight <- 1 - j / (lag_order + 1)
      Omega <- Omega + weight * (Gamma_j + t(Gamma_j))
    }
  }
  (Omega + t(Omega)) / 2
}

safe_lm_hac_trimmed <- function(Y, X, D, keep, lag_order = NULL) {
  Y <- as.numeric(Y); X <- as.matrix(X); D <- as.numeric(D)
  keep <- as.logical(keep)
  T_obs <- length(Y); p_x <- ncol(X)
  stopifnot(nrow(X) == T_obs, length(D) == T_obs, length(keep) == T_obs,
            !anyNA(keep), all(is.finite(Y)), all(is.finite(X)), all(is.finite(D)))
  idx <- which(keep)
  W <- cbind(X, X * D)
  W_keep <- W[idx, , drop = FALSE]
  Y_keep <- Y[idx]
  if (length(idx) <= ncol(W) || qr(W_keep)$rank < ncol(W)) {
    return(list(alpha = rep(NA_real_, p_x), beta = rep(NA_real_, p_x),
                se_alpha = rep(NA_real_, p_x), se_beta = rep(NA_real_, p_x),
                residuals = rep(NA_real_, T_obs), fitted = rep(NA_real_, T_obs),
                vcov = matrix(NA_real_, 2L * p_x, 2L * p_x), n_used = length(idx),
                keep = keep, lag_order = NA_integer_))
  }

  # A_T is normalized by the original T, as in the theoretical definition.
  A <- crossprod(W_keep) / T_obs
  A_inv <- tryCatch(solve(A), error = function(e) NULL)
  if (is.null(A_inv) || any(!is.finite(A_inv))) {
    return(list(alpha = rep(NA_real_, p_x), beta = rep(NA_real_, p_x),
                se_alpha = rep(NA_real_, p_x), se_beta = rep(NA_real_, p_x),
                residuals = rep(NA_real_, T_obs), fitted = rep(NA_real_, T_obs),
                vcov = matrix(NA_real_, 2L * p_x, 2L * p_x), n_used = length(idx),
                keep = keep, lag_order = NA_integer_))
  }
  theta <- as.numeric(A_inv %*% (crossprod(W_keep, Y_keep) / T_obs))
  fitted <- as.numeric(W %*% theta)
  resid <- Y - fitted

  # Zero scores at trimmed observations, without changing the time index.
  scores <- matrix(0, nrow = T_obs, ncol = ncol(W))
  scores[idx, ] <- W_keep * resid[idx]
  if (is.null(lag_order)) lag_order <- max(1L, floor(log(T_obs)))
  Omega <- compute_bartlett_hac(scores, lag_order)
  V <- A_inv %*% Omega %*% A_inv / T_obs
  V <- (V + t(V)) / 2
  se <- sqrt(pmax(diag(V), 0))

  list(alpha = theta[seq_len(p_x)], beta = theta[p_x + seq_len(p_x)],
       se_alpha = se[seq_len(p_x)], se_beta = se[p_x + seq_len(p_x)],
       residuals = resid, fitted = fitted, vcov = V, n_used = length(idx),
       keep = keep, lag_order = as.integer(min(lag_order, T_obs - 1L)),
       trim_rate = 1 - mean(keep))
}

fit_smooth_model_fast <- function(Y, X, boundary_design, U,
                                  k = 40, lambda = 1e-10, lower = -10, upper = 10,
                                  maxit = 400L, n_starts = 5L) {
  X <- as.matrix(X); boundary_design <- as.matrix(boundary_design)
  Y <- as.numeric(Y); U <- as.numeric(U)
  d <- ncol(X); q <- ncol(boundary_design)
  stopifnot(nrow(X) == length(Y), nrow(boundary_design) == length(Y),
            length(U) == length(Y))

  # A pair specifies the structural bound and the gamma bound before scaling.
  # For legacy scalar calls, preserve the original box through the largest
  # simulation design (30 random features plus the boundary intercept).
  L <- q  # number of gamma coefficients, including any intercept
  legacy_dim <- 31L
  stopifnot(L > 0L, is.numeric(lower), is.numeric(upper),
            length(lower) %in% 1:2, length(upper) %in% 1:2)
  # Avoid round-off from multiplying and dividing by sqrt(L) in legacy fits.
  expand_bound <- function(bound) {
    if (length(bound) == 1L) {
      if (L <= legacy_dim) return(rep(bound, 2 * d + L))
      bound <- c(bound, bound * sqrt(legacy_dim))
    }
    c(rep(bound[1], 2 * d), rep(bound[2] / sqrt(L), L))
  }
  lower_bound <- expand_bound(lower)
  upper_bound <- expand_bound(upper)
  stopifnot(all(lower_bound <= upper_bound))

  obj_and_grad <- function(par) {
    alpha <- par[seq_len(d)]
    beta  <- par[d + seq_len(d)]
    gamma <- par[2 * d + seq_len(q)]
    eta <- k * (as.numeric(boundary_design %*% gamma) - U)
    prob <- plogis(pmax(pmin(eta, 35), -35))
    X_alpha <- as.numeric(X %*% alpha)
    X_beta  <- as.numeric(X %*% beta)
    pred <- X_alpha + X_beta * prob
    resid <- Y - pred
    val <- sum(resid^2) + lambda * sum(gamma^2)
    grad_alpha <- -2 * crossprod(X, resid)
    grad_beta  <- -2 * crossprod(X * prob, resid)
    dprob_deta <- prob * (1 - prob)
    chain_gamma <- resid * X_beta * dprob_deta * k
    grad_gamma <- -2 * crossprod(boundary_design, chain_gamma) + 2 * lambda * gamma
    attr(val, "gradient") <- c(as.numeric(grad_alpha), as.numeric(grad_beta), as.numeric(grad_gamma))
    val
  }
  objective <- function(par) obj_and_grad(par)
  gradient <- function(par) attr(obj_and_grad(par), "gradient")

  gamma_starts <- vector("list", n_starts)
  gamma_starts[[1L]] <- rep(0, q)
  if (n_starts > 1L) for (s in 2:n_starts) gamma_starts[[s]] <- 0.75 * sin(seq_len(q) * (s - 1L))
  starts <- lapply(gamma_starts, function(gamma_init) {
    initial <- make_data_driven_init(Y, X, boundary_design, U, gamma_init, k = k)
    pmin(upper_bound, pmax(lower_bound, initial))
  })
  opts <- lapply(starts, function(start) {
    tryCatch(optim(start, fn = objective, gr = gradient, method = "L-BFGS-B",
                   lower = lower_bound, upper = upper_bound,
                   control = list(maxit = maxit, factr = 1e9, pgtol = 1e-5)),
             error = function(e) NULL)
  })
  ok <- vapply(opts, function(z) !is.null(z) && is.finite(z$value), logical(1))
  if (!any(ok)) stop("All L-BFGS-B starts failed.")
  vals <- vapply(opts, function(z) if (is.null(z)) Inf else z$value, numeric(1))
  vals[!ok] <- Inf
  opt <- opts[[which.min(vals)]]
  gamma <- opt$par[2L * d + seq_len(q)]
  fhat <- as.numeric(boundary_design %*% gamma)
  Dhat <- as.numeric(fhat >= U)
  list(alpha = opt$par[seq_len(d)], beta = opt$par[d + seq_len(d)],
       gamma = gamma, fhat = fhat, D = Dhat,
       convergence = opt$convergence, value = opt$value, counts = opt$counts,
       message = if (is.null(opt$message)) "" else opt$message)
}

make_data_driven_init <- function(Y, X, boundary_design, U,
                                  gamma_init, k = 40, ridge = 1e-7) {
  gamma_init <- as.numeric(gamma_init)
  prob_init <- plogis(pmax(pmin(k * (as.numeric(boundary_design %*% gamma_init) - U), 35), -35))
  W_init <- cbind(X, X * prob_init)
  theta_init <- tryCatch(qr.solve(crossprod(W_init), crossprod(W_init, Y)),
                         error = function(e) solve(crossprod(W_init) + ridge * diag(ncol(W_init)),
                                                   crossprod(W_init, Y)))
  c(as.numeric(theta_init), gamma_init)
}
