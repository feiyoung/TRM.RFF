#' Fit a nonlinear threshold regression model using random Fourier features
#'
#' @description
#' Fits a threshold regression model with a nonlinear multivariate regime
#' boundary approximated by random Fourier features (RFF). The procedure first
#' estimates the boundary using a smoothed threshold criterion and then refits
#' the regression coefficients by boundary-trimmed least squares.
#' HAC standard errors are computed for the refitted coefficients.
#'
#' @param Y A numeric vector of length \code{n} containing the response variable.
#' @param X An \code{n x d} matrix of regressors. Supply your own intercept.
#' @param Z An \code{n x p} matrix of variables determining the regime boundary.
#' @param U A numeric vector of length \code{n} containing the observed threshold variable.
#' @param rff_dim A positive integer specifying the number of random Fourier features excluding the boundary intercept.
#' @param h A positive smoothing bandwidth for the threshold indicator.
#' @param sigma_h Positive Gaussian frequency multiplier (inverse kernel length scale).
#' @param c_pi Nonnegative boundary trimming multiplier. Zero retains all rows including ties.
#' @param hac_lag Bartlett lag from 0 to n-1. NULL uses max(1, floor(log(n))).
#' @param lower,upper L-BFGS-B bounds. In a pair the first bounds structural
#' coefficients and the second divided by sqrt(rff_dim + 1) bounds each
#' boundary coefficient. Scalar bounds apply directly to structural coefficients
#' and are scaled by min(1, sqrt(31/(rff_dim + 1))) for boundary coefficients.
#' @param baseline With "original" (default), regime zero has U above the
#' fitted boundary. With "majority", reverse final labels if more than half
#' the full sample has U at or below the boundary. Ties in group size keep
#' original coding. The pilot in smooth_fit always uses original coding.
#' @param maxit Maximum iterations per start.
#' @param seed An integer specifying the random seed used to generate the random Fourier features.
#' Default is 1.
#' @param lambda Ridge weight on all boundary coefficients including the intercept
#' in the sum of squared errors. The weight for the mean loss is lambda/n.
#' @param n_starts A positive integer specifying the number of initializations
#' used in the first-stage optimization. Default is 7.
#' @param conf_level Confidence level for the coefficient confidence intervals.
#' Default is 0.95.
#'
#' @return An object of class \code{"TRM.RFF"} containing:
#' \itemize{
#'   \item \code{alpha}: estimated baseline regression coefficients.
#'   \item \code{beta}: estimated regime-shift coefficients.
#'   \item \code{theta}: combined coefficient vector \code{c(alpha, beta)}.
#'   \item \code{se}: HAC standard errors of \code{theta}.
#'   \item \code{confint}: confidence intervals for \code{theta}.
#'   \item \code{D}: estimated hard regime indicators.
#'   \item \code{flipped}: whether the pilot labels were reversed for reporting.
#'   \item \code{keep}: logical refit mask in original time order.
#'   \item \code{n_used}, \code{trim_rate}: retained count and discarded fraction.
#'   \item \code{pi_T}: trimming half-width.
#'   \item \code{vcov}: HAC covariance matrix of the refitted coefficients.
#'   \item \code{boundary}: boundary intercept followed by the Fourier weights.
#'   \item \code{smooth_fit}: smoothed pilot including alpha, beta, gamma, fhat,
#'   optimizer convergence code (zero indicates success), and a legacy
#'   untrimmed HC0 diagnostic refit. Use the top-level refit for HAC inference.
#'   \item \code{refit}: complete second-stage hard-threshold refit.
#'   \item \code{rff}: random Fourier features and associated parameters.
#'   \item \code{tuning}: tuning parameters used in estimation.
#'   \item \code{n}: sample size.
#'   \item \code{call}: matched function call.
#' }
#'
#' @details
#' The fitted model is
#' \deqn{
#' Y_t = X_t^\top \alpha +
#'       X_t^\top \beta I\{f(Z_t) \ge U_t\} + \varepsilon_t,
#' }
#' where the nonlinear boundary \eqn{f} is approximated using random Fourier
#' features. A smooth surrogate of the regime indicator is used only for
#' first-stage boundary estimation. The final regression coefficients are
#' obtained by OLS refitting using the estimated hard regime indicators.
#'
#' For p state variables, retain rows with \code{abs(U - fhat) > pi_T}
#' when \code{pi_T = c_pi * (n^(-1/4) * sqrt(log(n)))^(1/(8*(p+1)))} is positive.
#' Excluded rows have zero scores on the original HAC time axis.
#' Predictions cover every row. First-stage coefficients are in \code{smooth_fit}.
#' @export
#' @importFrom stats qnorm plogis runif optim coef vcov confint
#'
#' @examples
#' ## Generate data
#' dat <- generate_AR(n = 500, seed = 123)
#'
#' ## Fit the model
#' fit <- TRM.RFF(
#'   Y = dat$Y,
#'   X = dat$X,
#'   Z = dat$Z,
#'   U = dat$U,
#'   rff_dim = 15,
#'   h = 0.025,
#'   sigma_h = 1
#' )
#'
#' ## Estimated coefficients and inference
#' fit$alpha
#' fit$beta
#' fit$se
#' fit$confint
#'
#' ## Estimated regime indicators
#' head(fit$D)
#' c(width = fit$pi_T, retained = fit$n_used, discarded = fit$trim_rate)
#' summary(fit)
#' confint(fit)

TRM.RFF <- function(Y, X, Z, U, rff_dim, h, sigma_h, seed = 1,
                    lambda = 1e-10, n_starts = 7L, conf_level = 0.95,
                    c_pi = 0.1, hac_lag = NULL, lower = -10, upper = 10,
                    maxit = 400L, baseline = c("original", "majority")) {
  baseline <- match.arg(baseline)

  Y <- as.numeric(Y); U <- as.numeric(U)
  X <- as.matrix(X); Z <- as.matrix(Z)
  n <- length(Y)

  validate_inputs(Y, X, Z, U, rff_dim, sigma_h)
  check_count(n_starts, "n_starts")
  check_count(maxit, "maxit")
  check_count(seed, "seed", 0)
  stopifnot(length(h) == 1L, is.finite(h), h > 0,
            length(lambda) == 1L, is.finite(lambda), lambda >= 0,
            length(conf_level) == 1L, conf_level > 0, conf_level < 1,
            all(is.finite(lower)), all(is.finite(upper)), all(lower < upper))
  if (!is.null(hac_lag)) check_count(hac_lag, "hac_lag", 0, n - 1)
  pi_T <- get_pi_T(n, ncol(Z), c_pi)

  ## RFF and first-stage boundary estimation
  rff <- get_rffs(Z, rff_dim, sigma_h, seed = seed)
  smooth_fit <- fit_smooth_model_fast(
    Y, X, rff$Z, U, k = 1 / h,
    lambda = lambda, n_starts = n_starts, lower = lower, upper = upper, maxit = maxit
  )
  D_hat <- as.integer(smooth_fit$D)
  flipped <- baseline == "majority" && mean(D_hat) > 0.5
  if (flipped) D_hat <- 1L - D_hat

  ## Hard-regime refit and HAC inference
  keep <- pi_T == 0 | abs(U - smooth_fit$fhat) > pi_T
  refit <- safe_lm_hac_trimmed(Y, X, D_hat, keep, hac_lag)
  if (anyNA(refit$vcov))
    stop("Insufficient or rank-deficient retained design. Check X, regime sizes and c_pi.")
  # Compatibility with the diagnostic untrimmed HC0 fit in version 0.1.
  smooth_fit$refit <- safe_lm_hac_trimmed(Y, X, smooth_fit$D, rep(TRUE, n), 0L)
  smooth_fit$X <- X
  smooth_fit$Z <- Z
  smooth_fit$U <- U
  alpha <- as.numeric(refit$alpha)
  beta  <- as.numeric(refit$beta)
  theta <- c(alpha, beta)
  se <- c(as.numeric(refit$se_alpha), as.numeric(refit$se_beta))

  zcrit <- qnorm(1 - (1 - conf_level) / 2)
  ci <- cbind(lower = theta - zcrit * se,
              upper = theta + zcrit * se)
  xnames <- colnames(X)
  if (is.null(xnames) || anyNA(xnames) || any(!nzchar(xnames)) || anyDuplicated(xnames))
    xnames <- paste0("X", seq_len(ncol(X)))

  names(alpha) <- paste0("alpha_", xnames)
  names(beta)  <- paste0("beta_", xnames)
  theta <- c(alpha, beta)
  names(se) <- rownames(ci) <- names(theta)
  dimnames(refit$vcov) <- list(names(theta), names(theta))
  fit <- list(
    flipped = flipped, keep = keep, pi_T = pi_T, n_used = sum(keep), trim_rate = mean(!keep), conf_level = conf_level,
    alpha = alpha, beta = beta, theta = theta,
    se = se, confint = ci, D = D_hat,
    boundary = smooth_fit$gamma,
    smooth_fit = smooth_fit, refit = refit, rff = rff,
    vcov = refit$vcov,
    tuning = list(rff_dim = rff_dim, h = h, sigma_h = sigma_h,
                  lambda = lambda, n_starts = n_starts, seed = seed, c_pi = c_pi,
                  baseline = baseline, hac_lag = refit$lag_order, lower = lower, upper = upper, maxit = maxit),
    n = n, call = match.call()
  )

  class(fit) <- "TRM.RFF"
  fit
}

#' Extract coefficients from a TRM.RFF model
#'
#' @description
#' Extracts the estimated regression coefficients from a fitted
#' \code{TRM.RFF} model.
#'
#' @param object A fitted object of class \code{"TRM.RFF"}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A numeric vector containing the estimated baseline coefficients
#' \code{alpha} followed by the regime-shift coefficients \code{beta}.
#'
#' @export
coef.TRM.RFF <- function(object, ...) {
  object$theta
}

#' Extract the HAC covariance matrix from a TRM.RFF model
#'
#' @description
#' Returns the heteroskedasticity- and autocorrelation-consistent (HAC)
#' covariance matrix of the refitted structural coefficient estimator.
#'
#' @param object A fitted object of class \code{"TRM.RFF"}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A covariance matrix for the estimated coefficient vector
#' \code{c(alpha, beta)}.
#'
#' @export
vcov.TRM.RFF <- function(object, ...) {
  object$vcov
}

#' Confidence intervals for a TRM.RFF model
#'
#' @description
#' Computes normal-approximation confidence intervals for the structural
#' coefficients of a fitted \code{TRM.RFF} model using HAC standard errors.
#'
#' @param object A fitted object of class \code{"TRM.RFF"}.
#' @param parm A specification of which coefficients are to be given
#' confidence intervals. The default \code{NULL} returns intervals for all
#' coefficients.
#' @param level Confidence level. Default is \code{0.95}.
#' @param ... Additional arguments (currently unused).
#'
#' @return A matrix containing the lower and upper confidence limits.
#'
#' @export
confint.TRM.RFF <- function(object, parm = NULL, level = 0.95, ...) {

  stopifnot(length(level) == 1L, level > 0, level < 1)
  theta <- coef(object)
  se <- sqrt(diag(vcov(object)))

  if (!is.null(parm)) {
    theta <- theta[parm]
    se <- se[parm]
  }

  zcrit <- qnorm(1 - (1 - level) / 2)

  ci <- cbind(
    lower = theta - zcrit * se,
    upper = theta + zcrit * se
  )

  colnames(ci) <- paste0(
    format(100 * c((1 - level) / 2, 1 - (1 - level) / 2),
           trim = TRUE),
    "%"
  )

  ci
}


#' Summarize a fitted TRM.RFF model
#'
#' @description
#' Produces a summary of a fitted nonlinear threshold regression model,
#' including coefficient estimates, HAC standard errors, test statistics,
#' p-values, confidence intervals, and estimated regime sizes.
#'
#' @param object A fitted object of class \code{"TRM.RFF"}.
#' @param level Confidence level for coefficient intervals.
#' Default is \code{0.95}.
#' @param ... Additional arguments (currently unused).
#'
#' @return An object of class \code{"summary.TRM.RFF"} containing:
#' \itemize{
#'   \item \code{coefficients}: coefficient table with estimates, HAC standard
#'   errors, z statistics and p-values.
#'   \item \code{confint}: coefficient confidence intervals at the requested level.
#'   \item \code{pi_T}, \code{n_used}, \code{trim_rate}: half-width, retained
#'   count and excluded proportion.
#'   \item \code{regime}: numbers and proportions of observations assigned
#'   to the two estimated regimes.
#'   \item \code{tuning}: tuning parameters used in model fitting.
#'   \item \code{n}: sample size.
#'   \item \code{call}: original model call.
#' }
#'
#' @export
#' @importFrom stats pnorm printCoefmat
summary.TRM.RFF <- function(object, level = 0.95, ...) {

  theta <- object$theta
  se <- object$se

  zval <- theta / se
  pval <- 2 * pnorm(abs(zval), lower.tail = FALSE)

  coef_table <- cbind(
    Estimate = theta,
    `HAC Std. Error` = se,
    `z value` = zval,
    `Pr(>|z|)` = pval
  )

  n0 <- sum(object$D == 0)
  n1 <- sum(object$D == 1)

  out <- list(
    coefficients = coef_table,
    regime = c(
      regime0 = n0,
      regime1 = n1,
      prop0 = n0 / object$n,
      prop1 = n1 / object$n
    ),
    n_used = object$n_used, trim_rate = object$trim_rate, pi_T = object$pi_T,
    confint = confint(object, level = level),
    tuning = object$tuning,
    n = object$n,
    call = object$call
  )

  class(out) <- "summary.TRM.RFF"
  out
}
#' Print a summary of a TRM.RFF model
#'
#' @description
#' Prints a formatted summary of a fitted nonlinear threshold regression
#' model with random Fourier features.
#'
#' @param x An object of class \code{"summary.TRM.RFF"}.
#' @param digits Number of significant digits to display.
#' @param ... Additional arguments.
#'
#' @return The summary object \code{x}, invisibly.
#'
#' @export
print.summary.TRM.RFF <- function(
    x,
    digits = max(3L, getOption("digits") - 3L),
    ...
) {

  cat("\nNonlinear Threshold Regression with Random Fourier Features\n")
  cat("===========================================================\n\n")

  cat("Call:\n")
  print(x$call)

  cat("\nCoefficients:\n")
  printCoefmat(
    x$coefficients,
    digits = digits,
    P.values = TRUE,
    has.Pvalue = TRUE
  )

  cat("\nEstimated regimes:\n")
  cat(
    "  Regime 0:",
    as.integer(x$regime["regime0"]),
    sprintf("(%.1f%%)", 100 * x$regime["prop0"]),
    "\n"
  )
  cat(
    "  Regime 1:",
    as.integer(x$regime["regime1"]),
    sprintf("(%.1f%%)", 100 * x$regime["prop1"]),
    "\n"
  )

  cat("\nTuning parameters:\n")
  cat("  RFF dimension :", x$tuning$rff_dim, "\n")
  cat("  h             :", x$tuning$h, "\n")
  cat("  sigma_h       :", x$tuning$sigma_h, "\n")
  cat("  lambda        :", x$tuning$lambda, "\n")
  cat("  n_starts      :", x$tuning$n_starts, "\n")

  cat("  HAC lag       :", x$tuning$hac_lag, "\n")
  cat("  Band half-width:", x$pi_T, "\n")
  cat("  Retained      :", x$n_used, sprintf("(%.2f%% trimmed)\n", 100 * x$trim_rate))
  cat("\nNumber of observations:", x$n, "\n")

  invisible(x)
}
inv_logit <- function(x) plogis(pmax(pmin(x, 35), -35))

get_rffs <- function(X, rff_dim = 5L, sigma = 0.07, seed = 1L) {
  X <- as.matrix(X)
  withr::with_seed(seed, {
    W <- matrix(rnorm(rff_dim * ncol(X)), nrow = rff_dim)
    b <- runif(rff_dim, 0, 2 * pi)
  })
  Phi <- sqrt(2 / rff_dim) * cos(sigma * (W %*% t(X)) + b)
  list(Z = cbind(1, t(Phi)), W = W, b = b, sigma=sigma)
}



#' Predict from a fitted TRM.RFF model
#'
#' @description
#' Computes predictions from a fitted nonlinear threshold regression model
#' with random Fourier features. Predictions can be returned for the response,
#' the estimated regime classification, or the estimated nonlinear regime
#' boundary.
#'
#' @param object A fitted object of class \code{"TRM.RFF"}.
#' @param newdata An optional list containing new observations. It should
#' contain \code{X}, \code{Z}, and \code{U}. If \code{newdata = NULL},
#' predictions are computed for the observations used to fit the model.
#' @param type Character string specifying the type of prediction. One of
#' \code{"response"}, \code{"regime"}, or \code{"boundary"}.
#' Default is \code{"response"}.
#' @param ... Additional arguments (currently unused).
#'
#' @return Depending on \code{type}:
#' \itemize{
#'   \item \code{"response"}: a numeric vector of predicted response values.
#'   \item \code{"regime"}: an integer vector containing the estimated hard
#'   regime indicators.
#'   \item \code{"boundary"}: a numeric vector containing the estimated
#'   boundary values \eqn{\hat f(Z)}.
#' }
#'
#' @details
#' For a new observation with regressors \eqn{X}, state variables \eqn{Z},
#' and threshold variable \eqn{U}, the estimated regime is
#' \deqn{
#' \hat D = I\{\hat f(Z) \ge U\},
#' }
#' with original coding. When \code{object$flipped} is true, the complement
#' of this indicator is used for both regime and response predictions.
#' Here \eqn{\hat f} is the nonlinear boundary estimated using random
#' Fourier features. The response prediction is
#' \deqn{
#' \hat Y =
#' X^\top \hat\alpha +
#' (X^\top \hat\beta)\hat D.
#' }
#'
#' The same random Fourier frequencies and phases used during model fitting
#' are reused when evaluating the boundary at new observations.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' dat <- generate_AR(n = 500, seed = 123)
#'
#' fit <- TRM.RFF(
#'   Y = dat$Y, X = dat$X,
#'   Z = dat$Z, U = dat$U,
#'   rff_dim = 15,
#'   h = 0.025,
#'   sigma_h = 1
#' )
#'
#' ## Fitted responses
#' predict(fit)
#'
#' ## Estimated regimes
#' predict(fit, type = "regime")
#'
#' ## Estimated boundary values
#' predict(fit, type = "boundary")
#'
#' ## Prediction for new observations
#' newdat <- generate_AR(n = 100, seed = 456)
#'
#' predict(
#'   fit,
#'   newdata = list(
#'     X = newdat$X,
#'     Z = newdat$Z,
#'     U = newdat$U
#'   )
#' )
#' }
predict.TRM.RFF <- function(
    object,
    newdata = NULL,
    type = c("response", "regime", "boundary"),
    ...
) {

  type <- match.arg(type)

  ## Training data
  if (is.null(newdata)) {

    X <- object$smooth_fit$X
    Z <- object$smooth_fit$Z
    U <- object$smooth_fit$U

  } else {

    if (!is.list(newdata) ||
        !all(c("X", "Z", "U") %in% names(newdata)))
      stop("newdata must be a list containing X, Z, and U.")

    X <- as.matrix(newdata$X)
    Z <- as.matrix(newdata$Z)
    U <- as.numeric(newdata$U)

    if (nrow(X) != nrow(Z) || nrow(X) != length(U))
      stop("X, Z, and U must have the same number of observations.")
  }

  if (type == "response" && ncol(X) != length(object$alpha))
    stop("X must have the same number of columns as the training design.")
  ## Evaluate RFF at Z using the original random features
  Psi <- transform_rffs(Z, object$rff)

  ## Estimated nonlinear boundary
  f_hat <- as.numeric(Psi %*% object$boundary)

  if (type == "boundary")
    return(f_hat)

  ## Hard regime classification
  D_hat <- as.integer(f_hat >= U)
  if (isTRUE(object$flipped)) D_hat <- 1L - D_hat

  if (type == "regime")
    return(D_hat)

  ## Response prediction
  as.numeric(
    X %*% object$alpha +
      (X %*% object$beta) * D_hat
  )
}

transform_rffs <- function(X, rff) {

  X <- as.matrix(X)

  if (ncol(X) != ncol(rff$W))
    stop("X has an incompatible number of columns.")

  rff_dim <- nrow(rff$W)

  Phi <- sqrt(2 / rff_dim) *
    cos(
      rff$sigma * (rff$W %*% t(X)) + rff$b
    )

  cbind(1, t(Phi))
}

