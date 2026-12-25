#' Generate data from an autoregressive threshold regression model
#'
#' @description
#' Generates simulated data from a threshold regression model with a
#' state-dependent regime boundary, conditionally heteroskedastic regressors,
#' and AR(1) disturbances. The default setting corresponds to a linear
#' regime boundary given by \eqn{f_0(Z_t) = Z_t + 0.3}.
#'
#' @param design Boundary shape. Linear and sine use one state. The sine3 and
#' sine6 designs apply sine to a unit-length index proportional to (1,-1,0.5)
#' repeated once or twice. Only U and the first three states enter the
#' conditional variance in these two designs.
#' @param n A positive integer specifying the sample size.
#' @param alpha A numeric vector of length 2 containing the baseline
#' regression coefficients. Default is \code{c(1, 2)}.
#' @param beta A numeric vector of length 2 containing the regime-shift
#' coefficients. Default is \code{c(-1.5, 1.5)}.
#' @param rho_eps AR(1) coefficient of the disturbance process.
#' Default is \code{0.3}.
#' @param sigma_eps Standard deviation of the AR(1) innovations.
#' Default is \code{0.1}.
#' @param boundary_shift Constant shift in the regime boundary
#' \eqn{f_0(Z_t) = Z_t + c}. Default is \code{0.3}.
#' @param burn_in Number of burn-in observations used when generating
#' linear disturbances (default 100, use 200 for the paper). Nonlinear designs
#' use the automatic burn-in of \code{stats::arima.sim}.
#' @param seed An integer specifying the random seed for reproducibility.
#' Default is \code{1}.
#'
#' @return A list containing:
#' \itemize{
#'   \item \code{Y}: simulated response vector of length \code{n}.
#'   \item \code{X}: an \code{n x 2} regression design matrix.
#'   \item \code{Z}: an \code{n x p} matrix of state variables determining
#'   the regime boundary.
#'   \item \code{U}: observed threshold variable.
#'   \item \code{D0}: true regime indicators.
#'   \item \code{f0}: true boundary values evaluated at \code{Z}.
#'   \item \code{eps}: simulated AR(1) disturbances.
#'   \item \code{alpha}: true baseline regression coefficients.
#'   \item \code{beta}: true regime-shift coefficients.
#'   \item \code{theta}: combined true coefficient vector
#'   \code{c(alpha, beta)}.
#' }
#'
#' @details
#' In the default linear design the data are generated from
#' \deqn{
#' Y_t = X_t^\top \alpha_0 +
#'       (X_t^\top \beta_0)D_{0t} + \varepsilon_t,
#' }
#' where
#' \deqn{
#' D_{0t} = I\{f_0(Z_t) \ge U_t\},
#' \qquad
#' f_0(Z_t) = Z_t + c.
#' }
#' The threshold variable \eqn{U_t} and state variable \eqn{Z_t} are
#' independent standard normal variables. The second component of
#' \eqn{X_t} is generated with a variance depending on \eqn{(U_t,Z_t)},
#' while the disturbance follows the stationary AR(1) process
#' \deqn{
#' \varepsilon_t = \rho_\varepsilon \varepsilon_{t-1} + \nu_t,
#' \qquad
#' \nu_t \sim N(0,\sigma_\varepsilon^2).
#' }
#'
#' @export
#' @importFrom stats rnorm filter
#'
#' @examples
#' dat <- generate_AR(n = 500, seed = 1)
#'
#' str(dat)
#' multi <- generate_AR(200, design = "sine6", seed = 300001)
#' dim(multi$Z)
#' table(dat$D0)
#'
#' \dontrun{
#' fit <- TRM.RFF(
#'   Y = dat$Y,
#'   X = dat$X,
#'   Z = dat$Z,
#'   U = dat$U,
#'   rff_dim = 15,
#'   h = 0.025,
#'   sigma_h = 1
#' )
#' summary(fit)
#' }
generate_AR <- function(
    n,
    alpha = c(1, 2),
    beta = c(-1.5, 1.5),
    rho_eps = 0.3,
    sigma_eps = 0.1,
    boundary_shift = 0.3,
    burn_in = 100L,
    seed = 1,
    design = c("linear", "sine", "sine3", "sine6")
) {

  design <- match.arg(design)
  check_count(n, "n")
  check_count(burn_in, "burn_in", 0)
  stopifnot(length(sigma_eps) == 1L, is.finite(sigma_eps), sigma_eps >= 0)
  multivariate <- design %in% c("sine3", "sine6")
  if (length(alpha) != 2L || length(beta) != 2L)
    stop("alpha and beta must have length 2.")
  if (abs(rho_eps) >= 1)
    stop("rho_eps must satisfy abs(rho_eps) < 1.")

  set.seed(seed)

  ## Threshold and state variables
  ZU <- matrix(rnorm(n * if (multivariate) 4L else 2L), nrow = n)
  U <- ZU[, 1]
  Z <- ZU[, -1L, drop = FALSE]

  ## Regression covariates
  X <- cbind(
    1,
    rnorm(n, sd = 1 / sqrt(1 + rowSums(ZU^2) / 2))
  )

  if (design == "linear") {
    innov <- rnorm(n + burn_in, sd = sigma_eps)
    eps <- as.numeric(filter(innov, filter = rho_eps, method = "recursive"))[burn_in + seq_len(n)]
  } else {
    eps <- as.numeric(stats::arima.sim(model = list(ar = rho_eps), n = n, sd = sigma_eps))
  }
  # Draw the additional states last to keep the two multivariate designs paired.
  if (design == "sine6") Z <- cbind(Z, matrix(rnorm(3L * n), nrow = n))
  index <- as.numeric(Z)
  if (multivariate) {
    a <- rep(c(1, -1, 0.5), ncol(Z) / 3)
    index <- as.numeric(Z %*% (a / sqrt(sum(a^2))))
  }
  f0 <- boundary_shift + if (design == "linear") index else sin(index)
  D0 <- as.integer(f0 >= U)

  ## Response
  Y <- as.numeric(
    X %*% alpha + (X %*% beta) * D0 + eps
  )

  colnames(X) <- c("Intercept", "X1")
  colnames(Z) <- paste0("Z", seq_len(ncol(Z)))

  list(
    Y = Y,
    X = X,
    Z = Z,
    U = U,
    D0 = D0,
    f0 = f0,
    eps = eps,
    alpha = alpha,
    beta = beta,
    theta = c(alpha, beta)
  )
}
