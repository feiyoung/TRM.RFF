# TRM.RFF

`TRM.RFF` provides estimation and inference for nonlinear threshold regression models with multivariate regime boundaries. Nonlinear boundaries are approximated using random Fourier features (RFF). The package provides boundary-trimmed least squares, HAC inference, regime classification, simulation tools, and a dependent-wild-bootstrap Sup-Wald test for regime effects.

The model is

$$
Y_t = X_t^\top \alpha_0 + (X_t^\top \beta_0)
\mathbf{1}\{(f_0(Z_t) \ge U_t)\} + \varepsilon_t.
$$

## Installation

Run the following code.

```r
remotes::install_github("feiyoung/TRM.RFF")
library(TRM.RFF)
```

## Estimation and inference

Supply time-ordered rows. Include a column of ones in X for a regression intercept.
The boundary has its own intercept in addition to the L cosine features.
The default baseline is U above the estimated boundary. The coefficients for
the other regime are alpha + beta.

```r
dat <- generate_AR(200, design = "sine3", seed = 300001)
fit <- with(dat, TRM.RFF(Y, X, Z, U, rff_dim = 20, h = 0.025,
                         sigma_h = 0.5, c_pi = 0.1))
summary(fit)
coef(fit)
vcov(fit)
confint(fit)
c(width = fit$pi_T, retained = fit$n_used, trimmed = fit$trim_rate)
head(cbind(boundary = predict(fit, type = "boundary"),
           regime = predict(fit, type = "regime"), kept = fit$keep,
           response = predict(fit)))
```

TRM-RFF-S1 estimates the coefficients and boundary jointly. Inspect
fit$smooth_fit for the pilot estimates and convergence code. The slope
of the logistic gate is 1/h. The frequency multiplier sigma_h is the inverse
Gaussian kernel length scale. The penalty in the sum of squares is lambda
times the squared norm of all boundary coefficients, including the intercept.

TRM-RFF-trim refits by OLS outside the estimated band. For p columns of Z,
the half-width is c_pi * (n^(-1/4) * sqrt(log(n)))^(1/(8*(p+1))).
With c_pi = 0 all rows are retained. Trimming changes the refit but leaves
the pilot labels intact. Bartlett HAC scores are zero on excluded dates.
The default lag is max(1, floor(log(n))). Fit statistics and predictions
use the input order. The reported trim_rate is a fraction.

## Simulation settings

| generate_AR design | States | rff_dim | sigma_h | c_pi |
|---|---:|---:|---:|---:|
| linear | 1 | 5 | 0.07 | 0.1 |
| sine | 1 | 15 | 1 | 0.1 |
| sine3 | 3 | 20 | 0.5 | 0.1 |
| sine6 | 6 | 80 | 0.3 | 0.2 |

For estimation replication i use seed = 100000 + 1000*n + i and
burn_in = 200 for the linear design. The nonlinear generators use
stats::arima.sim. The default seed for the feature map is 1.

## Regime existence test

```r
test <- with(dat, supWald.RFF(Y, X, Z, U, B = 399, bootstrap_seed = 123,
                              keep_boot = TRUE))
print(test)
stopifnot(test$p.value == (1 + sum(test$boot_stats >= test$statistic)) / 400)

# Simulation variant with a fixed trimming mask per candidate
m <- max(1, floor(log(length(dat$Y))))
sim_test <- with(dat, supWald.RFF(Y, X, Z, U, B = 399, c_pi = 0.1,
                                  hac_lag = m, dwb_bandwidth = m + 1,
                                  bootstrap_seed = 123))
```

The test uses full-sample candidates by default (c_pi = 0), with no
minimum regime share filter (trim = 0). The optional trim parameter screens
whole partitions. The null regression always uses all rows. Multipliers
have Bartlett dependence with a default bandwidth of floor(n^(1/3)).
Set parallel = TRUE and n_cores = 2 to use multisession workers.
For reproducibility specify bootstrap_seed and use the same execution mode.


## Changes in 0.2.0

The estimator now trims by default. Use c_pi = 0 for full-sample OLS.
HAC uses the unadjusted Bartlett sandwich on the original time axis.
The former test settings can be requested with trim = 0.05, hac_lag = 2
and dwb_bandwidth = 3. The linear generator keeps its original default
burn-in of 100 for compatibility.

## License

GPL (>= 3)
