# garmaflex 0.8.2

Documentation release. The code does not change.

- All the help pages were rewritten in English.
- New pages: a package overview (?garmaflex), one for the methods of the fit
  (?residuals.garmaflex, ?summary.garmaflex and others), garma_select() and
  garma_centiles(), which were on the diagnostics page.
- The help describes the components of the fit, the covariance matrices, how to
  read each diagnostic plot and the definition of the DLS() generators.
- Passages about old versions were removed.

# garmaflex 0.8.1

Bug-fix release. The model estimates do not change.

- Fix: if a covariate was missing from newdata, the forecast could use another
  variable with the same name from the environment, in mu and in the other
  parameters. There is now an error with the name of the missing covariate. The
  number of rows is also checked.
- The response at the current time can no longer be a regressor, either in formula
  or in param_formula. For past values, use ar_lags.
- confint(method = "profile") distinguishes crossing the cutoff from reaching the
  boundary of the domain and checks the convergence of the refits. Irregular limits
  give a warning and the "status" attribute.
- Fix: fits saved up to 0.7.1, with gradient = "exact", work again in the bootstrap
  and in the envelopes. The old name is accepted, with a warning.
- predict() does not compute the mean when it is not finite in TF, GT, PARETO2,
  PARETO2o, IGAMMA and GB2: point = "auto" uses the median and "mean" gives an error.
- The starts table reports the final score and, in models with splines, separates
  the log-likelihood from the penalized value. An error at the first starting point
  no longer prevents the others.
- The warning that AR and MA nearly cancel out measures the correlation between the
  effects of the two blocks. Before, it appeared for no reason with sparse lags.
- Help: when to supply lag_transform, with the LOGNO example.

# garmaflex 0.8.0

- garma_fit() gains param_formula: linear regressors in the other parameters of the
  distribution, as in param_formula = list(sigma = ~ x). The AR/MA dynamics remain
  only in mu. Without the argument, nothing changes.
- Forecasting, simulation, residuals, envelope, centiles, metrics, garma_update()
  and confint() use the value of the parameter at each time point. In simulation,
  newdata needs the regressors of these parameters.
- fitted(fit, type = "sigma") returns the values of a parameter of the distribution.

# garmaflex 0.7.3

- garma_accuracy() and garma_cv() also report the logarithmic score (LogS) and the
  interval score (IS). For both, smaller is better.
- New: confint() with method = "profile", profile likelihood intervals. The default,
  "wald", keeps the previous behaviour.

# garmaflex 0.7.2

- garma_fit() and garma_control() gain n_starts (1 to 5): the model is fitted from
  several starting values of AR and MA and the best one is kept. The default, 1,
  keeps the previous behaviour.
- The final score is computed even with hessian = FALSE (max_score).
  garma_select() shows it in the table and warns when that of the chosen model
  exceeds the tolerance.
- summary() reports how many gradient evaluations fell back on numerical
  differences and, after garma_update(), separates the observations used in the
  estimation from those added.
- New warning when the AR and MA terms nearly cancel out.
- gradient = "exact" is now called "semianalytic".
- Help of predict() corrected: in the plug-in, future z and lag_transform(mu).

# garmaflex 0.7.1

- Fix: predict(method = "plugin") failed in models without AR lags when
  `lag_transform` was not valid at `mu`, although it was not used. The
  transformation is now required only when a future step depends on it, in the
  plug-in and in the simulation.

# garmaflex 0.7.0

- The fit now uses the exact gradient of the GARMA recursion, including with
  splines. The derivative of the density is numerical and requires no change to the
  families. The estimates may change in the last decimal places.
- garma_control() gains gradient ("exact" or "numeric").
- garma_family(score = ) now takes effect: it receives a list of derivatives of the
  log-density, checked numerically before use.
- optimizer accepts "nlminb" and "optim"; the optim() algorithm goes in method.
  optimizer = "Nelder-Mead" still works, with a warning.

# garmaflex 0.6.1

- uncertainty = "bootstrap" now corrects the bias of the re-estimates. Without the
  correction, the intervals were as narrow as the default ones for short series.

# garmaflex 0.6.0

- predict(), simulate(), garma_accuracy() and garma_cv() gain uncertainty
  ("none", "parameters" or "bootstrap"), which includes the parameter uncertainty
  in the forecasts, and innovation ("model" or "residual"), which resamples the
  residuals of the fit. The defaults keep the previous results.
- garma_cv() gains refit: with FALSE, the parameters of the first fit are kept at
  all origins.
- New: garma_update() incorporates new observations without re-estimating.
- New: plot_forecast() shows the series, the forecast and the interval.

# garmaflex 0.5.1

- garma_accuracy() and garma_cv() gain the argument point ("optimal",
  "median" or "mean") for the point forecast of the MAE and the RMSE.
- License changed from MIT to GPL-3; author and maintainer defined.

# garmaflex 0.5.0

- New: garma_accuracy() computes MAE, RMSE, CRPS and coverage on a test set.
- New: garma_cv() performs rolling-origin validation (expanding or fixed window).

# garmaflex 0.4.0

- Layered architecture: files in R/ renamed by prefix (fit, family,
  predictor, dynamics, inference, forecast, diag, methods).
- New: garma_control(), accepted in the `control` argument of garma_fit(). The
  previous use of `control` as a list remains valid.
- Document inst/ARQUITETURA.md.

# garmaflex 0.3.7

- Internal reorganization: fit.R, dist_unit.R, diagnostics.R and methods.R were
  split into smaller files. No change in functions or interface.

# garmaflex 0.3.6

- Fix: `predict(method = "plugin")` now applies `lag_transform` to
  `mu` in the future AR lags (it used `eta` before). The future MA innovations
  remain equal to zero.

# garmaflex 0.3.5 — configurable AR recursion (22 December 2026)

- New argument `ar_type = "centered"` (default, unchanged) or `"direct"`
  in `garma_fit()`. The AR part now uses, as chosen, z[t-i] - b[t-i]
  or z[t-i], with support for covariates, offsets, splines and sparse lags.
- The vectorized path, the recursive filter in C and the sequential recursion
  implement the same specification. MA initialization and scale unchanged.
- `predict()`, `simulate()` and `garma_envelope()` use the stored ar_type;
  the envelope refits preserve the specification. Earlier fits
  without ar_type use centered for compatibility.
- `garma_select(ar_type = c("centered", "direct"))` compares both
  recursions, in addition to the lags, under common conditioning.
  With a single choice, it evaluates only that specification. The table and the
  winner record the choice; models without AR may appear in both categories.
- `print()`, `summary()` and diagnostics identify the AR rule.
- Independent regression tests for the three paths, likelihood,
  forecasting, simulation, selection and bootstrap with the direct recursion.
- There are no new free parameters, dynamics in auxiliary parameters or
  general guarantee of stationarity/invertibility in nonlinear models.

# garmaflex 0.3.2 — Unit-Omega B with alpha (21 December 2026)

- UO_B and d/p/q/rUO_B use mu and alpha; alpha has a log link, default 2.
  lambda remains only as an internal coordinate on the logarithmic scale.
- Computations of B by the cumulative hazard and the hyperbolic ratio in logs;
  the inversion avoids simultaneous underflow when alpha is small.
- summary shows alpha on the natural scale with delta-method standard error and
  95% log-Wald CI, preserving coefficients, Hessian and vcov on the link scale.
- Change incompatible with lambda arguments and link:lambda coefficients
  from earlier revisions: convert the parameters and refit old
  objects. The other families remain unchanged.

# garmaflex 0.3.2 — unit distribution API (21 December 2026)

- Exports d/p/q/r for KUM_Q, UW_Q, UO_A and UO_B with the same parameters
  and default values as the earlier families. Tail options and logarithmic
  scale in p/q; validation and recycling of arguments.
- Constructors and public functions share the mathematical core;
  the legacy signatures of the constructors and q(u, ...) are preserved.
- Consolidates the definitions in R/dist_unit.R, removes the two duplicated
  copies and updates the single help page and the consistency tests.

# garmaflex 0.3.2 — integrated revision (20 December 2026)

Experimental development version with the same number requested by the
author. It adopts a single package, but does not yet incorporate the experimental
multiparameter dynamics of garmaflexs.

- garma_fit() accepts s(x, k, bs) and fixed sp, with one or more univariate
  splines in the predictor of mu.
- Optimization with nlminb, optim (BFGS, CG or Nelder-Mead) and the shortcut
  optimizer = "Nelder-Mead"; native controls preserved.
- Two-step Hessian, score of the penalized function, curvature and
  conditioning audited; approximate local EDF; AIC/BIC of the penalized
  fit use the EDF when available. AICc only for unpenalized fits.
- Randomized PIT for discrete and mixed families; unified quantile or
  Cox-Snell diagnostics; independent plots and extraction of the data.
- Normal, half-normal and exponential envelopes with refitting and the same
  penalization. Replicate failures are recorded, and bands are pointwise.
- Extraction and plot of smooth effects, pointwise intervals conditional on sp.
- Adapter for objects compatible with the gamlss2.family contract,
  preserving gamlss.dist and garma_family().
- Fixes the misalignment of vector parameters in the strict CDF limit of DLS.
- Conditional median via the quantile function when there is no explicit median.
- Keeps the recursions, MA initialization conditions, forecasting, simulation,
  lag selection and S3 methods from before.
- Messages, labels and arguments in English; comments and help in Portuguese.

## Scope of the revision
There is no automatic REML/GCV estimation of sp, simultaneous bands, tensor
products or dynamics in the auxiliary parameters. Penalized AIC/BIC,
inference and EDF are local approximations for fixed values of sp.
The distinction between mu and the mean depends on the parameterization of the family.
The gamlss2 adapter was tested with an object of equivalent contract and with
the Gaussian constructor from the supplied source code, not with a complete
installation of gamlss2. Binomial denominators bd remain unsupported.
