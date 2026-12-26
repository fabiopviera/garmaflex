<style>#quarto-sidebar, #quarto-margin-sidebar, .quarto-secondary-nav { display: none !important; }</style>
<div class="abertura">
<h1>garmaflex: flexible GARMA models for time series</h1>
<img src="logo.svg" alt="garmaflex logo" width="124">
</div>

<div class="lateral">
<p class="lateral-titulo">Get started</p>
<ul>
<li><a href="vignettes/01-primeiros-passos.html">First steps</a></li>
<li><a href="vignettes/tutoriais.html">Tutorials</a></li>
<li><a href="vignettes/documentacao.html">Function index</a></li>
</ul>
<p class="lateral-titulo">Project</p>
<ul>
<li><a href="https://github.com/fabiopviera/garmaflex">Source code on GitHub</a></li>
<li><a href="https://github.com/fabiopviera/garmaflex/issues">Report an issue</a></li>
<li><a href="CITATION.html">How to cite</a></li>
<li><a href="logo.svg" download="garmaflex.svg">Download the logo</a></li>
</ul>
<p class="lateral-titulo">Author</p>
<ul><li>Fábio Prataviera</li></ul>
<p class="lateral-titulo">Version</p>
<ul>
<li><b class="versao">0.8.2</b></li>
<li><a href="LICENSE.html">GPL-3</a></li>
</ul>
<p class="lateral-titulo">Dependencies</p>
<ul><li>gamlss.dist, mgcv</li></ul>
</div>

## Overview

`garmaflex` is an R package for distributional modelling of time series. It combines the
dynamics of GARMA models, proposed by
[Benjamin, Rigby and Stasinopoulos (2003)](https://doi.org/10.1198/016214503388619238),
with the distributional framework of GAMLSS, introduced by
[Rigby and Stasinopoulos (2005)](https://doi.org/10.1111/j.1467-9876.2005.00510.x). The
response can be continuous on the real line, continuous and positive, a count, or
restricted to the interval (0, 1).

The AR and MA dynamics enter the `mu` parameter, which, depending on the family,
represents the mean, the median, a quantile, or another parameter of the distribution.
The remaining parameters can be constant or depend on regressors. The package
extends the approach of `garmaFit()` in
[`gamlss.util`](https://www.rdocumentation.org/packages/gamlss.util) with freely chosen
lags, regressors in the other parameters, and splines in `mu`.

Models are estimated by conditional maximum likelihood. The package uses the
distributions from [`gamlss.dist`](https://cran.r-project.org/package=gamlss.dist) and
the splines from [`mgcv`](https://cran.r-project.org/package=mgcv), includes its own
families, and lets users build new ones with `garma_family()`.

- Main model function: <a href="man/garma_fit.html"><code>garma_fit()</code></a>.
- Default optimizer: `nlminb`. To use `optim`, see <a href="man/garma_control.html"><code>garma_control()</code></a>.
- Most used methods: `summary()`, <a href="man/plot_diagnostics.html"><code>plot()</code></a>, <a href="man/predict.garmaflex.html"><code>predict()</code></a>, <a href="man/confint.garmaflex.html"><code>confint()</code></a>.
- Lag selection: <a href="man/garma_select.html"><code>garma_select()</code></a>.
- Forecasting and evaluation: <a href="man/plot_forecast.html"><code>plot_forecast()</code></a>, <a href="man/garma_update.html"><code>garma_update()</code></a>, <a href="man/garma_accuracy.html"><code>garma_accuracy()</code></a>, <a href="man/garma_cv.html"><code>garma_cv()</code></a>.
- Diagnostics: <a href="man/plot_diagnostics.html"><code>plot_diagnostics()</code></a>, <a href="man/garma_envelope.html"><code>garma_envelope()</code></a>.
- Family creation: <a href="man/garma_family.html"><code>garma_family()</code></a>, with a <a href="vignettes/07-nova-familia.html">step-by-step guide</a>. For gamlss2 families, <a href="man/as_garma_family.html"><code>as_garma_family()</code></a>.

## From fit to forecast

<div class="exemplo">
<div class="codigo">

```r
fit <- garma_fit(
  y ~ s12 + c12, data = train,
  family = gamlss.dist::GA(),
  ar_lags = 1
)

plot_forecast(
  fit, test, seed = 1,
  observed = test$y
)
```

</div>
<div class="grafico"><img src="previsao.png" alt="Observed series up to t = 168 and 12-step forecast, with intervals and observed values"></div>
</div>

<p class="legenda">Simulated Gamma series: 168 observations used in the fit and a 12-step forecast. The full code is in <a href="vignettes/02-previsao.html">Forecasting and evaluation</a>.</p>

## Supported domains

| Domain | Support | Families |
|:-----------|:---------|:------------------------------|
| Real line | (−∞, +∞) | `NO()`, `TF()`, `GU()` |
| Positive reals | (0, +∞) | `GA()`, `IG()`, `LOGNO()`, `WEI()` |
| Counts | {0, 1, 2, ...} | `PO()`, `NBI()`, `DLS()` |
| Unit interval | (0, 1) | `BE()`, `KUM_Q()`, `UO_A()`, `UO_B()`, `UW_Q()` |

In the Gaussian case with identity link, the model is equivalent to an ARMAX. For
positive reals, `mu.link` is detected automatically and the central Hessian is audited.
For counts, zeros are protected in the lags and quantile residuals are used at y = 0. On
(0, 1), the families are parameterized by the median or a quantile, with boundary
protection.

## Installation

Using the package `.tar.gz` file:

```r
install.packages(c("gamlss.dist", "mgcv"))
install.packages(file.choose(), repos = NULL, type = "source")
library(garmaflex)
```

## GARMA formulation

For arbitrary lag sets $P, Q \subset \mathbb{N}_+$, the dynamic predictor
$\eta_t = g(\mu_t)$ follows

$$
\eta_t = x_t^\top \beta
  + \sum_{j \in P} \phi_j \{ z_{t-j} - \kappa\, x_{t-j}^\top \beta \}
  + \sum_{k \in Q} \theta_k e_{t-k}
$$

where $z_t$ is the transformed response, $e_t$ is the innovation, and $\kappa = 1$
(`ar_type = "centered"`, the default) or $\kappa = 0$ (`ar_type = "direct"`).

<div class="nota"><b>MA initialization:</b> the default is <code>ma_init = "regression"</code>; <code>"zero_error"</code> sets the innovations to zero in the conditioning period. See the vignette on lags.</div>

## Quick example

```r
library(garmaflex)
set.seed(2026)
t_idx <- seq_len(180)
s12 <- sin(2 * pi * t_idx / 12)
c12 <- cos(2 * pi * t_idx / 12)
dat <- data.frame(y = rKUM_Q(180, mu = plogis(0.35 + 0.45 * s12), phi = 4), s12, c12)

fit <- garma_fit(y ~ s12 + c12, data = dat, family = KUM_Q(tau = 0.5),
                 ar_lags = 1, ma_lags = 1, condition = 2, trace = FALSE)
summary(fit)
```

## References

Benjamin, M. A., Rigby, R. A. and Stasinopoulos, D. M. (2003). Generalized
autoregressive moving average models. *Journal of the American Statistical
Association*, 98(461), 214–223.

Rigby, R. A. and Stasinopoulos, D. M. (2005). Generalized additive models for
location, scale and shape. *Journal of the Royal Statistical Society: Series C*,
54(3), 507–554.
