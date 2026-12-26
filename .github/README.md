<img src="../altdoc/logo.svg" alt="garmaflex logo" width="120" align="right">

# garmaflex: flexible GARMA models for time series

**[Website](https://fabiopviera.github.io/garmaflex/)** ·
[Getting started](https://fabiopviera.github.io/garmaflex/vignettes/01-primeiros-passos.html) ·
[Tutorials](https://fabiopviera.github.io/garmaflex/vignettes/tutoriais.html) ·
[Function index](https://fabiopviera.github.io/garmaflex/vignettes/documentacao.html)

`garmaflex` is an R package for distributional modelling of time series. It combines the
dynamics of GARMA models, proposed by
[Benjamin, Rigby and Stasinopoulos (2003)](https://doi.org/10.1198/016214503388619238),
with the distributional framework of GAMLSS, introduced by
[Rigby and Stasinopoulos (2005)](https://doi.org/10.1111/j.1467-9876.2005.00510.x).

The AR and MA dynamics enter the `mu` parameter, which, depending on the family,
represents the mean, the median, a quantile, or another parameter of the distribution.
The remaining parameters can be constant or depend on regressors. The package extends the
approach of `garmaFit()` in
[`gamlss.util`](https://www.rdocumentation.org/packages/gamlss.util) with freely chosen
lags, regressors in the other parameters, and splines in `mu`. Models are estimated by
conditional maximum likelihood.

The tutorials and vignettes on the website are currently in Portuguese.

## Installation

```r
install.packages("remotes")
remotes::install_github("fabiopviera/garmaflex")
```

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

## Forecasting

![Observed series up to t = 168 and 12-step forecast, with intervals and observed values](../altdoc/previsao.png)

Simulated Gamma series with a 12-step forecast. The code is in
[Forecasting and evaluation](https://fabiopviera.github.io/garmaflex/vignettes/02-previsao.html).

## Supported domains

| Domain | Support | Families |
|:--|:--|:--|
| Real line | (−∞, +∞) | `NO()`, `TF()`, `GU()` |
| Positive reals | (0, +∞) | `GA()`, `IG()`, `LOGNO()`, `WEI()` |
| Counts | {0, 1, 2, ...} | `PO()`, `NBI()`, `DLS()` |
| Unit interval | (0, 1) | `BE()`, `KUM_Q()`, `UO_A()`, `UO_B()`, `UW_Q()` |

New distributions can be defined with
[`garma_family()`](https://fabiopviera.github.io/garmaflex/man/garma_family.html).

## Help, citation and license

Found a problem? [Open an issue](https://github.com/fabiopviera/garmaflex/issues).
To cite the package, see [How to cite](https://fabiopviera.github.io/garmaflex/CITATION.html).

Author: Fábio Prataviera. License: [GPL-3](../LICENSE.md).

## Acknowledgements

`garmaflex` has benefited from code made publicly available by other authors, used as a
reference to compare results during development:

- [`betaARMA`](https://github.com/Everton-da-Costa/betaARMA), by Everton da Costa, with
  contributions from Francisco Cribari-Neto and Vinicius Scher;
- [KARMA](https://github.com/fabiobayer/KARMA), by Fábio M. Bayer, accompanying the
  [paper](https://doi.org/10.1016/j.jhydrol.2017.10.006) with Débora M. Bayer and
  Guilherme Pumi;
- `MxARMA`, by Arthur H. Hintz, Fábio M. Bayer and Fernando P. Ramirez;
- [`tscount`](https://cran.r-project.org/package=tscount), by Tobias Liboschik, Roland
  Fried, Konstantinos Fokianos and Philipp Probst.

We also thank the authors of `gamlss`, `gamlss.dist`, `gamlss.util` and `mgcv`. Any
remaining errors are the responsibility of the author of `garmaflex`.
