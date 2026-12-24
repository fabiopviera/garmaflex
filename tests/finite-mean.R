library(garmaflex)
ns <- asNamespace("garmaflex")

# A regra de cada familia confere com o decaimento da densidade: com cauda
# y^-(a + 1), a media e finita quando a > 1.
cases <- list(
  TF       = list(list(nu = 0.7), list(nu = 1.5)),
  GT       = list(list(nu = 0.4, tau = 2), list(nu = 0.8, tau = 2)),
  PARETO2  = list(list(sigma = 1.5), list(sigma = 0.5)),
  PARETO2o = list(list(sigma = 0.5), list(sigma = 1.5)),
  IGAMMA   = list(list(sigma = 1.5), list(sigma = 0.5)),
  GB2      = list(list(sigma = 2, tau = 0.3), list(sigma = 2, tau = 0.8))
)
stopifnot(identical(sort(names(cases)), sort(names(ns$finite_mean_rules))))
for (nm in names(cases)) {
  name <- paste0("d", nm)
  if (!name %in% getNamespaceExports("gamlss.dist")) next
  density <- getExportedValue("gamlss.dist", name)
  for (par in cases[[nm]]) {
    log_density <- function(y) do.call(density, c(list(y, mu = 1), par, list(log = TRUE)))
    tail_index <- (log_density(1e6) - log_density(1e7)) / log(10) - 1
    stopifnot((tail_index > 1) == do.call(ns$finite_mean_rules[[nm]], par))
  }
}

# Sem media finita: "mean" falha, "auto" usa a mediana, RMSE e CRPS ficam NA.
set.seed(82)
fit <- garma_fit(y ~ 1, data.frame(y = rt(200, 5)), family = gamlss.dist::TF,
                 hessian = FALSE, trace = FALSE)
low <- high <- fit
low$state$extra$nu[] <- 0.7
high$state$extra$nu[] <- 3
new <- data.frame(y = c(0, 1))
none <- garma_accuracy(low, new, nsim = 50, seed = 1)$overall
some <- garma_accuracy(high, new, nsim = 50, seed = 1)$overall
stopifnot(
  inherits(try(predict(low, h = 2, nsim = 50, point = "mean"), silent = TRUE),
           "try-error"),
  "median" %in% names(predict(low, h = 2, nsim = 50, seed = 1)),
  "mean" %in% names(predict(high, h = 2, nsim = 50, seed = 1)),
  is.na(none$RMSE), is.na(none$CRPS), is.finite(none$MAE),
  is.finite(some$RMSE), is.finite(some$CRPS)
)
