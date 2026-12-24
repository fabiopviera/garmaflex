library(garmaflex)

# garma_control() deve reproduzir os argumentos informados diretamente.
set.seed(2)
d <- data.frame(y = as.numeric(arima.sim(list(ar = 0.5), 150)) + 10)
a <- garma_fit(y ~ 1, d, ar_lags = 1, optimizer = "optim",
               control = list(maxit = 500L), hessian = FALSE, trace = FALSE)
cfg <- garma_control(optimizer = "optim",
                     optimizer_control = list(maxit = 500L),
                     hessian = FALSE, trace = FALSE)
b <- garma_fit(y ~ 1, d, ar_lags = 1, control = cfg)
stopifnot(identical(coef(a), coef(b)),
          identical(a$optimizer, b$optimizer),
          identical(a$training_design$control, b$training_design$control))

# Argumento direto tem precedencia sobre garma_control().
cfg2 <- garma_control(optimizer = "optim", hessian = FALSE, trace = FALSE)
e <- garma_fit(y ~ 1, d, ar_lags = 1, control = cfg2, optimizer = "nlminb")
stopifnot(identical(e$optimizer, "nlminb"))

# "exact", nome usado ate a 0.7.1, equivale a "semianalytic" e avisa.
note <- tryCatch(garma_control(gradient = "exact"),
                 warning = function(w) conditionMessage(w))
renamed <- suppressWarnings(garma_control(gradient = "exact", hessian = FALSE,
                                          trace = FALSE))
stopifnot(is.character(note), grepl("semianalytic", note),
          identical(renamed$gradient, "semianalytic"))
old_control <- renamed
old_control$gradient <- "exact"
stopifnot(identical(coef(garma_fit(y ~ 1, d, ar_lags = 1, control = old_control)),
                    coef(garma_fit(y ~ 1, d, ar_lags = 1, control = renamed))))

# Ajuste salvo na 0.7.0: nome antigo e sem os campos criados depois.
current <- garma_fit(y ~ 1, d, ar_lags = 1, trace = FALSE)
saved <- current
saved$gradient <- "exact"
saved$index <- saved$param_terms <- saved$covariates <- NULL
saved$response_variables <- saved$training_design$extra <- NULL
saved <- unserialize(serialize(saved, NULL))
boot <- function(object) {
  predict(object, h = 2, nsim = 20, seed = 1, uncertainty = "bootstrap", nboot = 3)
}
stopifnot(isTRUE(all.equal(boot(saved), boot(current))),
          inherits(garma_envelope(saved, nsim = 3, seed = 1, plot = FALSE),
                   "garma_envelope"))
