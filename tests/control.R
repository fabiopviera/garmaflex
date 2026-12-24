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
