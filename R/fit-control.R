# R/fit-control.R: opcoes tecnicas de ajuste.

# Agrupa as opcoes de estimacao para uso em garma_fit(control = ).
# Um argumento informado diretamente em garma_fit() tem precedencia.
garma_control <- function(optimizer = c("nlminb", "optim"),
                          method = c("BFGS", "Nelder-Mead", "CG"),
                          optimizer_control = list(),
                          hessian = TRUE,
                          vcov_method = c("auto", "hessian", "opg", "sandwich"),
                          score_tol = 0.01,
                          trace = TRUE,
                          trace_every = 25L,
                          gradient = c("semianalytic", "numeric"),
                          n_starts = 1L) {
  if (!is.list(optimizer_control) || inherits(optimizer_control, "garma_control")) {
    stop("optimizer_control must be a named list of optimizer settings.")
  }
  algorithm <- resolve_optimizer(optimizer, method)
  if (identical(gradient, "exact")) {
    warning("gradient = \"exact\" is deprecated. Use gradient = \"semianalytic\".",
            call. = FALSE)
  }
  structure(
    list(optimizer = algorithm$optimizer,
         method = algorithm$method,
         optimizer_control = optimizer_control,
         hessian = hessian,
         vcov_method = match.arg(vcov_method),
         score_tol = score_tol,
         trace = trace,
         trace_every = trace_every,
         gradient = resolve_gradient(gradient),
         n_starts = n_starts),
    class = "garma_control"
  )
}

# "exact" e o nome de "semianalytic" nos objetos salvos ate a 0.7.1.
resolve_gradient <- function(gradient) {
  if (identical(gradient, "exact")) return("semianalytic")
  match.arg(gradient, c("semianalytic", "numeric"))
}

# Separa a funcao de otimizacao (optimizer) do algoritmo de optim() (method).
# A forma antiga optimizer = "Nelder-Mead" ainda e aceita, com aviso.
resolve_optimizer <- function(optimizer, method) {
  if (identical(optimizer, "Nelder-Mead")) {
    warning("optimizer = \"Nelder-Mead\" is deprecated. ",
            "Use optimizer = \"optim\", method = \"Nelder-Mead\".",
            call. = FALSE)
    optimizer <- "optim"
    method <- "Nelder-Mead"
  }
  list(optimizer = match.arg(optimizer, c("nlminb", "optim")),
       method = match.arg(method, c("BFGS", "Nelder-Mead", "CG")))
}
