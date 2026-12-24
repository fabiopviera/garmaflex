# R/fit-control.R: opcoes tecnicas de ajuste.

# Agrupa as opcoes de estimacao para uso em garma_fit(control = ).
# Um argumento informado diretamente em garma_fit() tem precedencia.
garma_control <- function(optimizer = c("nlminb", "optim", "Nelder-Mead"),
                          method = c("BFGS", "Nelder-Mead", "CG"),
                          optimizer_control = list(),
                          hessian = TRUE,
                          vcov_method = c("auto", "hessian", "opg", "sandwich"),
                          score_tol = 0.01,
                          trace = TRUE,
                          trace_every = 25L) {
  if (!is.list(optimizer_control) || inherits(optimizer_control, "garma_control")) {
    stop("optimizer_control must be a named list of optimizer settings.")
  }
  structure(
    list(optimizer = match.arg(optimizer),
         method = match.arg(method),
         optimizer_control = optimizer_control,
         hessian = hessian,
         vcov_method = match.arg(vcov_method),
         score_tol = score_tol,
         trace = trace,
         trace_every = trace_every),
    class = "garma_control"
  )
}
