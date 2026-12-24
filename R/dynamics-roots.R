# R/dynamics-roots.R: raizes e admissibilidade AR/MA.

# ------------------------------------------------------------------------------
# Funcao auxiliar: calcula as raizes dos polinomios caracteristicos AR ou MA.
#   - AR: Phi(B)   = 1 - sum(phi_i * B^i)   => sign = -1 (estacionariedade)
#   - MA: Theta(B) = 1 + sum(theta_j * B^j) => sign = +1 (invertibilidade)
# Estacionariedade/invertibilidade exigem todas as raizes com modulo > 1.
# ------------------------------------------------------------------------------
lag_roots <- function(coef, lags, sign) {
  # Se nao existem defasagens ativas, nao ha raizes a calcular.
  if (length(lags) == 0L) {
    # Retorna vetor complexo vazio.
    return(complex())
  }
  # Inicializa o vetor de coeficientes do polinomio de grau max(lags).
  polynomial <- numeric(max(lags) + 1L)
  # Define o termo independente do polinomio como 1.
  polynomial[1L] <- 1
  # Posiciona cada coeficiente no seu respectivo grau com o sinal apropriado.
  polynomial[lags + 1L] <- sign * coef
  # Localiza o maior grau com coeficiente nao nulo (evita erro no polyroot()).
  last_nonzero <- max(which(polynomial != 0))
  # Se todos os coeficientes forem zero, o polinomio constante nao tem raizes.
  if (last_nonzero <= 1L) {
    # Retorna vetor complexo vazio.
    return(complex())
  }
  # Calcula e retorna as raizes complexas do polinomio reduzido.
  polyroot(polynomial[seq_len(last_nonzero)])
}

# Um polinomio constante nao tem raizes e passa pelo teste (all(logical(0))).
# Uma raiz ausente ou nao finita nao fornece evidencia de admissibilidade.
admissible_roots <- function(roots) {
  r <- c(roots$ar, roots$ma)
  all(is.finite(r) & Mod(r) > 1)
}

# Maior correlacao entre uma combinacao dos termos AR e uma dos termos MA. A
# derivada da inovacao em relacao a phi_i e o filtro 1 / Phi(B) defasado i
# passos; em relacao a theta_j, 1 / Theta(B) defasado j passos. Perto de 1, os
# dois blocos se compensam e os coeficientes ficam mal identificados. Raizes
# proximas nao bastam: com defasagens esparsas, em geral nao ha compensacao.
arma_overlap <- function(ar, ma, ar_lags, ma_lags) {
  if (!length(ar_lags) || !length(ma_lags)) return(0)
  n <- max(500L, 10L * max(ar_lags, ma_lags))
  basis <- function(coef, lags) {
    weights <- numeric(max(lags))
    weights[lags] <- coef
    response <- as.numeric(stats::filter(c(1, numeric(n - 1L)), weights,
                                         method = "recursive"))
    columns <- vapply(lags, function(l) c(numeric(l), response[seq_len(n - l)]),
                      numeric(n))
    qr.Q(qr(columns))
  }
  value <- tryCatch(
    svd(crossprod(basis(ar, ar_lags), basis(-ma, ma_lags)), nu = 0, nv = 0)$d[1L],
    error = function(e) NA_real_
  )
  if (is.finite(value)) min(value, 1) else 0
}
