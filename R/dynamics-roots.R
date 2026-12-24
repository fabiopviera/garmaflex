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

# Menor distancia entre uma raiz inversa AR e uma MA. No GARMA(1,1) vale
# |phi + theta|; zero indica um fator comum, que nao afeta o modelo.
inverse_root_gap <- function(roots) {
  if (!length(roots$ar) || !length(roots$ma)) return(Inf)
  gap <- min(Mod(outer(1 / roots$ar, 1 / roots$ma, "-")))
  if (is.finite(gap)) gap else Inf
}
