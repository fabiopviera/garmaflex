# R/inference-derivatives.R: escores, informacao e Hessiana numerica.

# ------------------------------------------------------------------------------
# Funcao interna: constroi uma funcao que avalia a matriz de escores individuais
# S (dimensao n_efetivo x k), onde S[t, j] = d log f(y_t | F_{t-1}) / d theta_j.
# Usa extrapolacao de Richardson de 4 pontos (erro O(h^4)) e reduz o passo
# automaticamente se alguma perturbacao sair do dominio valido dos parametros.
# ------------------------------------------------------------------------------
garma_scores <- function(contributions) {
  # Retorna uma closure que avalia a matriz de escores no ponto 'par'.
  function(par) {
    # Avalia o vetor de log-densidades individuais no ponto central 'par'.
    base <- contributions(par)
    # Se a avaliacao central falhar ou contiver valores nao finitos, retorna NULL.
    if (length(base) == 0L || any(!is.finite(base))) {
      # Indica que nao e possivel diferenciar a partir deste ponto.
      return(NULL)
    }
    # Numero de parametros livres do modelo.
    k <- length(par)
    # Prepara a matriz de escores (linhas = observacoes em keep, colunas = parametros).
    scores <- matrix(NA_real_, nrow = length(base), ncol = k)

    # Percorre cada parametro j = 1, ..., k para calcular sua derivada parcial.
    for (j in seq_len(k)) {
      # Vetor direcional canonico com perturbacao apenas na coordenada j.
      direction <- numeric(k)
      # Passo inicial otimo para diferenciacao central de quarta ordem.
      step <- .Machine$double.eps^(1 / 5)

      # Tenta ate 6 reducoes de passo caso a perturbacao atinja fronteira do dominio.
      for (attempt in seq_len(6L)) {
        # Define o tamanho da perturbacao na coordenada j.
        direction[j] <- step
        # Avalia os quatro pontos simetricos: par - 2h, par - h, par + h, par + 2h.
        values <- lapply(c(-2, -1, 1, 2), function(mult) {
          # Perturba apenas o j-esimo parametro.
          contributions(par + mult * direction)
        })
        # Verifica se todas as quatro avaliacoes retornaram vetores finitos e completos.
        valid <- vapply(values, function(v) {
          # Exige mesmo comprimento de 'base' e ausencia de NA/NaN/Inf.
          length(v) == length(base) && all(is.finite(v))
        }, logical(1L))

        # Se os quatro pontos foram validos, aplica a combinacao de Richardson.
        if (all(valid)) {
          # Diferenca central larga com passo 2h.
          wide <- (values[[4L]] - values[[1L]]) / (4 * step)
          # Diferenca central estreita com passo h.
          narrow <- (values[[3L]] - values[[2L]]) / (2 * step)
          # Combina narrow e wide para cancelar o termo de erro O(h^2).
          scores[, j] <- (4 * narrow - wide) / 3
          # Encerra as tentativas para este parametro j.
          break
        }
        # Caso algum ponto tenha saido do dominio, divide o passo por 4 e tenta novamente.
        step <- step / 4
      }
    }
    # Retorna a matriz completa de contribuicoes de escore (ou com NAs se falhou).
    scores
  }
}

# ------------------------------------------------------------------------------
# Funcao interna: equilibra (reescala) uma matriz de informacao simetrica pela
# diagonal, verifica positividade definida e numero de condicionamento, e
# calcula sua inversa via decomposicao de Cholesky.
# ------------------------------------------------------------------------------
garma_information <- function(information) {
  # Estrutura padrao de retorno caso a matriz nao possa ser invertida.
  out <- list(
    inverse   = NULL,
    whitener  = NULL,
    condition = NA_real_,
    status    = "unavailable"
  )
  # Verifica se a matriz existe e nao possui NA, NaN ou Inf.
  if (is.null(information) || any(!is.finite(information))) {
    # Retorna estado indisponivel.
    return(out)
  }
  # Garante simetria exata frente a pequenos erros de arredondamento.
  information <- (information + t(information)) / 2
  # Exige que todos os elementos da diagonal principal sejam estritamente positivos.
  if (any(diag(information) <= 0)) {
    # Registra o motivo especifico da falha.
    out$status <- "non-positive diagonal"
    # Retorna sem tentar inverter.
    return(out)
  }

  # Calcula fatores de reescala D^{-1/2} para tornar a diagonal unitaria.
  scale <- 1 / sqrt(diag(information))
  # Normaliza a matriz para escala de correlacao (independente das unidades dos parametros).
  normalized <- information * tcrossprod(scale)
  # Verifica se a matriz normalizada permaneceu finita.
  if (any(!is.finite(normalized))) {
    # Registra falha numerica na reescala.
    out$status <- "non-finite scaling"
    # Retorna sem inverter.
    return(out)
  }

  # Calcula os autovalores da matriz normalizada para diagnosticar posto e condicionamento.
  values <- tryCatch(
    eigen(normalized, symmetric = TRUE, only.values = TRUE)$values,
    error = function(e) NULL
  )
  # Se o calculo de autovalores falhou, sinaliza o problema.
  if (is.null(values)) {
    # Registra falha na decomposicao espectral.
    out$status <- "eigenvalue calculation failed"
    # Retorna sem inverter.
    return(out)
  }
  # Se o menor autovalor for <= 0, a matriz nao e definida positiva (curvatura singular/sela).
  if (min(values) <= 0) {
    # Registra que a matriz nao e definida positiva.
    out$status <- "not positive definite"
    # Retorna sem inverter.
    return(out)
  }

  # Calcula o numero de condicionamento espectral kappa = lambda_max / lambda_min.
  out$condition <- max(values) / min(values)
  # Rejeita matrizes severamente mal condicionadas (perda de mais de 8 digitos).
  if (out$condition > 1e8) {
    # Registra mau condicionamento numerico.
    out$status <- "ill-conditioned"
    # Retorna sem inverter.
    return(out)
  }

  # Calcula o fator triangular superior R de Cholesky (normalized = R' R).
  factor <- tryCatch(chol(normalized), error = function(e) NULL)
  # Se Cholesky falhar por quase-singularidade, interrompe com status claro.
  if (is.null(factor)) {
    # Registra falha na fatoracao de Cholesky.
    out$status <- "Cholesky factorization failed"
    # Retorna sem inverter.
    return(out)
  }

  # Constroi a matriz branqueadora W = D^{-1/2} R^{-1}, tal que W' I W = I_k.
  out$whitener <- sweep(backsolve(factor, diag(nrow(normalized))), 1L, scale, "*")
  # Reconstroi a inversa I^{-1} = W W' de forma simetrica e numericamente estavel.
  out$inverse <- tcrossprod(out$whitener)
  # Confirma que a matriz inversa final contem apenas numeros finitos.
  if (any(!is.finite(out$inverse))) {
    # Limpa matrizes parciais em caso de overflow.
    out$inverse <- NULL
    out$whitener <- NULL
    out$status <- "non-finite inverse"
    # Retorna estado de falha.
    return(out)
  }

  # Marca a matriz de informacao como valida e bem condicionada.
  out$status <- "ok"
  # Retorna inversa, branqueador, numero de condicionamento e status.
  out
}

# ------------------------------------------------------------------------------
# Funcao interna: calcula a matriz Hessiana de uma funcao escalar 'fn' no ponto
# 'center' usando diferencas centrais simetricas de segunda ordem:
#   - Diagonal    : (f(x + h e_i) - 2 f(x) + f(x - h e_i)) / h^2
#   - Fora da diag: (f(x+h e_i+h e_j) - f(x+h e_i-h e_j)
#                    - f(x-h e_i+h e_j) + f(x-h e_i-h e_j)) / (4 h^2)
# Custo: apenas 2 k^2 + 1 avaliacoes escalares (4x mais rapido que 8 k^2).
# ------------------------------------------------------------------------------
central_hessian <- function(fn, center, step) {
  # Numero de parametros do modelo.
  k <- length(center)
  # Avalia a funcao objetivo no ponto central.
  f0 <- fn(center)
  # Se o ponto central nao for finito, interrompe imediatamente.
  if (!is.finite(f0)) {
    # Sinaliza ponto central invalido.
    stop("Invalid log-likelihood at the center.")
  }
  # Inicializa a matriz Hessiana k x k com zeros.
  H <- matrix(0, nrow = k, ncol = k)
  # Pre-calcula o quadrado do passo h^2 e o denominador cruzado 4 h^2.
  h2 <- step * step
  four_h2 <- 4 * h2

  # Percorre cada coordenada i = 1, ..., k para preencher diagonal e triangulo superior.
  for (i in seq_len(k)) {
    # Vetor de deslocamento h * e_i na coordenada i.
    ei <- numeric(k)
    ei[i] <- step

    # Avalia a funcao nos pontos deslocados +h e_i e -h e_i.
    fp <- fn(center + ei)
    fm <- fn(center - ei)
    # Se qualquer perturbacao sair do dominio valido, aborta com mensagem clara.
    if (!is.finite(fp) || !is.finite(fm)) {
      # Mensagem coerente com o diagnostico de fronteira de dominio.
      stop("Invalid log-likelihood at differentiation point")
    }
    # Calcula a derivada segunda pura d^2 f / d x_i^2.
    H[i, i] <- (fp - 2 * f0 + fm) / h2

    # Se houver parametros seguintes j > i, calcula as derivadas cruzadas d^2 f / d x_i d x_j.
    if (i < k) {
      # Percorre apenas o triangulo superior (j > i) aproveitando simetria.
      for (j in seq.int(i + 1L, k)) {
        # Vetor de deslocamento h * e_j na coordenada j.
        ej <- numeric(k)
        ej[j] <- step

        # Avalia os quatro cantos do estencil bidimensional.
        fpp <- fn(center + ei + ej)
        fpm <- fn(center + ei - ej)
        fmp <- fn(center - ei + ej)
        fmm <- fn(center - ei - ej)
        # Verifica se todos os quatro pontos permanecem dentro do dominio.
        if (!is.finite(fpp) || !is.finite(fpm) || !is.finite(fmp) || !is.finite(fmm)) {
          # Sinaliza saida do dominio durante o calculo das derivadas cruzadas.
          stop("Invalid log-likelihood at differentiation point")
        }
        # Formula central simetrica de segunda ordem para a derivada mista.
        val <- (fpp - fpm - fmp + fmm) / four_h2
        # Preenche simetricamente as posicoes (i, j) e (j, i).
        H[i, j] <- val
        H[j, i] <- val
      }
    }
  }
  # Retorna a matriz Hessiana simetrica calculada.
  H
}
