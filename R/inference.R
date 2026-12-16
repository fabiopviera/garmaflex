# ==============================================================================
# ARQUIVO: R/inference.R
# OBJETIVO: Calcular o escore individual e total, a matriz de informacao OPG
#           (produto externo dos gradientes), a Hessiana observada (por
#           diferencas centrais simetricas de 2a ordem, 4x mais rapida) e as
#           matrizes de covariancia (Hessiana, OPG e sanduiche) com auditoria
#           de condicionamento numerico.
# ==============================================================================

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
    status    = "indisponivel"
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
    out$status <- "diagonal nao positiva"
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
    out$status <- "reescala nao finita"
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
    out$status <- "falha no calculo de autovalores"
    # Retorna sem inverter.
    return(out)
  }
  # Se o menor autovalor for <= 0, a matriz nao e definida positiva (curvatura singular/sela).
  if (min(values) <= 0) {
    # Registra que a matriz nao e definida positiva.
    out$status <- "nao definida positiva"
    # Retorna sem inverter.
    return(out)
  }

  # Calcula o numero de condicionamento espectral kappa = lambda_max / lambda_min.
  out$condition <- max(values) / min(values)
  # Rejeita matrizes severamente mal condicionadas (perda de mais de 8 digitos).
  if (out$condition > 1e8) {
    # Registra mau condicionamento numerico.
    out$status <- "mal condicionada"
    # Retorna sem inverter.
    return(out)
  }

  # Calcula o fator triangular superior R de Cholesky (normalized = R' R).
  factor <- tryCatch(chol(normalized), error = function(e) NULL)
  # Se Cholesky falhar por quase-singularidade, interrompe com status claro.
  if (is.null(factor)) {
    # Registra falha na fatoracao de Cholesky.
    out$status <- "falha na decomposicao de Cholesky"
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
    out$status <- "inversa nao finita"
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
    stop("log-verossimilhanca invalida no ponto central.")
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
      stop("log-verossimilhanca invalida no ponto de diferenciacao")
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
          stop("log-verossimilhanca invalida no ponto de diferenciacao")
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

# ------------------------------------------------------------------------------
# Funcao interna principal de inferencia: coordena escore, OPG, Hessiana em
# dois passos (auditoria de estabilidade), selecao de covariancia e diagnosticos.
# ------------------------------------------------------------------------------
garma_inference <- function(par,
                            objective,
                            contributions,
                            convergence,
                            enabled,
                            method,
                            score_tol,
                            trace) {
  # Extrai os nomes dos parametros estimados para rotular vetores e matrizes.
  coefficient_names <- names(par)
  # Cria matriz vazia de NA (k x k) usada quando a inferencia esta desativada ou falha.
  empty <- matrix(
    NA_real_,
    nrow     = length(par),
    ncol     = length(par),
    dimnames = list(coefficient_names, coefficient_names)
  )
  # Inicializa o objeto completo de diagnosticos de inferencia.
  out <- list(
    covariance               = empty,
    matrices                 = list(),
    method                   = "none",
    requested                = method,
    status                   = "desativada",
    score                    = NULL,
    normalized_score         = NULL,
    max_score                = NA_real_,
    score_tol                = score_tol,
    hessian                  = NULL,
    opg                      = NULL,
    hessian_step_discrepancy = NA_real_,
    diagnostics              = character()
  )

  # Se o usuario pediu hessian = FALSE, encerra imediatamente sem custo extra.
  if (!enabled) {
    # Retorna a estrutura padrao com status "desativada".
    return(out)
  }

  # Se o otimizador nao convergiu (codigo != 0), nao calcula erros-padrao enganosos.
  if (convergence != 0L) {
    # Registra o motivo e emite aviso explicito ao usuario.
    out$status <- "otimizador sem convergencia"
    out$diagnostics <- "Hessiana e erros-padrao omitidos porque o otimizador nao convergiu."
    warning(out$diagnostics, call. = FALSE)
    # Retorna sem calcular covariancia.
    return(out)
  }

  # Informa no console que a etapa de inferencia iniciou, caso trace esteja ativo.
  if (trace) {
    # Exibe mensagem limpa de acompanhamento.
    message("\nInferencia | avaliando escore e Hessiana")
  }

  # Define coordenadas locais reescaladas pelo tamanho de cada parametro:
  # par_original = par + scale * x, garantindo passos numericos bem equilibrados.
  center <- numeric(length(par))
  # Fator de escala >= 1 evita divisoes por numeros proximos de zero.
  scale <- pmax(1, abs(par))
  # Mapeia coordenadas locais x para a escala original dos parametros.
  unpack <- function(x) par + scale * x
  # Objetivo local na escala reescalada.
  local_objective <- function(x) objective(unpack(x))

  # 1) Avalia a matriz de escores individuais S (n_efetivo x k) e a matriz OPG.
  score_at <- garma_scores(function(x) contributions(unpack(x)))
  # Avalia o escore no ponto estimado (center = 0 na escala local).
  score <- score_at(center)
  # Inicializa a matriz OPG como NULL ate confirmar que os escores sao finitos.
  opg <- NULL
  # Se todos os escores individuais forem finitos, calcula gradiente total e OPG.
  if (!is.null(score) && all(is.finite(score))) {
    # Produto externo dos escores individuais: OPG = S' S.
    opg <- crossprod(score)
    # Vetor gradiente total da log-verossimilhanca na escala local.
    total <- colSums(score)
    # Gradiente na escala original dos parametros.
    out$score <- stats::setNames(total / scale, coefficient_names)
    # Escore normalizado pelo desvio-padrao assintotico OPG (adimensional).
    out$normalized_score <- stats::setNames(total / sqrt(diag(opg)), coefficient_names)
    # Registra a maior norma componente do escore normalizado.
    if (all(is.finite(out$normalized_score))) {
      # Mede quao proximo de zero esta o gradiente no ponto final.
      out$max_score <- max(abs(out$normalized_score))
    }
  }

  # Verifica se o escore normalizado maximo esta dentro da tolerancia estacionaria.
  score_ok <- is.finite(out$max_score) && out$max_score <= score_tol
  # Se o gradiente nao estiver proximo de zero, registra diagnostico de alerta.
  if (!score_ok) {
    # Adiciona mensagem detalhando o escore observado versus tolerancia.
    out$diagnostics <- c(
      out$diagnostics,
      paste0(
        "Escore normalizado acima da tolerancia ou indisponivel. Maximo = ",
        format(out$max_score, digits = 5), "; tolerancia = ", score_tol, "."
      )
    )
  }

  # 2) Estima a matriz Hessiana da log-verossimilhanca negativa em dois passos
  #    (passo fino h = 5e-4 e passo de verificacao h = 1e-3) via central_hessian().
  estimate_hessian <- function(step) {
    # Executa central_hessian protegido por tryCatch para capturar erros de fronteira.
    tryCatch({
      # Calcula a Hessiana central simetrica de segunda ordem.
      mat <- central_hessian(local_objective, center, step)
      # Garante que todos os elementos sao finitos.
      if (any(!is.finite(mat))) {
        # Dispara erro controlado se houver valor nao finito.
        stop("elementos nao finitos")
      }
      # Retorna a matriz simetrizada e erro nulo.
      list(matrix = (mat + t(mat)) / 2, error = NULL)
    }, error = function(e) {
      # Retorna matriz nula e a mensagem de erro capturada.
      list(matrix = NULL, error = conditionMessage(e))
    })
  }

  # Estima a Hessiana de verificacao (passo maior h = 1e-3).
  coarse <- estimate_hessian(1e-3)
  # Estima a Hessiana principal (passo fino h = 5e-4).
  fine <- estimate_hessian(5e-4)
  # Audita positividade definida e condicionamento da Hessiana principal e da OPG.
  fine_info <- garma_information(fine$matrix)
  opg_info <- garma_information(opg)

  # Compara as duas aproximacoes (passo fino vs passo largo) nas direcoes branqueadas.
  step_agreement <- FALSE
  # So compara se a Hessiana principal for invertivel e a de verificacao existir.
  if (!is.null(fine_info$inverse) && !is.null(coarse$matrix)) {
    # Usa o branqueador da Hessiana principal para medir diferenca relativa invariante a escala.
    whitener <- fine_info$whitener
    # Calcula W' (H_coarse - H_fine) W.
    difference <- crossprod(whitener, (coarse$matrix - fine$matrix) %*% whitener)
    # Calcula a norma espectral (norma-2) da discrepancia relativa.
    if (all(is.finite(difference))) {
      # Mede a maior distorcao relativa entre os dois tamanhos de passo.
      out$hessian_step_discrepancy <- norm(difference, type = "2")
    }
    # Aprova a estabilidade da Hessiana se a discrepancia relativa for <= 5%.
    step_agreement <- is.finite(out$hessian_step_discrepancy) &&
      out$hessian_step_discrepancy <= 0.05
  }

  # Converte as matrizes de informacao da escala local para a escala original dos parametros.
  units <- tcrossprod(scale)
  # Funcao auxiliar para reescalar matrizes de informacao (divide por scale_i * scale_j).
  information_original <- function(value) {
    # Retorna NULL se a matriz nao foi calculada.
    if (is.null(value)) {
      return(NULL)
    }
    # Converte da coordenada local x para theta original.
    result <- value / units
    # Aplica os nomes dos coeficientes nas linhas e colunas.
    dimnames(result) <- list(coefficient_names, coefficient_names)
    result
  }

  # Armazena todos os detalhes tecnicos da Hessiana e da OPG no objeto de inferencia.
  out$hessian <- list(
    matrix       = information_original(fine$matrix),
    check_matrix = information_original(coarse$matrix),
    steps        = c(main = 5e-4, check = 1e-3),
    scale        = stats::setNames(scale, coefficient_names),
    status       = fine_info$status,
    condition    = fine_info$condition,
    coarse_error = coarse$error,
    fine_error   = fine$error,
    steps_agree  = step_agreement
  )
  out$opg <- list(
    matrix    = information_original(opg),
    status    = opg_info$status,
    condition = opg_info$condition
  )

  # Registra mensagens de diagnostico especificas caso haja alguma ressalva numerica.
  if (!is.null(fine$error)) {
    # Hessiana principal falhou por fronteira ou erro numerico.
    out$diagnostics <- c(out$diagnostics, paste0("Hessiana principal indisponivel: ", fine$error, "."))
  } else if (is.null(fine_info$inverse)) {
    # Hessiana principal foi calculada, mas nao e definida positiva ou e mal condicionada.
    out$diagnostics <- c(out$diagnostics, paste0("Hessiana principal ", fine_info$status, "."))
  } else if (!step_agreement) {
    # Hessiana principal e invertivel, mas mudou mais de 5% ao dobrar o passo.
    reason <- if (!is.null(coarse$error)) {
      coarse$error
    } else {
      paste0("discrepancia entre passos = ", format(out$hessian_step_discrepancy, digits = 5))
    }
    out$diagnostics <- c(
      out$diagnostics,
      paste0("Hessiana principal sensivel ao passo ou sem confirmacao: ", reason, ".")
    )
  }
  # Registra diagnostico se a matriz OPG tambem nao puder ser invertida.
  if (is.null(opg_info$inverse)) {
    # Informa o motivo pelo qual a OPG nao e invertivel.
    out$diagnostics <- c(out$diagnostics, paste0("Matriz OPG ", opg_info$status, "."))
  }

  # 3) Constroi as matrizes de covariancia disponiveis quando o escore e estacionario.
  if (score_ok) {
    # Funcao auxiliar para converter covariancia local de volta a escala original.
    to_original <- function(value) {
      # Simetriza e multiplica por scale_i * scale_j.
      result <- ((value + t(value)) / 2) * units
      # Rotula linhas e colunas com os nomes dos coeficientes.
      dimnames(result) <- list(coefficient_names, coefficient_names)
      result
    }
    # Se a Hessiana foi confirmada entre os dois passos, salva 'hessian' e 'sandwich'.
    if (step_agreement) {
      # Inversa da Hessiana observada na escala local.
      inverse <- fine_info$inverse
      # Covariancia assintotica classica H^{-1}.
      out$matrices$hessian <- to_original(inverse)
      # Covariancia robusta de Huber-White (sanduiche): H^{-1} OPG H^{-1}.
      if (!is.null(opg)) {
        # Calcula o estimador sanduiche protegido contra ma especificacao.
        out$matrices$sandwich <- to_original(inverse %*% opg %*% inverse)
      }
    }
    # Se a matriz OPG e bem condicionada, salva 'opg' = (S' S)^{-1}.
    if (!is.null(opg_info$inverse)) {
      # Guarda a covariancia baseada no produto externo dos gradientes.
      out$matrices$opg <- to_original(opg_info$inverse)
    }

    # Seleciona qual matriz de covariancia sera retornada como padrao em vcov(fit).
    choice <- method
    # No modo automatico ("auto"), prioriza Hessiana; so usa OPG se a Hessiana
    # nao foi avaliada por fronteira (nunca mascara uma Hessiana singular!).
    if (method == "auto") {
      # Define Hessiana como primeira escolha.
      choice <- "hessian"
      # Detecta se a Hessiana foi efetivamente calculada e apresentou problema de curvatura.
      curvature_problem <- !is.null(fine$matrix) && is.null(fine_info$inverse)
      # Caso a fina tenha falhado na fronteira mas a larga exista, verifica a larga.
      if (is.null(fine$matrix) && !is.null(coarse$matrix)) {
        # Checa se a matriz larga revelou singularidade ou indefinicao.
        curvature_problem <- is.null(garma_information(coarse$matrix)$inverse)
      }
      # Recorre a OPG apenas quando nao houve evidencia de curvatura singular.
      if (is.null(out$matrices$hessian) && !curvature_problem && !is.null(out$matrices$opg)) {
        # Seleciona OPG como alternativa segura.
        choice <- "opg"
        out$diagnostics <- c(
          out$diagnostics,
          "Covariancia OPG usada como alternativa a Hessiana principal."
        )
      }
    }

    # Recupera a matriz selecionada (se disponivel).
    selected <- out$matrices[[choice]]
    # Se a matriz escolhida existe, atualiza a covariancia e o metodo ativo.
    if (!is.null(selected)) {
      out$covariance <- selected
      out$method <- choice
    }
  }

  # Define o status final consolidado da etapa de inferencia.
  out$status <- if (out$method == "none") "erros-padrao indisponiveis" else "ok"
  # Se nenhuma matriz de covariancia pode ser entregue, registra o motivo.
  if (out$method == "none") {
    # Informa qual metodo foi solicitado e nao estava disponivel.
    out$diagnostics <- c(
      out$diagnostics,
      paste0("Covariancia solicitada (", method, ") indisponivel.")
    )
  }
  # Emite um aviso unico consolidando eventuais diagnosticos encontrados.
  if (length(out$diagnostics) > 0L) {
    # Mostra todos os diagnosticos sem poluir a pilha de chamadas.
    warning(paste(out$diagnostics, collapse = "\n"), call. = FALSE)
  }
  # Se trace estiver ativo, imprime o resumo da covariancia escolhida.
  if (trace) {
    # Traduz o nome interno do metodo para rotulo legivel em portugues.
    covariance_label <- switch(
      out$method,
      hessian  = "Hessiana",
      opg      = "OPG",
      sandwich = "sanduiche",
      "indisponivel"
    )
    # Exibe metodo escolhido e norma maxima do escore normalizado.
    message(
      "  Covariancia: ", covariance_label,
      " | escore normalizado maximo: ", format(out$max_score, digits = 4)
    )
  }
  # Retorna o objeto completo de inferencia.
  out
}
