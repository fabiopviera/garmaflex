# R/inference-covariance.R: matrizes de covariancia e diagnosticos.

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
                            trace,
                            penalty = NULL) {
  # Extrai os nomes dos parametros estimados para rotular vetores e matrizes.
  coefficient_names <- names(par)
  # A penalidade P é fixa; a verossimilhança individual permanece não penalizada.
  penalized <- !is.null(penalty) && any(penalty != 0)
  # Gradiente da penalidade na escala natural dos coeficientes.
  penalty_gradient <- if (penalized) drop(penalty %*% par) else rep(0, length(par))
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
    edf                      = NA_real_,
    penalized                = penalized,
    matrices                 = list(),
    method                   = "none",
    requested                = method,
    status                   = "disabled",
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
    out$status <- "optimizer did not converge"
    out$diagnostics <- "Hessian and standard errors omitted because the optimizer did not converge."
    warning(out$diagnostics, call. = FALSE)
    # Retorna sem calcular covariancia.
    return(out)
  }

  # Informa no console que a etapa de inferencia iniciou, caso trace esteja ativo.
  if (trace) {
    # Exibe mensagem limpa de acompanhamento.
    message("\nInference | evaluating score and Hessian")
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
    total <- colSums(score) - penalty_gradient * scale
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
        "Normalized score exceeds tolerance or is unavailable. Maximum = ",
        format(out$max_score, digits = 5), "; tolerance = ", score_tol, "."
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
        stop("non-finite elements")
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
    out$diagnostics <- c(out$diagnostics, paste0("Main Hessian unavailable: ", fine$error, "."))
  } else if (is.null(fine_info$inverse)) {
    # Hessiana principal foi calculada, mas nao e definida positiva ou e mal condicionada.
    out$diagnostics <- c(out$diagnostics, paste0("Main Hessian ", fine_info$status, "."))
  } else if (!step_agreement) {
    # Hessiana principal e invertivel, mas mudou mais de 5% ao dobrar o passo.
    reason <- if (!is.null(coarse$error)) {
      coarse$error
    } else {
      paste0("step discrepancy = ", format(out$hessian_step_discrepancy, digits = 5))
    }
    out$diagnostics <- c(
      out$diagnostics,
      paste0("Main Hessian is step-sensitive or unconfirmed: ", reason, ".")
    )
  }
  # Registra diagnostico se a matriz OPG tambem nao puder ser invertida.
  if (is.null(opg_info$inverse)) {
    # Informa o motivo pelo qual a OPG nao e invertivel.
    out$diagnostics <- c(out$diagnostics, paste0("OPG matrix ", opg_info$status, "."))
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
      # Traço da influência local: tr(Hp^{-1}(Hp-P)); não é um EDF exato.
      if (penalized) {
        # Usa a mesma escala original da matriz P e da covariância de curvatura.
        influence <- diag(length(par)) - out$matrices$hessian %*% penalty
        # Registra a estimativa somente se estiver no intervalo matematicamente plausível.
        edf <- sum(diag(influence))
        # Valores fora do intervalo indicam curvatura local problemática; não são truncados.
        if (is.finite(edf) && edf > 0 && edf <= length(par) + 1e-6) out$edf <- edf
      }
      # Covariancia robusta de Huber-White (sanduiche): H^{-1} OPG H^{-1}.
      if (!is.null(opg)) {
        # Calcula o estimador sanduiche protegido contra ma especificacao.
        out$matrices$sandwich <- to_original(inverse %*% opg %*% inverse)
      }
    }
    # Se a matriz OPG e bem condicionada, salva 'opg' = (S' S)^{-1}.
    if (!penalized && !is.null(opg_info$inverse)) {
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
          "OPG covariance used as fallback to the main Hessian."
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
  # Para modelos penalizados, não se interpreta OPG inversa como covariância válida.
  if (penalized && method == "opg") out$diagnostics <- c(out$diagnostics, "Inverse OPG is not available for penalized fits.")
  out$status <- if (out$method == "none") "standard errors unavailable" else "ok"
  # Se nenhuma matriz de covariancia pode ser entregue, registra o motivo.
  if (out$method == "none") {
    # Informa qual metodo foi solicitado e nao estava disponivel.
    out$diagnostics <- c(
      out$diagnostics,
      paste0("Requested covariance (", method, ") unavailable.")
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
      hessian  = "Hessian",
      opg      = "OPG",
      sandwich = "sandwich",
      "unavailable"
    )
    # Exibe metodo escolhido e norma maxima do escore normalizado.
    message(
      "  Covariance: ", covariance_label,
      " | maximum normalized score: ", format(out$max_score, digits = 4)
    )
  }
  # Retorna o objeto completo de inferencia.
  out
}
