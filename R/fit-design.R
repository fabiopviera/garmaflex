# R/fit-design.R: motor de estimacao sobre y, X e offset.

# ------------------------------------------------------------------------------
# Funcao interna: motor de estimacao a partir da matriz de desenho (y, X, offset).
# Tambem reutilizada diretamente pelo envelope simulado (garma_envelope) sem
# precisar reconstruir model.frame a cada replica.
# ------------------------------------------------------------------------------
fit_garma_design <- function(y,
                             x,
                             offset,
                             dist,
                             ar_lags = integer(),
                             ma_lags = integer(),
                             condition = NULL,
                             ma_init = c("regression", "zero_error", "baseline", "backcast", "garmafit"),
                             ma_scale = c("predictor", "response"),
                             start = NULL,
                             optimizer = c("nlminb", "optim"),
                             control = list(),
                             hessian = TRUE,
                             trace = "none",
                             vcov_method = "auto",
                             score_tol = 0.01,
                             trace_every = 25L,
                             method = "BFGS",
                             penalty = NULL,
                             ar_type = c("centered", "direct"),
                             gradient = c("semianalytic", "numeric"),
                             n_starts = 1L,
                             extra_design = list()) {
  gradient <- resolve_gradient(gradient)
  if (!is.numeric(n_starts) || length(n_starts) != 1L || !n_starts %in% 1:5) {
    stop("n_starts must be an integer from 1 to 5.")
  }
  # Valida as opcoes de inicializacao MA, escala MA e otimizador.
  ma_init <- match.arg(ma_init)
  # Valida a escala do termo de erro MA.
  ma_scale <- match.arg(ma_scale)
  # Valida a especificacao AR sem alterar o padrao historico do pacote.
  ar_type <- match.arg(ar_type)
  # Valida o otimizador escolhido.
  optimizer <- match.arg(optimizer)
  # Obtem o tamanho total da serie temporal.
  n <- length(y)

  # Garante que a matriz de regressao X e o vetor offset nao contem NA ou Inf.
  if (any(!is.finite(x)) || any(!is.finite(offset))) {
    # Interrompe se houver covariaveis ou offset invalidos.
    stop("Design matrix X and offset must contain only finite values.")
  }

  # Valida e ordena as defasagens AR e MA informadas pelo usuario.
  ar_lags <- check_lags(ar_lags, "ar_lags", n)
  # Valida e ordena as defasagens MA.
  ma_lags <- check_lags(ma_lags, "ma_lags", n)
  # Identifica a maior defasagem ativa (m = max(p, q); 0 se estatico).
  largest <- max(c(0L, ar_lags, ma_lags))
  # Se 'condition' nao foi informado, condiciona no minimo necessario (m = largest).
  if (is.null(condition)) {
    # Padrao de Benjamin et al. (2003): verossimilhanca condicional a partir de m + 1.
    condition <- largest
  }
  # Valida se 'condition' e inteiro, >= maior lag e menor que n.
  if (!is.numeric(condition) || length(condition) != 1L ||
      !is.finite(condition) || condition != floor(condition) ||
      condition < largest || condition >= n) {
    # Interrompe se o periodo de condicionamento for incompativel com os lags.
    stop("condition must be an integer at least the largest lag and smaller than n.")
  }
  # Converte 'condition' explicitamente para inteiro.
  condition <- as.integer(condition)
  # Define os indices da amostra efetiva onde a log-verossimilhanca sera somada.
  keep <- seq.int(condition + 1L, n)

  # Verifica posto completo de X na amostra efetiva (evita colinearidade perfeita).
  if (ncol(x) > 0L && qr(x[keep, , drop = FALSE])$rank < ncol(x)) {
    # Interrompe se houver colunas linearmente dependentes em X[keep, ].
    stop("The design matrix is rank-deficient in the effective sample.")
  }

  # Calcula z[t] = g(y_t*) uma unica vez antes da otimizacao.
  z <- transform_response(y, dist)
  # Se a transformacao falhou ou gerou valores nao finitos...
  if (!is.numeric(z) || length(z) != n || any(!is.finite(z))) {
    # Quando ha defasagens AR/MA, z finito e obrigatorio para a recursao.
    if (largest > 0L) {
      # Orienta o usuario a fornecer uma lag_transform compativel.
      stop("Lag transformation produced invalid values. ",
           "Supply a lag_transform compatible with the response and link.")
    }
    # Em modelos puramente estaticos (sem lags), z nao entra na recursao.
    z <- rep(NA_real_, n)
  }

  # Identifica os nomes dos parametros auxiliares (todos exceto 'mu').
  extra_names <- setdiff(dist$pars, "mu")
  # Constroi o mapa de indices e nomes do vetor completo de parametros.
  idx <- build_parameter_index(x, ar_lags, ma_lags, extra_names, extra_design)
  for (nm in names(extra_design)) {
    W <- extra_design[[nm]][keep, , drop = FALSE]
    if (qr(W)$rank < ncol(W)) {
      stop("The design matrix of ", nm, " is rank-deficient in the effective sample.")
    }
  }
  # Expande a penalidade da base para o vetor completo; AR, MA e extras não são penalizados.
  P <- matrix(0, idx$total, idx$total, dimnames = list(idx$names, idx$names))
  # Usa a penalidade quadrática fixa e simétrica fornecida pelo desenho.
  if (!is.null(penalty)) {
    # Valida dimensões e finitude; a matriz provém de smoothCon().
    if (!identical(dim(penalty), c(ncol(x), ncol(x))) || any(!is.finite(penalty))) stop("Invalid penalty matrix.")
    # Insere o bloco de suavização nas posições dos coeficientes de regressão.
    P[idx$beta, idx$beta] <- (penalty + t(penalty)) / 2
  }
  # Função de penalidade na escala dos coeficientes, sem penalizar a densidade individual.
  penalty_value <- if (!any(P != 0)) function(par) 0 else function(par) as.numeric(crossprod(par, P %*% par)) / 2
  # Exige ao menos 1 parametro livre e graus de liberdade positivos (n_efetivo > k).
  if (idx$total == 0L || length(keep) <= idx$total) {
    # Interrompe quando nao ha observacoes efetivas suficientes para estimar k parametros.
    stop("Fitting requires at least one free parameter and more effective observations than parameters.")
  }

  # ============================================================================
  # Funcao central de avaliacao da log-verossimilhanca condicional em 'par'
  # Suporta tres saidas:
  #   - "objective"    : retorna -logLik (escalar para o otimizador minimizar);
  #   - "contributions": retorna o vetor de log-densidades em 'keep' (para escore/OPG);
  #   - "state"        : retorna toda a trajetoria filtrada (b, eta, mu, extra).
  # ============================================================================
  evaluate <- function(par, output = "objective") {
    # 1) Calcula o preditor linear da regressao: b = X %*% beta + offset.
    b <- if (length(idx$beta) > 0L) {
      # Produto matriz-vetor sem atributos extras, somado ao offset.
      unname(drop(x %*% par[idx$beta]) + offset)
    } else {
      # Quando nao ha covariaveis na formula, usa apenas o offset.
      offset
    }

    # 2) Parametros auxiliares na escala natural: constantes ou um por instante.
    extra <- extra_values(extra_links(par, idx, extra_design), dist)
    # Se algum parametro saiu do dominio (ex.: sigma <= 0), rejeita o ponto.
    if (!valid_extra_values(extra, dist)) return(NULL)

    # 3) Executa a recursao GARMA(p, q) (vetorizada em AR ou via C em ARMA).
    path <- walk_garma(
      b        = b,
      z        = z,
      y        = y,
      ar       = par[idx$ar],
      ma       = par[idx$ma],
      ar_lags  = ar_lags,
      ma_lags  = ma_lags,
      first    = keep[1L],
      family   = dist,
      extra    = extra,
      ma_init  = ma_init,
      ma_scale = ma_scale,
      ar_type  = ar_type,
      mode     = "fit"
    )
    # Se a recursao divergiu ou gerou valores nao finitos, rejeita o ponto.
    if (is.null(path)) {
      # Retorna NULL para sinalizar avaliacao invalida.
      return(NULL)
    }

    # 4) Calcula e valida mu SOMENTE na amostra efetiva 'keep' (corrige bug da v0.2.1).
    mu_keep <- if (!is.null(path$mu)) {
      # Reaproveita mu ja calculado durante a recursao (quando ma_scale == "response").
      path$mu[keep]
    } else {
      # Aplica g^{-1}(eta) em bloco apenas sobre os indices efetivos 'keep'.
      dist$inv$mu(path$eta[keep])
    }
    # Garante que todos os valores de mu[keep] pertencem ao dominio da familia.
    if (!valid_parameter(mu_keep, dist$valid$mu)) {
      # Rejeita o ponto sem se contaminar por valores do trecho condicionado 1:condition.
      return(NULL)
    }

    # 5) Avalia a log-densidade condicional em todas as observacoes de 'keep'.
    lp <- do.call(
      dist$d,
      c(list(y[keep], mu = mu_keep), extra_at(extra, keep), list(log = TRUE))
    )
    # Verifica se a densidade retornou um vetor finito com o mesmo tamanho de 'keep'.
    if (length(lp) != length(keep) || any(!is.finite(lp))) {
      # Rejeita o ponto caso haja densidade nula (-Inf) ou NaN.
      return(NULL)
    }
    # Se o chamador pediu o vetor de contribuicoes individuais (para escore/OPG)...
    if (identical(output, "contributions")) {
      # Retorna o vetor log f(y_t | F_{t-1}) para t em keep.
      return(lp)
    }

    # 6) Soma as log-densidades com sinal negativo (otimizadores minimizam).
    nll <- -sum(lp)
    # Garante que a soma final permanece finita.
    if (!is.finite(nll)) {
      # Rejeita o ponto se houver overflow na soma.
      return(NULL)
    }
    # Se o chamador pediu o estado completo filtrado (solucao final)...
    if (identical(output, "state")) {
      # Vetor eta de tamanho n com NA no trecho condicionado (alinhado aos residuos).
      eta_clean <- rep(NA_real_, n)
      # Preenche eta_clean apenas na amostra efetiva.
      eta_clean[keep] <- path$eta[keep]
      # Vetor mu de tamanho n com NA no trecho condicionado (alinhado aos residuos).
      mu_clean <- rep(NA_real_, n)
      # Preenche mu_clean apenas na amostra efetiva.
      mu_clean[keep] <- mu_keep
      # Vetor completo mu_raw (usado internamente em simulacao/previsao com ma_scale='response').
      mu_raw <- if (!is.null(path$mu)) {
        # Reaproveita o vetor completo produzido por walk_garma().
        path$mu
      } else {
        # Preenche o historico com mu_clean (ou g^{-1}(path$eta) quando finito).
        tmp_mu <- suppressWarnings(tryCatch(dist$inv$mu(path$eta), error = function(e) mu_clean))
        # Garante que o trecho efetivo coincide exatamente com mu_keep.
        tmp_mu[keep] <- mu_keep
        # Retorna o vetor auxiliar completo.
        tmp_mu
      }
      # Retorna o pacote completo de trajetoria filtrada e parametros naturais.
      return(list(
        nll     = nll,
        b       = b,
        eta     = eta_clean,
        mu      = mu_clean,
        eta_raw = path$eta,
        mu_raw  = mu_raw,
        extra   = extra
      ))
    }
    # Caso padrao ("objective"): retorna o escalar -logLik.
    nll
  }

  # Embrulha evaluate() em tryCatch para blindar o otimizador contra erros de dominio.
  safe_eval <- function(par, output = "objective") {
    # Captura qualquer aviso ou erro numerico e devolve NULL de forma controlada.
    tryCatch(suppressWarnings(evaluate(par, output)), error = function(e) NULL)
  }

  # Funcao objetivo entregue ao otimizador (converte NULL em +Inf).
  objective <- function(par) {
    # Avalia a log-verossimilhanca negativa no vetor par.
    value <- safe_eval(par, "objective")
    # Otimizadores como nlminb/optim tratam +Inf como regiao fora do dominio.
    if (is.null(value)) Inf else value + penalty_value(par)
  }

  # Gradiente entregue ao otimizador. Onde a formula nao pode ser avaliada (por
  # exemplo, na fronteira do dominio), usa diferencas da funcao objetivo.
  score <- NULL
  scores_at <- function(par, state) {
    if (is.null(state)) return(NULL)
    tryCatch(
      suppressWarnings(score_matrix(
        state, par, y, z, x, keep[1L], dist, idx, extra_names, ar_lags, ma_lags,
        ma_init, ma_scale, ar_type, score, extra_design
      )),
      error = function(e) NULL
    )
  }
  gradient_use <- c(calls = 0L, fallback = 0L)
  gradient_at <- if (gradient == "numeric") NULL else function(par) {
    par <- stats::setNames(par, idx$names)
    contributions <- scores_at(par, safe_eval(par, "state"))
    gradient_use[["calls"]] <<- gradient_use[["calls"]] + 1L
    if (is.null(contributions) || any(!is.finite(contributions))) {
      gradient_use[["fallback"]] <<- gradient_use[["fallback"]] + 1L
      return(objective_gradient(objective, par))
    }
    unname(drop(P %*% par)) - colSums(contributions)
  }

  # Constroi ou valida o vetor de chutes iniciais 'start'.
  start_par <- build_start_values(
    start       = start,
    idx         = idx,
    x           = x,
    y           = y,
    z           = z,
    offset      = offset,
    keep        = keep,
    dist        = dist,
    extra_names = extra_names,
    largest     = largest,
    objective   = objective,
    optimizer   = optimizer,
    control     = control,
    trace       = trace,
    trace_every = trace_every,
    method      = method,
    gradient    = gradient_at,
    extra_design = extra_design
  )

  roots_of <- function(par) {
    list(ar = lag_roots(par[idx$ar], ar_lags, -1),
         ma = lag_roots(par[idx$ma], ma_lags,  1))
  }
  # Sem AR nem MA, os pontos adicionais seriam todos iguais.
  if (largest == 0L) n_starts <- 1L
  # Na escala de resposta, o coeficiente MA e medido em link por unidade de y.
  ma_unit <- if (ma_scale == "response" && n_starts > 1L && stats::sd(y[keep]) > 0) {
    stats::sd(z[keep]) / stats::sd(y[keep])
  } else {
    1
  }
  points <- starting_points(start_par, idx, n_starts, ar_type, ma_unit)
  usable <- vapply(points, function(p) all(is.finite(p)) && is.finite(objective(p)),
                   logical(1))

  # Confirma que a log-verossimilhanca e finita em algum ponto antes de otimizar.
  if (!any(usable)) {
    # Interrompe com mensagem clara caso o ponto inicial esteja fora do dominio.
    stop("Invalid initial likelihood. Check the link and family or supply start.")
  }

  # O escore informado pelo usuario so entra depois de conferido em um ponto valido.
  if (gradient == "semianalytic" && !is.null(dist$score)) {
    first_par <- points[[which(usable)[1L]]]
    initial <- safe_eval(first_par, "state")
    score <- check_score(
      dist$score, y[keep], initial$eta_raw[keep],
      extra_at(extra_links(first_par, idx, extra_design), keep), dist
    )
  }

  # Executa a otimizacao principal da log-verossimilhanca condicional negativa.
  runs <- optimize_from(
    points,
    optimize = function(point, main) {
      optimize_garma(
        start       = point,
        objective   = objective,
        optimizer   = optimizer,
        control     = control,
        trace       = if (main) trace else "none",
        trace_every = trace_every,
        stage       = "Main fit",
        preliminary = FALSE,
        gradient    = gradient_at,
        method      = method
      )
    },
    objective = objective,
    admissible = function(par) admissible_roots(roots_of(par))
  )
  opt <- runs$best
  if (n_starts > 1L && !identical(trace, "none")) {
    message("Best of ", n_starts, " starting points: ", which(runs$table$selected))
  }

  # Nomeia o vetor de estimativas finais na ordem oficial do modelo.
  par <- stats::setNames(opt$par, idx$names)
  # Reconstroi o estado completo filtrado na solucao otima.
  state <- safe_eval(par, "state")
  # Garante que a solucao final possui verossimilhanca valida.
  if (is.null(state)) {
    # Interrompe caso o otimizador tenha terminado em um ponto degenerado.
    stop("The final solution produces an invalid likelihood.")
  }
  # Emite aviso amigavel se o otimizador nao reportou convergencia exata (code != 0).
  if (opt$code != 0L) {
    # Mantem o objeto ajustado acessivel para diagnostico pelo usuario.
    warning("Optimizer returned code ", opt$code, ": ", opt$message, call. = FALSE)
  }

  # Calcula as raizes dos polinomios caracteristicos AR (estacionariedade) e MA (invertibilidade).
  roots <- roots_of(par)
  # Avisa caso alguma raiz AR ou MA esteja dentro ou sobre o circulo unitario.
  if (!admissible_roots(roots)) {
    # Diagnostico classico de estabilidade/invertibilidade em modelos ARMA/GARMA.
    warning("AR or MA roots lie inside or on the unit circle (|root| <= 1).",
            call. = FALSE)
  }

  # Escore final, calculado mesmo sem Hessiana e independente do otimizador.
  score_size <- function(par, state) {
    scores <- scores_at(par, state)
    if (is.null(scores)) NA_real_ else max_normalized_score(scores, drop(P %*% par))
  }
  max_score <- score_size(par, state)

  # Resultado de cada ponto inicial. Com splines, a escolha usa o valor penalizado.
  starts <- if (n_starts > 1L) {
    ends <- lapply(runs$par, function(p) {
      if (is.null(p)) return(c(NA_real_, NA_real_))
      p <- stats::setNames(p, idx$names)
      s <- safe_eval(p, "state")
      if (is.null(s)) c(NA_real_, NA_real_) else c(-s$nll, score_size(p, s))
    })
    out <- data.frame(start = runs$table$start, logLik = vapply(ends, `[`, 0, 1L))
    if (any(P != 0)) out$penalized_logLik <- -runs$table$objective
    out$max_score <- vapply(ends, `[`, 0, 2L)
    cbind(out, runs$table[c("convergence", "stable", "selected")])
  }

  # Executa o modulo de inferencia (escore, Hessiana, OPG e sanduiche — Bloco 3).
  inference <- garma_inference(
    par           = par,
    objective     = objective,
    contributions = function(values) safe_eval(values, "contributions"),
    convergence   = opt$code,
    enabled       = isTRUE(hessian),
    method        = vcov_method,
    score_tol     = score_tol,
    trace         = !identical(trace, "none"),
    penalty       = P
  )

  # Monta e retorna o objeto S3 da classe "garmaflex".
  structure(
    list(
      # Estimativas pontuais na escala do otimizador (beta, AR, MA, links extras).
      coefficients   = par,
      # Matriz de covariancia selecionada (ou matriz de NA se indisponivel).
      covariance     = inference$covariance,
      # Diagnosticos completos de inferencia (escore, Hessiana, OPG, condicao).
      inference      = inference,
      # Log-verossimilhanca condicional maxima no trecho efetivo 'keep'.
      log_likelihood = -state$nll,
      # Guarda separadamente a função objetivo e a penalidade aplicada.
      penalized_log_likelihood = -state$nll - penalty_value(par),
      penalty_matrix = P,
      penalty_value = penalty_value(par),
      # Graus efetivos: disponíveis somente quando a curvatura foi confirmada.
      edf = if (any(P != 0)) inference$edf else length(par),
      # Matriz de penalidade somente para o bloco de regressão (reajuste).
      design_penalty = penalty,
      # Numero de observacoes efetivas usadas na verossimilhanca (n - condition).
      nobs           = length(keep),
      # Indices efetivos keep = (condition + 1):n.
      keep           = keep,
      # Tamanho do periodo de condicionamento inicial m = condition.
      condition      = condition,
      # Objeto interno da familia resolvida.
      family         = dist,
      # Serie resposta original completa y[1:n].
      response       = y,
      # Serie transformada das defasagens z[1:n] = g(y*).
      z              = z,
      # Trajetoria filtrada completa (b, eta, mu, eta_raw, mu_raw, extra).
      state          = state,
      # Coeficientes de regressao estimados.
      beta           = par[idx$beta],
      # Coeficientes autoregressivos estimados.
      ar             = par[idx$ar],
      # Coeficientes de medias moveis estimados.
      ma             = par[idx$ma],
      # Vetores de defasagens AR e MA utilizadas.
      ar_lags        = ar_lags,
      # Especificacao persistida para previsao, simulacao e reajuste.
      ar_type        = ar_type,
      ma_lags        = ma_lags,
      # Especificacao da recursao MA (Benjamin et al., 2003).
      ma_init        = ma_init,
      ma_scale       = ma_scale,
      # Raizes dos polinomios caracteristicos AR e MA.
      roots          = roots,
      # Informacoes de convergencia e esforco do otimizador.
      optimizer      = optimizer,
      optim_method   = opt$method,
      # Posicoes dos coeficientes, inclusive os de cada parametro auxiliar.
      index          = idx,
      gradient       = gradient,
      # Avaliacoes do gradiente e quantas usaram diferencas da funcao objetivo.
      gradient_use   = gradient_use,
      starts         = starts,
      max_score      = max_score,
      score_tol      = score_tol,
      convergence    = opt$code,
      message        = opt$message,
      iterations     = opt$iterations,
      evaluations    = opt$evaluations
    ),
    class = "garmaflex"
  )
}
