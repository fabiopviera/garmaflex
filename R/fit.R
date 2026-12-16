# ==============================================================================
# ARQUIVO: R/fit.R
# OBJETIVO: Interface principal garma_fit() e motor de estimacao por maxima
#           verossimilhanca condicional (Benjamin, Rigby & Stasinopoulos, 2003),
#           integrando familias do gamlss.dist e distribuicoes proprias criadas
#           com garma_family().
# ==============================================================================

# ------------------------------------------------------------------------------
# Funcao auxiliar: organiza os indices e nomes padronizados do vetor de
# parametros na ordem: [regressao beta | termos AR | termos MA | links extras].
# ------------------------------------------------------------------------------
build_parameter_index <- function(x, ar_lags, ma_lags, extra_names) {
  # Quantidade de coeficientes de regressao (colunas da matriz de desenho X).
  n_beta <- ncol(x)
  # Quantidade de defasagens autoregressivas selecionadas.
  n_ar <- length(ar_lags)
  # Quantidade de defasagens de medias moveis selecionadas.
  n_ma <- length(ma_lags)
  # Quantidade de parametros auxiliares da distribuicao (ex.: sigma, phi, nu).
  n_extra <- length(extra_names)

  # Indices ocupados pelos coeficientes de regressao beta.
  ix_beta <- seq_len(n_beta)
  # Indices ocupados pelos coeficientes AR logo apos beta.
  ix_ar <- if (n_ar > 0L) n_beta + seq_len(n_ar) else integer()
  # Indices ocupados pelos coeficientes MA logo apos AR.
  ix_ma <- if (n_ma > 0L) n_beta + n_ar + seq_len(n_ma) else integer()
  # Indices ocupados pelos parametros auxiliares na escala dos seus links.
  ix_extra <- if (n_extra > 0L) n_beta + n_ar + n_ma + seq_len(n_extra) else integer()

  # Monta os rotulos legiveis para cada bloco de parametros.
  names_beta <- if (n_beta > 0L) paste0("beta:", colnames(x)) else character()
  # Rotulos dos termos AR mostrando a defasagem exata (ex.: "ar1", "ar12").
  names_ar <- if (n_ar > 0L) paste0("ar", ar_lags) else character()
  # Rotulos dos termos MA mostrando a defasagem exata (ex.: "ma1", "ma12").
  names_ma <- if (n_ma > 0L) paste0("ma", ma_lags) else character()
  # Rotulos dos parametros auxiliares na escala do link (ex.: "link:phi").
  names_extra <- if (n_extra > 0L) paste0("link:", extra_names) else character()

  # Concatena todos os nomes na ordem exata do vetor de parametros.
  all_names <- c(names_beta, names_ar, names_ma, names_extra)

  # Retorna a estrutura completa de indexacao.
  list(
    beta  = ix_beta,
    ar    = ix_ar,
    ma    = ix_ma,
    extra = ix_extra,
    names = all_names,
    total = length(all_names)
  )
}

# ------------------------------------------------------------------------------
# Funcao auxiliar: encontra um chute inicial seguro na escala do link para um
# parametro da familia (funciona tanto para gamlss.dist quanto para distribuicoes
# proprias cujas funcoes d nao tenham valores padrao nos argumentos).
# ------------------------------------------------------------------------------
resolve_default_param <- function(nm, dist, y_keep = NULL) {
  # 1a fonte: chute inicial declarado em garma_family(..., defaults = list(...)).
  val <- if (is.list(dist$defaults) && nm %in% names(dist$defaults)) {
    # Recupera o valor natural informado pelo autor da familia.
    dist$defaults[[nm]]
  } else {
    # Caso nao haja defaults explicitos, inicializa como NULL.
    NULL
  }

  # 2a fonte: valor padrao do argumento correspondente na assinatura de dist$d.
  if (is.null(val)) {
    # Extrai a lista de argumentos formais da funcao de densidade d.
    fmls <- formals(dist$d)
    # Um formal obrigatorio e o simbolo vazio do R. Teste-o na propria
    # lista, pois atribui-lo a uma variavel e depois le-la gera erro.
    if (nm %in% names(fmls) && !identical(fmls[[nm]], quote(expr = ))) {
      # Se o padrao depender de outros argumentos, use as alternativas abaixo.
      val <- tryCatch(eval(fmls[[nm]], envir = environment(dist$d)),
                      error = function(e) NULL)
    }
  }

  # Se encontrou um valor natural valido, converte para a escala do link.
  if (!is.null(val) && is.numeric(val) && length(val) == 1L &&
      valid_parameter(val, dist$valid[[nm]])) {
    # Aplica a funcao de ligacao direta do parametro.
    linked <- suppressWarnings(tryCatch(dist$links[[nm]](val), error = function(e) NA_real_))
    # Se resultou em numero unico e finito, retorna esse chute inicial.
    if (length(linked) == 1L && is.finite(linked)) {
      # Chute inicial pronto na escala irrestrita do otimizador.
      return(as.numeric(linked))
    }
  }

  # 3a fonte (para 'mu'): tenta usar a mediana amostral de y_keep se for valida.
  if (identical(nm, "mu") && !is.null(y_keep) && length(y_keep) > 0L) {
    # Calcula a mediana da serie observada no trecho efetivo.
    med_y <- stats::median(y_keep)
    # Verifica se a mediana pertence ao dominio valido de mu.
    if (valid_parameter(med_y, dist$valid$mu)) {
      # Converte a mediana para a escala do preditor linear via g(med_y).
      linked <- suppressWarnings(tryCatch(dist$links$mu(med_y), error = function(e) NA_real_))
      # Se o valor transformado for finito, utiliza-o como chute inicial.
      if (length(linked) == 1L && is.finite(linked)) {
        # Retorna o chute baseado na mediana dos dados.
        return(as.numeric(linked))
      }
    }
  }

  # 4a fonte (fallback generico): testa pontos simples na escala do link.
  for (cand in c(0, 0.5, -0.5, 1, -1)) {
    # Mapeia o candidato da escala do link para a escala natural do parametro.
    nat <- suppressWarnings(tryCatch(dist$inv[[nm]](cand), error = function(e) NA_real_))
    # Se o valor natural respeita o dominio da familia, aceita o candidato.
    if (length(nat) == 1L && valid_parameter(nat, dist$valid[[nm]])) {
      # Retorna o primeiro candidato valido na escala do link.
      return(cand)
    }
  }

  # Se nenhuma fonte produziu valor valido, orienta o usuario a informar 'start'.
  stop("Nao foi possivel gerar valor inicial automatico para '", nm,
       "'. Forneca 'start' ou defina defaults em garma_family().")
}

# ------------------------------------------------------------------------------
# Funcao auxiliar: valida 'start' fornecido pelo usuario ou constroi chutes
# iniciais automaticos (regressao linear em z + ajuste estatico preliminar).
# ------------------------------------------------------------------------------
build_start_values <- function(start,
                               idx,
                               x,
                               y,
                               z,
                               offset,
                               keep,
                               dist,
                               extra_names,
                               largest,
                               objective,
                               optimizer,
                               control,
                               trace,
                               trace_every) {
  # Caso 1: o usuario forneceu explicitamente o vetor 'start'.
  if (!is.null(start)) {
    # Valida tipo numerico, comprimento exato e finitude de todos os elementos.
    if (!is.numeric(start) || length(start) != idx$total || any(!is.finite(start))) {
      # Informa o tamanho e a ordem exatos esperados no vetor start.
      stop("start deve conter ", idx$total,
           " valores finitos na ordem: regressao, AR, MA e links auxiliares.")
    }
    # Se 'start' for nomeado, permite reordenacao segura pelos nomes oficiais.
    if (!is.null(names(start))) {
      # Impede nomes duplicados ou incompatíveis com os parametros do modelo.
      if (anyDuplicated(names(start)) > 0L || !setequal(names(start), idx$names)) {
        # Interrompe mostrando que os nomes nao batem com o modelo.
        stop("Os nomes de start sao incompativeis com os parametros do modelo.")
      }
      # Reordena o vetor conforme a ordem interna oficial do modelo.
      start <- start[idx$names]
    }
    # Garante que o vetor esta devidamente rotulado.
    names(start) <- idx$names
    # Retorna o vetor de chutes iniciais fornecido pelo usuario.
    return(start)
  }

  # Caso 2: construcao automatica de valores iniciais (start = NULL).
  # Inicializa beta com zeros (caso nao haja covariaveis ou z seja indisponivel).
  beta0 <- numeric(length(idx$beta))
  # Se ha colunas em X e z e finito no trecho efetivo, ajusta MQO em z - offset.
  if (length(idx$beta) > 0L && all(is.finite(z[keep]))) {
    # Ajusta regressao linear rapida de g(y*) - offset contra X no trecho keep.
    ols_coef <- stats::lm.fit(x[keep, , drop = FALSE], z[keep] - offset[keep])$coefficients
    # Usa os coeficientes de MQO apenas se todos forem finitos.
    if (all(is.finite(ols_coef))) {
      # Substitui beta0 pelos coeficientes estimados por minimos quadrados.
      beta0 <- unname(ols_coef)
    }
  }
  # Gera chutes iniciais na escala dos links para cada parametro auxiliar.
  extra0 <- vapply(
    extra_names,
    function(nm) resolve_default_param(nm, dist, y_keep = y[keep]),
    numeric(1L)
  )
  # Monta o vetor inicial completo: beta0, AR = 0, MA = 0 e extra0.
  start_vec <- stats::setNames(
    c(beta0, numeric(length(idx$ar) + length(idx$ma)), extra0),
    idx$names
  )

  # Se a verossimilhanca no chute MQO falhar, recua para um chute conservador.
  if (!is.finite(objective(start_vec))) {
    # Zera todos os coeficientes de regressao.
    start_vec[idx$beta] <- 0
    # Se o modelo possui intercepto, coloca nele o link de um mu0 valido.
    intercept_pos <- match("(Intercept)", colnames(x))
    # Verifica se existe coluna de intercepto na matriz X.
    if (!is.na(intercept_pos)) {
      # Calcula um chute seguro para mu na escala do preditor linear.
      start_vec[idx$beta[intercept_pos]] <- resolve_default_param("mu", dist, y_keep = y[keep])
    }
  }

  # Se o modelo possui lags AR/MA, faz um ajuste estatico rapido (AR=0, MA=0)
  # para entregar ao otimizador principal um ponto inicial muito mais proximo.
  static_ix <- c(idx$beta, idx$extra)
  # Executa a etapa preliminar apenas se houver lags e o chute atual for finito.
  if (largest > 0L && length(static_ix) > 0L && is.finite(objective(start_vec))) {
    # Cria objetivo reduzido que mantem AR e MA fixos em zero.
    static_obj <- function(values) {
      # Copia o vetor completo de parametros.
      full <- start_vec
      # Atualiza apenas as posicoes de regressao e parametros auxiliares.
      full[static_ix] <- values
      # Avalia a log-verossimilhanca negativa completa.
      objective(full)
    }
    # Roda o ajuste estatico protegido por tryCatch para nunca abortar o fluxo.
    prelim <- tryCatch(
      optimize_garma(
        start       = start_vec[static_ix],
        objective   = static_obj,
        optimizer   = optimizer,
        control     = control,
        trace       = trace,
        trace_every = trace_every,
        stage       = "Inicializacao estatica",
        preliminary = TRUE
      ),
      error = function(e) {
        # Se o trace estiver ativo, informa que a etapa preliminar foi pulada.
        if (!identical(trace, "none")) {
          # Exibe o motivo sem interromper o ajuste principal.
          message("Inicializacao estatica ignorada: ", conditionMessage(e))
        }
        # Retorna NULL para manter start_vec original.
        NULL
      }
    )
    # Aceita o resultado preliminar apenas se ele melhorou a verossimilhanca.
    if (!is.null(prelim) && is.finite(prelim$value) && prelim$value <= objective(start_vec)) {
      # Atualiza os chutes iniciais de beta e parametros auxiliares.
      start_vec[static_ix] <- prelim$par
    }
  }

  # Devolve o vetor de chutes iniciais validado e nomeado.
  start_vec
}

# ------------------------------------------------------------------------------
# Funcao exportada: interface principal do pacote para ajuste de modelos GARMA.
# ------------------------------------------------------------------------------
garma_fit <- function(formula,
                      data,
                      family = gamlss.dist::NO,
                      ar_lags = integer(),
                      ma_lags = integer(),
                      condition = NULL,
                      zero = 0.1,
                      lag_transform = NULL,
                      distribution = list(),
                      ma_init = c("regression", "zero_error", "baseline", "backcast"),
                      ma_scale = c("predictor", "response"),
                      start = NULL,
                      optimizer = c("nlminb", "optim", "Nelder-Mead"),
                      control = list(),
                      hessian = TRUE,
                      trace = TRUE,
                      vcov_method = c("auto", "hessian", "opg", "sandwich"),
                      score_tol = 0.01,
                      trace_every = 25L) {
  # Registra a chamada original feita pelo usuario (exibida no print/summary).
  call <- match.call()
  # Valida as opcoes de otimizador, metodo de covariancia, inicializacao e escala MA.
  optimizer <- match.arg(optimizer)
  # Valida o metodo de calculo da matriz de covariancia.
  vcov_method <- match.arg(vcov_method)
  # Restaura o padrao por regressao da 0.2.2 e aceita os nomes anteriores.
  ma_init <- match.arg(ma_init)
  # Valida a escala do termo de erro MA ("predictor" ou "response").
  ma_scale <- match.arg(ma_scale)
  # Padroniza o modo de exibicao do progresso ("compact", "full" ou "none").
  trace_mode <- normalize_trace_mode(trace)

  # Valida que trace_every e um inteiro positivo unico.
  if (!is.numeric(trace_every) || length(trace_every) != 1L ||
      !is.finite(trace_every) || trace_every < 1 || trace_every != floor(trace_every)) {
    # Interrompe se a frequencia de impressao for invalida.
    stop("trace_every deve ser um inteiro positivo.")
  }
  # Valida que score_tol e um numero positivo e finito.
  if (!is.numeric(score_tol) || length(score_tol) != 1L ||
      !is.finite(score_tol) || score_tol <= 0) {
    # Interrompe se a tolerancia do escore normalizado for invalida.
    stop("score_tol deve ser um numero positivo e finito.")
  }
  # Valida a constante c ('zero') de Benjamin et al. (2003) em (0, 1).
  if (!is.numeric(zero) || length(zero) != 1L ||
      !is.finite(zero) || zero <= 0 || zero >= 1) {
    # Interrompe caso 'zero' esteja fora do intervalo aberto (0, 1).
    stop("zero deve ser um numero estritamente entre 0 e 1.")
  }

  # Resolve a familia (do gamlss.dist ou criada por garma_family()).
  dist <- resolve_family(family, distribution = distribution,
                         lag_transform = lag_transform, zero = zero)
  # Constroi o model.frame exigindo ausencia de NAs (serie temporal continua).
  frame <- stats::model.frame(formula, data, na.action = stats::na.fail)
  # Extrai os termos da formula para futura construcao de newdata em predict().
  terms_obj <- stats::terms(frame)
  # Extrai o vetor da variavel resposta y.
  y <- stats::model.response(frame)
  # Valida se todos os valores de y pertencem ao suporte da familia escolhida.
  if (!valid_response(y, dist)) {
    # Interrompe se houver observacoes fora do suporte (ex.: <= 0 ou >= 1 na Beta).
    stop("A variavel resposta y e incompativel com o suporte da familia ", dist$id, ".")
  }
  # Constroi a matriz de regressao X a partir da formula e dos dados.
  x <- stats::model.matrix(terms_obj, frame)
  # Extrai o termo offset da formula, caso o usuario tenha especificado um.
  offset <- stats::model.offset(frame)
  # Se nao houver offset na formula, cria um vetor de zeros do tamanho de y.
  if (is.null(offset)) {
    # Offset nulo garante b[t] = x_t' beta.
    offset <- numeric(length(y))
  }

  # Delega o ajuste numerico completo para o motor interno fit_garma_design().
  fit <- fit_garma_design(
    y           = y,
    x           = x,
    offset      = offset,
    dist        = dist,
    ar_lags     = ar_lags,
    ma_lags     = ma_lags,
    condition   = condition,
    ma_init     = ma_init,
    ma_scale    = ma_scale,
    start       = start,
    optimizer   = optimizer,
    control     = control,
    hessian     = hessian,
    trace       = trace_mode,
    vcov_method = vcov_method,
    score_tol   = score_tol,
    trace_every = as.integer(trace_every)
  )

  # Anexa metadados da formula necessarios para print(), summary() e predict().
  fit$call <- call
  # Salva os termos sem a resposta para processar 'newdata' com seguranca.
  fit$terms <- stats::delete.response(terms_obj)
  # Salva os niveis dos fatores categoricos presentes no ajuste.
  fit$xlevels <- stats::.getXlevels(terms_obj, frame)
  # Salva os contrastes utilizados na matriz de regressao.
  fit$contrasts <- attr(x, "contrasts")
  # Salva a constante 'zero' usada na transformacao das defasagens.
  fit$zero <- zero
  # Salva matriz de desenho, offset e control para reajustes (como no envelope).
  fit$training_design <- list(x = x, offset = offset, control = control)
  # Retorna o objeto ajustado da classe "garmaflex".
  fit
}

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
                             ma_init = c("regression", "zero_error", "baseline", "backcast"),
                             ma_scale = c("predictor", "response"),
                             start = NULL,
                             optimizer = c("nlminb", "optim", "Nelder-Mead"),
                             control = list(),
                             hessian = TRUE,
                             trace = "none",
                             vcov_method = "auto",
                             score_tol = 0.01,
                             trace_every = 25L) {
  # Valida as opcoes de inicializacao MA, escala MA e otimizador.
  ma_init <- match.arg(ma_init)
  # Valida a escala do termo de erro MA.
  ma_scale <- match.arg(ma_scale)
  # Valida o otimizador escolhido.
  optimizer <- match.arg(optimizer)
  # Obtem o tamanho total da serie temporal.
  n <- length(y)

  # Garante que a matriz de regressao X e o vetor offset nao contem NA ou Inf.
  if (any(!is.finite(x)) || any(!is.finite(offset))) {
    # Interrompe se houver covariaveis ou offset invalidos.
    stop("A matriz de regressao X e o vetor offset devem conter apenas valores finitos.")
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
    stop("condition deve ser um inteiro maior ou igual ao maior lag e menor que n.")
  }
  # Converte 'condition' explicitamente para inteiro.
  condition <- as.integer(condition)
  # Define os indices da amostra efetiva onde a log-verossimilhanca sera somada.
  keep <- seq.int(condition + 1L, n)

  # Verifica posto completo de X na amostra efetiva (evita colinearidade perfeita).
  if (ncol(x) > 0L && qr(x[keep, , drop = FALSE])$rank < ncol(x)) {
    # Interrompe se houver colunas linearmente dependentes em X[keep, ].
    stop("A matriz de regressao tem colunas linearmente dependentes na amostra efetiva.")
  }

  # Calcula z[t] = g(y_t*) uma unica vez antes da otimizacao.
  z <- transform_response(y, dist)
  # Se a transformacao falhou ou gerou valores nao finitos...
  if (!is.numeric(z) || length(z) != n || any(!is.finite(z))) {
    # Quando ha defasagens AR/MA, z finito e obrigatorio para a recursao.
    if (largest > 0L) {
      # Orienta o usuario a fornecer uma lag_transform compativel.
      stop("A transformacao das defasagens gerou valores invalidos. ",
           "Forneca uma funcao lag_transform compativel com a resposta e o link.")
    }
    # Em modelos puramente estaticos (sem lags), z nao entra na recursao.
    z <- rep(NA_real_, n)
  }

  # Identifica os nomes dos parametros auxiliares (todos exceto 'mu').
  extra_names <- setdiff(dist$pars, "mu")
  # Constroi o mapa de indices e nomes do vetor completo de parametros.
  idx <- build_parameter_index(x, ar_lags, ma_lags, extra_names)
  # Exige ao menos 1 parametro livre e graus de liberdade positivos (n_efetivo > k).
  if (idx$total == 0L || length(keep) <= idx$total) {
    # Interrompe quando nao ha observacoes efetivas suficientes para estimar k parametros.
    stop("O ajuste exige ao menos um parametro livre e mais observacoes efetivas que parametros.")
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

    # 2) Transforma cada parametro auxiliar da escala do link para a escala natural.
    extra <- stats::setNames(
      lapply(seq_along(extra_names), function(i) {
        # Aplica a funcao de ligacao inversa do i-esimo parametro auxiliar.
        dist$inv[[extra_names[i]]](par[idx$extra[i]])
      }),
      extra_names
    )
    # Verifica se todos os parametros auxiliares respeitam seus respectivos dominios.
    if (length(extra_names) > 0L) {
      # Aplica o validador de cada parametro auxiliar.
      valid_extra <- vapply(
        extra_names,
        function(nm) valid_parameter(extra[[nm]], dist$valid[[nm]]),
        logical(1L)
      )
      # Se algum parametro saiu do dominio (ex.: sigma <= 0), rejeita o ponto.
      if (!all(valid_extra)) {
        # Retorna NULL para que a funcao objetivo devolva Inf.
        return(NULL)
      }
    }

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
      c(list(y[keep], mu = mu_keep), extra, list(log = TRUE))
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
    if (is.null(value)) Inf else value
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
    trace_every = trace_every
  )

  # Confirma que a log-verossimilhanca e finita no ponto inicial antes de otimizar.
  if (any(!is.finite(start_par)) || !is.finite(objective(start_par))) {
    # Interrompe com mensagem clara caso o ponto inicial esteja fora do dominio.
    stop("Verossimilhanca inicial invalida. Verifique o link, a familia ou forneca 'start'.")
  }

  # Executa a otimizacao principal da log-verossimilhanca condicional negativa.
  opt <- optimize_garma(
    start       = start_par,
    objective   = objective,
    optimizer   = optimizer,
    control     = control,
    trace       = trace,
    trace_every = trace_every,
    stage       = "Ajuste principal",
    preliminary = FALSE
  )

  # Nomeia o vetor de estimativas finais na ordem oficial do modelo.
  par <- stats::setNames(opt$par, idx$names)
  # Reconstroi o estado completo filtrado na solucao otima.
  state <- safe_eval(par, "state")
  # Garante que a solucao final possui verossimilhanca valida.
  if (is.null(state)) {
    # Interrompe caso o otimizador tenha terminado em um ponto degenerado.
    stop("A solucao final produz verossimilhanca invalida.")
  }
  # Emite aviso amigavel se o otimizador nao reportou convergencia exata (code != 0).
  if (opt$code != 0L) {
    # Mantem o objeto ajustado acessivel para diagnostico pelo usuario.
    warning("O otimizador retornou codigo ", opt$code, ": ", opt$message, call. = FALSE)
  }

  # Calcula as raizes dos polinomios caracteristicos AR (estacionariedade) e MA (invertibilidade).
  roots <- list(
    ar = lag_roots(par[idx$ar], ar_lags, -1),
    ma = lag_roots(par[idx$ma], ma_lags,  1)
  )
  # Avisa caso alguma raiz AR ou MA esteja dentro ou sobre o circulo unitario.
  if (!admissible_roots(roots)) {
    # Diagnostico classico de estabilidade/invertibilidade em modelos ARMA/GARMA.
    warning("Ha raizes AR ou MA dentro ou sobre o circulo unitario (|raiz| <= 1).",
            call. = FALSE)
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
    trace         = !identical(trace, "none")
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
      ma_lags        = ma_lags,
      # Especificacao da recursao MA (Benjamin et al., 2003).
      ma_init        = ma_init,
      ma_scale       = ma_scale,
      # Raizes dos polinomios caracteristicos AR e MA.
      roots          = roots,
      # Informacoes de convergencia e esforco do otimizador.
      optimizer      = optimizer,
      convergence    = opt$code,
      message        = opt$message,
      iterations     = opt$iterations,
      evaluations    = opt$evaluations
    ),
    class = "garmaflex"
  )
}
