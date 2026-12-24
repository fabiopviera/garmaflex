# R/fit-start.R: indices dos parametros e valores iniciais.

# ------------------------------------------------------------------------------
# Funcao auxiliar: organiza os indices e nomes padronizados do vetor de
# parametros na ordem: [regressao beta | termos AR | termos MA | links extras].
# Um parametro auxiliar com matriz em extra_design ocupa uma posicao por coluna.
# ------------------------------------------------------------------------------
build_parameter_index <- function(x, ar_lags, ma_lags, extra_names,
                                  extra_design = list()) {
  # Quantidade de coeficientes de regressao (colunas da matriz de desenho X).
  n_beta <- ncol(x)
  # Quantidade de defasagens autoregressivas selecionadas.
  n_ar <- length(ar_lags)
  # Quantidade de defasagens de medias moveis selecionadas.
  n_ma <- length(ma_lags)
  # Coeficientes de cada parametro auxiliar (ex.: sigma, phi, nu).
  labels <- lapply(extra_names, function(nm) {
    W <- extra_design[[nm]]
    if (is.null(W)) paste0("link:", nm) else paste0(nm, ":", colnames(W))
  })
  n_extra <- sum(lengths(labels))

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
  # Rotulos na escala do link: "link:sigma" ou "sigma:(Intercept)", "sigma:x".
  names_extra <- as.character(unlist(labels))
  # Posicoes de cada parametro auxiliar no vetor completo.
  owner <- factor(rep(extra_names, lengths(labels)), levels = extra_names)

  # Concatena todos os nomes na ordem exata do vetor de parametros.
  all_names <- c(names_beta, names_ar, names_ma, names_extra)

  # Retorna a estrutura completa de indexacao.
  list(
    beta  = ix_beta,
    ar    = ix_ar,
    ma    = ix_ma,
    extra = ix_extra,
    extra_of = split(ix_extra, owner),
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
  stop("Could not generate a starting value for '", nm,
       "'. Supply start or define defaults in garma_family().")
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
                               trace_every,
                               method = "BFGS",
                               gradient = NULL,
                               extra_design = list()) {
  # Caso 1: o usuario forneceu explicitamente o vetor 'start'.
  if (!is.null(start)) {
    # Valida tipo numerico, comprimento exato e finitude de todos os elementos.
    if (!is.numeric(start) || length(start) != idx$total || any(!is.finite(start))) {
      # Informa o tamanho e a ordem exatos esperados no vetor start.
      stop("start must contain ", idx$total,
           " finite values in order: regression, AR, MA and auxiliary links.")
    }
    # Se 'start' for nomeado, permite reordenacao segura pelos nomes oficiais.
    if (!is.null(names(start))) {
      # Impede nomes duplicados ou incompatíveis com os parametros do modelo.
      if (anyDuplicated(names(start)) > 0L || !setequal(names(start), idx$names)) {
        # Interrompe mostrando que os nomes nao batem com o modelo.
        stop("start names do not match the model parameters.")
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
  extra0 <- unlist(lapply(extra_names, function(nm) {
    link0 <- resolve_default_param(nm, dist, y_keep = y[keep])
    W <- extra_design[[nm]]
    if (is.null(W)) return(link0)
    # Coeficientes que reproduzem o valor constante, se W tiver intercepto.
    gamma <- stats::lm.fit(W[keep, , drop = FALSE], rep(link0, length(keep)))$coefficients
    ifelse(is.finite(gamma), gamma, 0)
  }), use.names = FALSE)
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
    static_gradient <- if (is.null(gradient)) NULL else function(values) {
      full <- start_vec
      full[static_ix] <- values
      gradient(full)[static_ix]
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
        stage       = "Static initialization",
        preliminary = TRUE,
        gradient    = static_gradient,
        method      = method
      ),
      error = function(e) {
        # Se o trace estiver ativo, informa que a etapa preliminar foi pulada.
        if (!identical(trace, "none")) {
          # Exibe o motivo sem interromper o ajuste principal.
          message("Static initialization skipped: ", conditionMessage(e))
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
