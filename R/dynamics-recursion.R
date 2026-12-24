# R/dynamics-recursion.R: historico e recursao AR/MA.

# ------------------------------------------------------------------------------
# Funcao auxiliar: valida e ordena os vetores de defasagens AR e MA.
# ------------------------------------------------------------------------------
check_lags <- function(lags, name, n) {
  # Se nenhuma defasagem foi informada (NULL ou vetor vazio), retorna vazio.
  if (is.null(lags) || length(lags) == 0L) {
    # Retorna vetor inteiro de comprimento zero.
    return(integer())
  }
  # Verifica se todas as defasagens sao inteiras, positivas, finitas, < n e unicas.
  invalid <- !is.numeric(lags) ||
    any(!is.finite(lags) | lags < 1 | lags != floor(lags) | lags >= n) ||
    anyDuplicated(lags) > 0L
  # Se houver qualquer problema, interrompe indicando qual argumento falhou.
  if (invalid) {
    # Exibe mensagem explicativa com o nome do argumento invalido.
    stop(name, " must contain distinct positive integer lags smaller than n.")
  }
  # Ordena em ordem crescente e converte explicitamente para inteiro.
  sort(as.integer(lags))
}

# Especificacao AR guardada no ajuste. Objetos anteriores a 0.3.5
# nao possuem esse campo e usavam exclusivamente a recursao centrada.
model_ar_type <- function(object) {
  # Valida tambem objetos restaurados, sem reinterpretar um valor desconhecido.
  if (is.null(object$ar_type)) return("centered")
  if (!is.character(object$ar_type) || length(object$ar_type) != 1L ||
      !object$ar_type %in% c("centered", "direct")) {
    stop("Invalid stored ar_type. Expected 'centered' or 'direct'.")
  }
  object$ar_type
}

# Estados para previsao e envelopes. Ajustes antigos podem guardar apenas
# eta e mu com NA no trecho condicionado. Se esse trecho ainda for usado
# por uma defasagem, reconstitui apenas a inicializacao, sem reajustar.
garma_history <- function(object) {
  state <- object$state
  init <- if (is.null(object$ma_init)) "regression" else object$ma_init
  scale <- if (is.null(object$ma_scale)) "predictor" else object$ma_scale
  eta <- state$eta_raw
  mu <- state$mu_raw
  # Os campos *_raw ja cobrem o trecho inicial nos objetos atuais.
  initial <- if (is.null(eta) || is.null(mu)) {
    seq_len(if (is.null(object$condition)) object$keep[1L] - 1L else object$condition)
  } else integer()
  if (is.null(eta)) {
    eta <- state$eta
    eta[initial] <- if (init == "garmafit") {
      0
    } else if (init == "zero_error" && scale == "predictor") {
      object$z[initial]
    } else {
      state$b[initial]
    }
  }
  if (is.null(mu)) {
    mu <- state$mu
    if (scale == "response" && length(initial)) {
      mu[initial] <- if (init == "zero_error") {
        object$response[initial]
      } else if (init == "garmafit") {
        object$family$inv$mu(0)
      } else {
        object$family$inv$mu(state$b[initial])
      }
    }
  }
  list(eta = eta, mu = mu, ma_init = init, ma_scale = scale,
       ar_type = model_ar_type(object))
}

# ------------------------------------------------------------------------------
# Recursao unica para ajuste, previsao plug-in e simulacao condicional.
#
# Equacao geral com indicador kappa (1: centered; 0: direct):
#   eta[t] = b[t] + sum_{i in ar_lags} ar_i * (z[t - i] - kappa*b[t - i])
#                 + sum_{j in ma_lags} ma_j * e[t - j]
# onde:
#   - b[t] = x_t' beta + offset[t] e o preditor linear da regressao;
#   - z[t] = h(y_t*) e a resposta transformada pelas defasagens;
#   - centered: subtrai b defasado (GARMA convencional); direct: usa z diretamente;
#   - e[t] = z[t] - eta[t]       se ma_scale == "predictor";
#   - e[t] = y[t] - mu[t]        se ma_scale == "response".
#
# Inicializacao no trecho condicionado t < first:
#   - "regression" (padrao), "baseline" ou "backcast": eta[t] = b[t];
#   - "zero_error": e[t] = 0 na escala MA escolhida;
#   - "garmafit": eta[t] = 0 e, na escala da resposta, mu[t] = g^{-1}(0).
# Na previsao, preserva-se o estado filtrado ate a origem da previsao.
# ------------------------------------------------------------------------------
walk_garma <- function(b,
                       z,
                       y = NULL,
                       ar = numeric(),
                       ma = numeric(),
                       ar_lags = integer(),
                       ma_lags = integer(),
                       first = 1L,
                       family = NULL,
                       extra = list(),
                       ma_init = c("regression", "zero_error", "baseline", "backcast", "garmafit"),
                       ma_scale = c("predictor", "response"),
                       mode = c("fit", "simulation", "plugin"),
                       eta_init = NULL,
                       mu_init = NULL,
                       ar_type = c("centered", "direct")) {
  # Os dois nomes alternativos de regression seguem o mesmo ramo.
  mode <- match.arg(mode)
  ma_init <- match.arg(ma_init)
  # Valida a escala do termo de erro MA ("predictor" ou "response").
  ma_scale <- match.arg(ma_scale)
  # A escolha da parcela AR e independente da inicializacao e escala MA.
  ar_type <- match.arg(ar_type)
  centered <- identical(ar_type, "centered")
  # Obtem o tamanho total da serie (treino ou historico + horizonte futuro).
  n <- length(b)
  # Garante que 'first' e maior que a maior defasagem para nao acessar indice <= 0.
  max_lag <- max(c(0L, ar_lags, ma_lags))
  # Interrompe de forma segura se a condicao inicial for menor que o maior lag.
  if (first <= max_lag || first > n) {
    # Evita acesso a indices fora dos limites do vetor.
    stop("first must exceed the largest lag and be no greater than n.")
  }
  # Inicializacao do filtro de garmaFit(). Historico fornecido tem prioridade.
  if (is.null(eta_init) && ma_init == "garmafit") {
    eta_init <- b
    eta_init[seq_len(first - 1L)] <- 0
  }
  # Define os indices efetivos que serao avaliados pela recursao.
  keep <- seq.int(first, n)

  # ============================================================================
  # CAMINHO RAPIDO 1: Ajuste sem termo MA (modelo estatico ou AR puro).
  # Calcula tudo de forma 100% vetorizada, sem nenhum laco 'for' no tempo t.
  # ============================================================================
  if (mode == "fit" && length(ma_lags) == 0L) {
    # Inicia pelo preditor linear da regressao no trecho efetivo keep.
    eta_keep <- b[keep]
    # Se existirem defasagens AR, soma cada contribuicao de forma vetorizada.
    if (length(ar_lags) > 0L) {
      # Precalcula a entrada AR: desvio de b ou observacao transformada.
      ar_input <- if (centered) z - b else z
      # Percorre apenas os lags AR ativos (em geral 1 a 5 iteracoes, nao n).
      for (k in seq_along(ar_lags)) {
        # Soma a contribuicao AR de todos os instantes de uma vez.
        eta_keep <- eta_keep + ar[k] * ar_input[keep - ar_lags[k]]
      }
    }
    # Se algum valor de eta explodiu ou ficou NaN, sinaliza avaliacao invalida.
    if (any(!is.finite(eta_keep))) {
      # Retorna NULL para a funcao objetivo devolver Inf ao otimizador.
      return(NULL)
    }
    # Monta o vetor completo de eta preservando o estado em 1:(first - 1).
    eta <- if (!is.null(eta_init)) eta_init else b
    # Preenche o trecho efetivo com os valores calculados.
    eta[keep] <- eta_keep
    # Retorna o estado filtrado (sem serie simulada).
    return(list(eta = eta, mu = NULL, y = NULL))
  }

  # ============================================================================
  # CAMINHO RAPIDO 2: Ajuste ARMA na escala do preditor via stats::filter (em C).
  # Reescreve a equacao linear de eta[t] como:
  #   eta[t] = rhs[t] - sum_{j=1}^{q_max} a_j * eta[t - j]
  # e delega a recursao ao filtro compilado em C do R base (stats::filter).
  # ============================================================================
  if (mode == "fit" && ma_scale == "predictor") {
    # Inicia o lado direito conhecido (rhs) com o preditor de regressao b[t].
    rhs <- b[keep]
    # Se houver defasagens AR, soma-as de forma vetorizada no lado direito.
    if (length(ar_lags) > 0L) {
      # Precalcula a entrada AR da especificacao escolhida.
      ar_input <- if (centered) z - b else z
      # Adiciona a parcela de cada lag AR ao vetor rhs.
      for (k in seq_along(ar_lags)) {
        # Soma phi_k vezes a entrada AR defasada.
        rhs <- rhs + ar[k] * ar_input[keep - ar_lags[k]]
      }
    }
    # Determina a maior defasagem MA para dimensionar o vetor do filtro em C.
    q_max <- max(ma_lags)
    # Cria vetor denso de coeficientes MA (posicoes sem lag permanecem zero).
    a_vec <- numeric(q_max)
    # Preenche a_vec nos lags selecionados e soma theta_k * z[t - lag_k] em rhs.
    for (k in seq_along(ma_lags)) {
      # Recupera a defasagem j associada ao k-esimo coeficiente MA.
      lag_j <- ma_lags[k]
      # Posiciona theta_k na posicao lag_j do filtro recursivo.
      a_vec[lag_j] <- ma[k]
      # Soma a parcela conhecida theta_k * z[t - lag_j] ao lado direito.
      rhs <- rhs + ma[k] * z[keep - lag_j]
    }
    # Define o estado de eta no trecho condicionado 1:(first - 1).
    eta <- if (!is.null(eta_init)) {
      # Usa o historico ja filtrado quando fornecido externamente.
      eta_init
    } else if (ma_init == "zero_error") {
      # Com eta = z em t < first, garantimos erro inicial nulo e[t] = z[t] - eta[t] = 0.
      z
    } else {
      # Com eta = b em t < first, reproduzimos a inicializacao por regressao.
      b
    }
    # Extrai exatamente os q_max valores imediatamente anteriores a 'first'.
    eta_hist <- eta[seq.int(first - q_max, first - 1L)]
    # Executa o filtro recursivo em C; init recebe o historico em ordem reversa.
    eta_keep <- as.numeric(
      stats::filter(rhs, filter = -a_vec, method = "recursive", init = rev(eta_hist))
    )
    # Se a recursao MA divergiu (NaN ou Inf), sinaliza parametro invalido.
    if (any(!is.finite(eta_keep))) {
      # Retorna NULL para que a funcao objetivo devolva Inf.
      return(NULL)
    }
    # Grava os valores filtrados no trecho efetivo keep.
    eta[keep] <- eta_keep
    # Retorna o preditor linear filtrado (mu sera calculado em bloco no fit.R).
    return(list(eta = eta, mu = NULL, y = NULL))
  }

  # ============================================================================
  # CAMINHO 3: Recursao passo a passo (escala da resposta ou previsao).
  # Necessario quando o erro MA usa y[t] - mu[t] (nao linear em eta) ou quando
  # a resposta futura precisa ser gerada ou substituida pelo valor plug-in.
  # ============================================================================
  # Inicializa o vetor eta conforme o historico fornecido ou a regra ma_init.
  eta <- if (!is.null(eta_init)) {
    # Preserva o historico filtrado fornecido.
    eta_init
  } else if (ma_init == "zero_error" && ma_scale == "predictor") {
    # Garante e[t] = z[t] - eta[t] = 0 no trecho condicionado.
    z
  } else {
    # Inicia com o preditor de regressao b.
    b
  }
  # Inicializa o vetor mu (necessario na escala da resposta e na simulacao).
  mu_vec <- if (!is.null(mu_init)) {
    # Preserva o historico de medias condicionais fornecido.
    mu_init
  } else if (ma_scale == "response") {
    # Define mu no trecho condicionado conforme a regra ma_init.
    if (ma_init == "zero_error") {
      # Com mu[t] = y[t] em t < first, impoe erro inicial exato e[t] = y[t] - mu[t] = 0.
      as.numeric(y)
    } else if (ma_init == "garmafit") {
      rep_len(family$inv$mu(0), n)
    } else {
      # Com mu[t] = g^{-1}(b[t]) em t < first, usa a media da regressao inicial.
      family$inv$mu(b)
    }
  } else {
    # Na escala do preditor, mu_vec so precisa ser preenchido a partir de 'first'.
    rep(NA_real_, n)
  }
  # Inicializa o vetor de respostas y_vec (usado no ajuste ou preenchido na simulacao).
  y_vec <- if (mode != "fit") {
    # Se existe historico de y (ex.: previsao com ma_scale == "response"), mantem-no.
    if (!is.null(y)) as.numeric(y) else rep(NA_real_, n)
  } else {
    # No ajuste, utiliza diretamente a serie observada.
    as.numeric(y)
  }

  # Percorre cada instante t do trecho efetivo em ordem cronologica.
  for (t in keep) {
    # Comeca o preditor no instante t pela componente de regressao b[t].
    val <- b[t]
    # Se existirem defasagens AR, soma a contribuicao autoregressiva.
    if (length(ar_lags) > 0L) {
      # Indices defasados t - i correspondentes aos lags AR ativos.
      idx_ar <- t - ar_lags
      # No caminho sequencial, z e atualizado apos cada previsao/sorteio.
      # Aplica a mesma regra dos caminhos vetorizado e stats::filter().
      ar_input <- if (centered) z[idx_ar] - b[idx_ar] else z[idx_ar]
      val <- val + sum(ar * ar_input)
    }
    # Se existirem defasagens MA, soma a contribuicao de medias moveis.
    if (length(ma_lags) > 0L) {
      # Indices defasados t - j correspondentes aos lags MA ativos.
      idx_ma <- t - ma_lags
      # Calcula o erro defasado conforme a escala escolhida.
      err_ma <- if (ma_scale == "predictor") {
        # Escala do preditor linear: e[t - j] = z[t - j] - eta[t - j].
        z[idx_ma] - eta[idx_ma]
      } else {
        # Escala da resposta (Benjamin et al. 2003, Eq. 5): e[t - j] = y[t - j] - mu[t - j].
        y_vec[idx_ma] - mu_vec[idx_ma]
      }
      # Soma sum(theta_j * e[t - j]).
      if (mode == "plugin") err_ma[idx_ma >= first] <- 0
      val <- val + sum(ma * err_ma)
    }
    # Se o preditor linear nao for finito, interrompe retornando NULL.
    if (!is.finite(val)) {
      # Sinaliza trajetoria ou conjunto de parametros invalido.
      return(NULL)
    }
    # Salva o preditor linear do instante t.
    eta[t] <- val
    # Converte eta[t] para a escala de mu[t] aplicando g^{-1}(eta[t]).
    mu_t <- family$inv$mu(val)
    # Verifica se mu[t] respeita o dominio valido da familia.
    if (!valid_parameter(mu_t, family$valid$mu)) {
      # Interrompe caso mu[t] tenha saido do dominio permitido.
      return(NULL)
    }
    # Armazena o parametro condicional, que pode ser um quantil.
    mu_vec[t] <- mu_t
    # No plug-in, as inovacoes FUTURAS sao zero nas duas escalas, inclusive
    # para familias em que mu e um quantil. Os erros observados continuam ativos.
    if (mode == "plugin") {
      # O AR futuro usa a mesma transformacao do ajuste, aplicada a mu.
      z_t <- transform_response(mu_t, family)
      if (length(z_t) != 1L || !is.finite(z_t)) return(NULL)
      z[t] <- z_t
      y_vec[t] <- mu_t
    } else if (mode == "simulation") {
      # Gera uma realizacao da distribuicao condicional no instante t.
      y_t <- suppressWarnings(do.call(family$r, c(list(1L, mu = mu_t), extra)))
      # Objetos serializados podem reter o gerador anterior a 0.3.1.
      # Nao alterar geradores personalizados ou atomos de familias mistas.
      if (length(y_t) != 1L) return(NULL)
      if (y_t %in% c(0, 1) && legacy_unit_generator(family)) {
        y_t <- unit_interior(y_t)
      }
      # Valida inclusive os resultados recuperados de objetos antigos.
      if (!valid_response(y_t, family)) {
        # Interrompe se o gerador produzir valor fora do suporte ou NaN.
        return(NULL)
      }
      # Armazena o valor simulado no vetor de respostas.
      y_vec[t] <- y_t
      # Se o modelo possui lags, atualiza z[t] = g(y_t*) para os passos futuros.
      if (length(ar_lags) > 0L || length(ma_lags) > 0L) {
        # Aplica a transformacao de defasagens ao valor recem-simulado.
        z_t <- transform_response(y_t, family)
        # Garante que z_t e escalar e finito.
        if (length(z_t) != 1L || !is.finite(z_t)) {
          # Interrompe caso a transformacao falhe na simulacao.
          return(NULL)
        }
        # Salva z[t] para alimentar os passos t + 1, t + 2, ...
        z[t] <- z_t
      }
    }
  }
  # Retorna o estado completo filtrado (e a serie simulada quando ha simulacao).
  list(eta = eta, mu = mu_vec, y = if (mode == "simulation") y_vec else NULL)
}
