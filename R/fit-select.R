# R/fit-select.R: selecao de ordens.

# ------------------------------------------------------------------------------
# Funcao exportada: garma_select()
# Realiza busca em grade sobre combinacoes de defasagens (ar_lags, ma_lags)
# usando um periodo de condicionamento 'condition' COMUM a todos os modelos,
# garantindo que AIC, BIC e AICc comparem exatamente as mesmas observacoes.
# ------------------------------------------------------------------------------
garma_select <- function(formula,
                         data,
                         family = gamlss.dist::NO,
                         ar_grid = list(integer(), 1L, 1:2),
                         ma_grid = list(integer(), 1L, 1:2),
                         criterion = c("AIC", "BIC", "AICc"),
                         condition = NULL,
                         refit_best = TRUE,
                         trace = FALSE,
                         ...,
                         hessian = TRUE,
                         ar_type = "centered") {
  # Valida o criterio de selecao escolhido pelo usuario.
  criterion <- match.arg(criterion)
  # Uma escolha ou vetor das duas escolhas. Default: somente centered.
  if (!is.character(ar_type) || !length(ar_type) ||
      !all(ar_type %in% c("centered", "direct"))) {
    stop("ar_type must contain 'centered', 'direct', or both.")
  }
  ar_types <- unique(ar_type)
  # Valida que ar_grid e ma_grid sao listas nao vazias de vetores de defasagens.
  if (!is.list(ar_grid) || length(ar_grid) == 0L || !is.list(ma_grid) || length(ma_grid) == 0L) {
    stop("ar_grid and ma_grid must be nonempty lists of lag vectors (e.g. list(integer(), 1L, 1:2)).")
  }

  # A seleção de ordens usa EDF para candidatos suaves, não o número bruto de coeficientes.
  has_smooth <- formula_calls(formula, "s")
  # AICc clássico não é justificado para suavização penalizada.
  if (has_smooth && criterion == "AICc") stop("Use AIC or BIC for smooth models; classical AICc is not supported.")
  # Determina o maior lag presente em toda a grade para fixar um 'condition' comum.
  all_lags <- c(0L, unlist(ar_grid, use.names = FALSE), unlist(ma_grid, use.names = FALSE))
  max_grid_lag <- as.integer(max(all_lags))
  # Se o usuario nao informou 'condition', usa o minimo comum a toda a grade.
  common_condition <- if (is.null(condition)) max_grid_lag else as.integer(condition)
  # Garante que 'condition' informado e pelo menos tao grande quanto o maior lag da grade.
  if (common_condition < max_grid_lag) {
    stop("condition (", common_condition, ") must be >= the largest grid lag (", max_grid_lag, ").")
  }

  # Funcao auxiliar para formatar um vetor de lags como texto curto (ex.: "1,2" ou "0").
  fmt_lags <- function(v) {
    if (length(v) == 0L) "none" else paste(sort(as.integer(v)), collapse = ",")
  }

  # Inicializa listas para armazenar linhas da tabela de comparacao e especificacoes.
  rows <- list()
  specs <- list()
  counter <- 0L

  # Percorre todas as combinacoes de especificacao AR e defasagens.
  for (ar_spec in ar_types) {
    for (ar_l in ar_grid) {
      for (ma_l in ma_grid) {
        # Avanca o identificador da combinacao atual.
        counter <- counter + 1L
        # Armazena os vetores de lags desta combinacao para eventual reajuste final.
        specs[[counter]] <- list(ar_lags = ar_l, ma_lags = ma_l, ar_type = ar_spec)

        # Ajusta o candidato com hessian = FALSE para acelerar a busca em grade.
        fit_i <- tryCatch(
          suppressWarnings(
            garma_fit(
              formula   = formula,
              data      = data,
              family    = family,
              ar_lags   = ar_l,
              ma_lags   = ma_l,
              ar_type   = ar_spec,
              condition = common_condition,
              hessian   = has_smooth,
              trace     = trace,
              ...
            )
          ),
          error = function(e) e
        )

        # Se ocorreu erro no ajuste deste candidato, registra linha com NAs e mensagem.
        if (inherits(fit_i, "error")) {
          rows[[counter]] <- data.frame(
            id          = counter,
            ar_lags     = fmt_lags(ar_l),
            ma_lags     = fmt_lags(ma_l),
            ar_type     = ar_spec,
            k           = NA_integer_,
            edf         = NA_real_,
            nobs        = NA_integer_,
            logLik      = NA_real_,
            AIC         = NA_real_,
            BIC         = NA_real_,
            AICc        = NA_real_,
            convergence = NA_integer_,
            stable      = NA,
            max_score   = NA_real_,
            error       = conditionMessage(fit_i),
            stringsAsFactors = FALSE
          )
        } else {
          # Extrai logLik, numero de parametros k e tamanho efetivo n_ef.
          ll <- as.numeric(logLik(fit_i))
          k_par <- attr(logLik(fit_i), "df")
          n_ef <- nobs(fit_i)
          # Calcula AIC, BIC e AICc (corrigido para amostras finitas).
          aic_val <- -2 * ll + 2 * k_par
          bic_val <- -2 * ll + log(n_ef) * k_par
          aicc_val <- if (!has_smooth && is.finite(k_par) && n_ef > k_par + 1L) {
            aic_val + (2 * k_par * (k_par + 1)) / (n_ef - k_par - 1)
          } else {
            Inf
          }
          # Verifica se todas as raizes AR e MA estao estritamente fora do circulo unitario.
          is_stable <- admissible_roots(fit_i$roots)

          # Registra as metricas completas deste candidato na tabela.
          rows[[counter]] <- data.frame(
            id          = counter,
            ar_lags     = fmt_lags(ar_l),
            ma_lags     = fmt_lags(ma_l),
            ar_type     = ar_spec,
            k           = length(coef(fit_i)),
            edf         = k_par,
            nobs        = n_ef,
            logLik      = ll,
            AIC         = aic_val,
            BIC         = bic_val,
            AICc        = aicc_val,
            convergence = fit_i$convergence,
            stable      = is_stable,
            max_score   = fit_i$max_score,
            error       = "",
            stringsAsFactors = FALSE
          )
        }
      }
    }
  }

  # Consolida todos os candidatos em um unico data.frame.
  table_df <- do.call(rbind, rows)
  # A mesma regra governa a ordenacao e a escolha. Mantem na tabela
  # os ajustes instaveis, os que falharam e os de AICc indefinido.
  table_df$eligible <- table_df$convergence %in% 0L &
    table_df$stable %in% TRUE & is.finite(table_df[[criterion]])
  # A ordem do criterio e fixa. Se um reajuste falhar, ele deixa o
  # grupo elegivel antes de se montar a tabela final.
  ord <- order(table_df[[criterion]], table_df$id, na.last = TRUE)

  # Reajusta apenas candidatos admissiveis, sob o mesmo condicionamento.
  # Se o reajuste perder convergencia ou estabilidade, tenta o proximo.
  best_fit <- NULL
  if (isTRUE(refit_best)) {
    for (i in ord[table_df$eligible[ord]]) {
      spec <- specs[[table_df$id[i]]]
      candidate <- tryCatch(
        garma_fit(
          formula   = formula,
          data      = data,
          family    = family,
          ar_lags   = spec$ar_lags,
          ma_lags   = spec$ma_lags,
          ar_type   = spec$ar_type,
          condition = common_condition,
          hessian   = hessian || has_smooth,
          trace     = trace,
          ...
        ),
        error = function(e) e
      )
      if (inherits(candidate, "error")) {
        table_df$error[i] <- paste("Refit:", conditionMessage(candidate))
      } else if (!isTRUE(candidate$convergence == 0L) ||
                 !admissible_roots(candidate$roots) ||
                 !is.finite(as.numeric(logLik(candidate)))) {
        table_df$error[i] <- "Refit failed convergence, root admissibility or finite logLik."
      } else {
        best_fit <- candidate
        break
      }
      table_df$eligible[i] <- FALSE
    }
    if (is.null(best_fit)) {
      warning("No eligible candidate for criterion ", criterion,
              ". Inspect the selection table.", call. = FALSE)
    }
  }

  # Convergencia declarada pelo otimizador nao garante escore proximo de zero.
  if (!is.null(best_fit) && !isTRUE(best_fit$max_score <= best_fit$score_tol)) {
    warning("The selected model has a maximum normalized score of ",
            format(best_fit$max_score, digits = 3), " (tolerance ",
            best_fit$score_tol, "). The optimum may be inaccurate; try n_starts.",
            call. = FALSE)
  }

  # Preserva a ordem do criterio dentro de cada grupo.
  ok <- table_df$eligible[ord]
  table_df <- table_df[c(ord[ok], ord[!ok]), , drop = FALSE]
  rownames(table_df) <- NULL
  # Retorna tabela ranqueada, criterio utilizado, condition comum e melhor modelo.
  structure(
    list(
      table     = table_df,
      criterion = criterion,
      condition = common_condition,
      ar_types  = ar_types,
      best      = best_fit
    ),
    class = "garma_select"
  )
}

# ------------------------------------------------------------------------------
# Metodo S3 print() para "garma_select": exibe o ranking dos modelos avaliados.
# ------------------------------------------------------------------------------
print.garma_select <- function(x, digits = 3L, ...) {
  # Informa o criterio usado e o periodo de condicionamento comum.
  cat("GARMA order selection | Criterion:", x$criterion,
      "| common condition =", x$condition, "\n\n")
  # Exibe a tabela de candidatos sem a coluna auxiliar 'id'.
  cols_show <- setdiff(names(x$table), "id")
  print(x$table[, cols_show, drop = FALSE], row.names = FALSE, digits = digits)
  invisible(x)
}
