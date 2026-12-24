# R/fit-optimizer.R: escolha e execucao do otimizador.

# ------------------------------------------------------------------------------
# Funcao auxiliar: padroniza o argumento 'trace' em um de tres modos possiveis:
#   - "compact": tabela resumida (avaliacao e melhor logLik ate o momento);
#   - "full"   : saida nativa completa do otimizador escolhido;
#   - "none"   : execucao totalmente silenciosa.
# ------------------------------------------------------------------------------
normalize_trace_mode <- function(trace) {
  # Se o usuario passou TRUE, ativa o modo resumido ("compact").
  if (isTRUE(trace)) {
    # Retorna o modo padrao de acompanhamento enxuto.
    return("compact")
  }
  # Se o usuario passou FALSE, desativa todas as mensagens ("none").
  if (identical(trace, FALSE)) {
    # Retorna o modo silencioso.
    return("none")
  }
  # Caso seja texto, valida se pertence as tres opcoes aceitas.
  match.arg(trace, c("compact", "full", "none"))
}

# ------------------------------------------------------------------------------
# Funcao auxiliar: envolve a funcao objetivo para imprimir progresso compacto
# sem redirecionar a saida padrao do R (evita fragilidades de sink() em
# RMarkdown, Quarto, Shiny ou execucoes paralelas).
# ------------------------------------------------------------------------------
wrap_compact_objective <- function(objective, every) {
  # Contador do numero total de avaliacoes da funcao objetivo.
  n_eval <- 0L
  # Guarda o menor valor da log-verossimilhanca negativa (nll) observado.
  best_nll <- Inf
  # Guarda o numero da ultima avaliacao exibida no console.
  last_shown <- 0L

  # Funcao interna auxiliar para formatar e exibir uma linha de progresso.
  show_line <- function(eval_id, nll_val) {
    # Imprime apenas quando o melhor valor ate agora e finito.
    if (is.finite(nll_val)) {
      # Exibe numero da avaliacao e melhor log-verossimilhanca (= -nll).
      message(sprintf("  %10d  %14.6f", eval_id, -nll_val))
      # Atualiza o registro da ultima avaliacao exibida.
      last_shown <<- eval_id
    }
  }

  # Retorna uma lista com a funcao objetivo instrumentada e o fechamento final.
  list(
    # Funcao que sera entregue diretamente ao otimizador (nlminb ou optim).
    fn = function(par) {
      # Incrementa o contador de avaliacoes a cada chamada do otimizador.
      n_eval <<- n_eval + 1L
      # Avalia a log-verossimilhanca negativa no vetor de parametros atual.
      val <- objective(par)
      # Se o valor e finito e melhora o melhor ponto conhecido, atualiza best_nll.
      if (is.finite(val) && val < best_nll) {
        # Registra a nova melhor log-verossimilhanca negativa.
        best_nll <<- val
      }
      # Exibe a primeira avaliacao valida e depois a cada 'every' avaliacoes.
      if (n_eval == 1L || (n_eval %% every == 0L)) {
        # Mostra o progresso acumulado no console via message().
        show_line(n_eval, best_nll)
      }
      # Devolve exatamente o valor calculado para o otimizador continuar.
      val
    },
    # Funcao chamada ao final da otimizacao para exibir o ultimo ponto se faltou.
    finish = function(final_nll) {
      # Atualiza best_nll caso o resultado final seja ainda menor.
      if (is.finite(final_nll) && final_nll < best_nll) {
        # Salva o valor final otimo.
        best_nll <<- final_nll
      }
      # Se a ultima avaliacao ainda nao foi impressa, imprime a linha final.
      if (n_eval > last_shown) {
        # Exibe o resumo da avaliacao final.
        show_line(n_eval, best_nll)
      }
    }
  )
}

# ------------------------------------------------------------------------------
# Funcao interna: executa o otimizador escolhido e devolve um resultado unico
# e padronizado (par, value, code, message, iterations, evaluations).
# ------------------------------------------------------------------------------
optimize_garma <- function(start,
                           objective,
                           optimizer = c("nlminb", "optim", "Nelder-Mead"),
                           control = list(),
                           trace = "none",
                           trace_every = 25L,
                           stage = "Main fit",
                           preliminary = FALSE,
                           gradient = NULL,
                           method = "BFGS") {
  # Valida o nome do otimizador escolhido.
  optimizer <- match.arg(optimizer)
  # Valida os métodos determinísticos disponibilizados pelo optim.
  method <- match.arg(method, c("BFGS", "Nelder-Mead", "CG"))
  # Garante que 'control' e uma lista de opcoes para repassar ao otimizador.
  if (!is.list(control) || (length(control) && (is.null(names(control)) || any(!nzchar(names(control))) || anyDuplicated(names(control))))) {
    # Interrompe caso o usuario forneca algo diferente de lista em control.
    stop("control must be a named list of optimizer settings.")
  }
  # Ativa tabela compacta somente no ajuste principal quando trace == "compact".
  use_compact <- identical(trace, "compact") && !isTRUE(preliminary)
  # Ativa o relatorio nativo do otimizador somente quando trace == "full".
  use_native <- identical(trace, "full")

  # Exibe cabecalho de etapa quando o acompanhamento esta ativo.
  if (use_compact || use_native) {
    # Informa o nome da etapa e qual otimizador esta rodando.
    message("\n", stage, " (", optimizer, ")")
  }
  # No modo compacto, imprime o cabecalho das duas colunas da tabela.
  if (use_compact) {
    # Coluna 1: contagem de avaliacoes; Coluna 2: melhor log-verossimilhanca.
    message(sprintf("  %10s  %14s", "Evaluation", "Best -objective"))
  }

  # Prepara o rastreador compacto (se ativo) ou usa a funcao objetivo pura.
  tracker <- if (use_compact) wrap_compact_objective(objective, trace_every) else NULL
  # Define a funcao efetiva que sera minimizada.
  fn_to_run <- if (use_compact) tracker$fn else objective

  # ============================================================================
  # Bloco de execucao conforme o otimizador selecionado
  # ============================================================================
  if (optimizer == "nlminb") {
    # Define limites padrao generosos de iteracoes e avaliacoes para o nlminb.
    defaults <- list(eval.max = 1500L, iter.max = 750L, trace = 0L)
    # Mescla as opcoes do usuario sobre os valores padrao.
    settings <- utils::modifyList(defaults, control)
    # Controla o trace nativo do nlminb conforme o modo selecionado.
    settings$trace <- if (use_native) max(1L, as.integer(settings$trace)) else 0L
    # Executa o otimizador nlminb (com gradiente opcional, se fornecido).
    raw <- stats::nlminb(
      start     = start,
      objective = fn_to_run,
      gradient  = gradient,
      control   = settings
    )
    # Padroniza os campos de saida do nlminb.
    out <- list(
      # Vetor de parametros otimo encontrado.
      par         = raw$par,
      # Valor minimo da log-verossimilhanca negativa.
      value       = raw$objective,
      # Codigo de convergencia (0 indica convergencia bem-sucedida).
      code        = as.integer(raw$convergence),
      # Mensagem textual retornada pelo algoritmo.
      message     = if (is.null(raw$message)) "" else as.character(raw$message),
      # Numero de iteracoes executadas.
      iterations  = as.integer(raw$iterations),
      # Numero de avaliacoes da funcao objetivo (e gradiente).
      evaluations = raw$evaluations
    )
  } else {
    # Define o metodo do stats::optim ("BFGS" quando optimizer == "optim").
    opt_method <- if (optimizer == "optim") method else "Nelder-Mead"
    # Define limites padrao de iteracoes (Nelder-Mead costuma pedir mais passos).
    default_maxit <- if (opt_method == "Nelder-Mead") 2500L else 750L
    # Monta a lista de configuracoes padrao do stats::optim.
    defaults <- list(maxit = default_maxit, trace = 0L, REPORT = 10L)
    # Mescla as configuracoes personalizadas do usuario.
    settings <- utils::modifyList(defaults, control)
    # Ativa ou desativa a saida nativa do optim conforme o modo 'trace'.
    settings$trace <- if (use_native) max(1L, as.integer(settings$trace)) else 0L
    # Nelder-Mead nao utiliza gradiente; BFGS usa se houver gradiente disponivel.
    gr_arg <- if (opt_method %in% c("BFGS", "CG")) gradient else NULL
    # Executa a minimizacao via stats::optim().
    raw <- stats::optim(
      par     = start,
      fn      = fn_to_run,
      gr      = gr_arg,
      method  = opt_method,
      control = settings
    )
    # Padroniza os campos de saida do stats::optim.
    out <- list(
      # Vetor de parametros otimo encontrado.
      par         = raw$par,
      # Valor minimo da log-verossimilhanca negativa.
      value       = raw$value,
      # Codigo de convergencia (0 indica convergencia bem-sucedida).
      code        = as.integer(raw$convergence),
      # Mensagem textual retornada pelo algoritmo (ou vazia se NULL).
      message     = if (is.null(raw$message)) "" else as.character(raw$message),
      # O stats::optim nao reporta contagem separada de iteracoes.
      iterations  = NA_integer_,
      # Contagem de avaliacoes da funcao (e gradiente, quando aplicavel).
      evaluations = raw$counts
    )
  }

  # Se o modo compacto estava ativo, garante a exibicao da avaliacao final.
  if (use_compact) {
    # Imprime a linha final da tabela caso ainda nao tenha sido mostrada.
    tracker$finish(out$value)
  }

  # Quando o trace nao esta desativado, imprime uma linha de resumo da etapa.
  if (!identical(trace, "none")) {
    # Traduz o codigo de convergencia para um rotulo legivel.
    status_txt <- if (out$code == 0L) "completed" else paste0("code ", out$code)
    # Inclui a contagem de iteracoes quando o otimizador a fornece.
    iter_txt <- if (!is.na(out$iterations)) paste0(" | iterations = ", out$iterations) else ""
    # Inclui a mensagem detalhada em caso de erro ou no modo trace = "full".
    detail_txt <- if (nzchar(out$message) && (out$code != 0L || use_native)) {
      # Formata a mensagem auxiliar precedida de separador.
      paste0(" | ", out$message)
    } else {
      # Nao polui o resumo quando convergiu normalmente no modo compacto.
      ""
    }
    # Define o prefixo adequado (recuado na tabela compacta ou rotulado na etapa).
    prefix <- if (use_compact) "  Result: " else paste0(stage, ": ")
    # Exibe o resumo final desta etapa de otimizacao.
    message(prefix, status_txt, iter_txt, " | -objective = ", sprintf("%.6f", -out$value), detail_txt)
  }

  # Retorna a lista padronizada com o resultado da otimizacao.
  # Identifica o algoritmo efetivamente executado.
  out$method <- if (optimizer == "nlminb") "nlminb" else opt_method
  out
}
