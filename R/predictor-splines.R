# R/predictor-splines.R: bases e penalidades das splines.

# Identifica chamadas de função na fórmula (não confunde uma variável chamada s).
formula_calls <- function(x, targets) {
  # Símbolos e constantes não são chamadas.
  if (!is.call(x)) return(FALSE)
  # Recupera o nome da função, inclusive quando qualificada por namespace.
  head <- x[[1L]]
  # Usa apenas a última parte da chamada qualificada.
  name <- if (is.symbol(head)) as.character(head) else if (is.call(head) && as.character(head[[1L]]) %in% c("::", ":::")) as.character(head[[3L]]) else ""
  # Inspeciona recursivamente os argumentos da chamada.
  name %in% targets || any(vapply(as.list(x)[-1L], formula_calls, logical(1L), targets = targets))
}

# ARQUIVO: spline_design.R
# Bases centradas e penalidades de mgcv, sem ajuste GAM independente.
# Cria a parte linear com model.matrix e os objetos smooth de mgcv.
garma_spline_design <- function(formula, data, knots, sp) {
  # Para splines a avaliação de linhas deve ser explícita e não ambígua.
  if (!is.data.frame(data)) stop("Smooth models require data as a data.frame.")
  # Exige s() sem namespace: interpret.gam identifica a chamada especial s.
  if (grepl("::[[:space:]]*s[[:space:]]*\\(", paste(deparse(formula), collapse = " ")))
    stop("Use s(...) in the formula, without mgcv::s(...).")
  # Nesta versão, apenas termos s() univariados são suportados.
  if (formula_calls(formula, c("te", "ti", "t2")))
    stop("Use s(); tensor-product smooths are not supported in this version.")
  # Separa componentes parametricos de especificacoes suaves.
  gf <- mgcv::interpret.gam(formula)
  # Remove a resposta para a matriz de desenho e para a previsao futura.
  tr <- stats::delete.response(stats::terms(gf$pf, data = data))
  # Usa na.fail para nao criar buracos silenciosos na serie temporal.
  mf <- stats::model.frame(tr, data = data, na.action = stats::na.fail,
                          drop.unused.levels = TRUE)
  # Guarda os termos efetivamente avaliados, inclusive predvars de splines::ns().
  tr <- attr(mf, "terms")
  # Monta a matriz do componente linear.
  X <- stats::model.matrix(tr, mf)
  # Guarda o mapeamento das colunas para os termos antes de cbind apagar os atributos.
  linear_assign <- attr(X, "assign")
  # Guarda os nomes dos termos, inclusive fatores e interacoes.
  linear_labels <- attr(tr, "term.labels")
  # Recupera um offset eventualmente declarado na formula.
  offset <- stats::model.offset(mf)
  # Garante offset nulo quando nenhum foi solicitado.
  if (is.null(offset)) offset <- rep(0, nrow(data))
  # Preserva niveis de fatores para as matrizes futuras.
  xlevels <- stats::.getXlevels(tr, mf)
  # Guarda os contrastes da matriz original.
  contrasts <- attr(X, "contrasts")
  # Inicializa a colecao de objetos smooth e suas posicoes na matriz.
  smooths <- list()
  # Inicializa a lista de penalidades (uma entrada por matriz S).
  penalties <- list()
  # Construcao separada de cada componente s().
  for (spec in gf$smooth.spec) {
    # Evita aceitar uma penalizacao local que seria sobrescrita silenciosamente.
    if (any(spec$sp >= 0, na.rm = TRUE)) stop("Set sp in garma_fit(), not inside s().")
    # Nesta etapa, um termo suave contém uma única covariável.
    if (spec$dim != 1L || !is.null(spec$id)) stop("Only univariate s() without shared id is supported.")
    # Nesta versão, by e transformações devem ser construídos explicitamente nos dados.
    if (!identical(spec$by, "NA") || !spec$term %in% names(data) || !is.numeric(data[[spec$term]])) stop("Use s() with a numeric column and no by variable.")
    # Absorve restricoes de centragem, evitando confusao com o intercepto.
    objs <- mgcv::smoothCon(spec, data = data, knots = knots, absorb.cons = TRUE)
    # Um termo smooth pode gerar mais de um objeto (por exemplo, by fator).
    for (sm in objs) {
      # A matriz de desenho do smooth ja contem as restricoes.
      B <- sm$X
      # Registra os indices que serao ocupados pelas colunas adicionais.
      ix <- ncol(X) + seq_len(ncol(B))
      # Nomes exclusivos para bases sucessivas.
      colnames(B) <- paste0(sm$label, ".", seq_len(ncol(B)))
      # Incorpora as colunas sem alterar os coeficientes parametricos.
      X <- cbind(X, B)
      # Retem o objeto capaz de reconstruir a base em newdata e a posicao de sua penalidade.
      sm_id <- length(smooths) + 1L
      # Identifica o smooth e inicializa a lista das suas penalidades.
      smooths[[sm_id]] <- list(object = sm, index = ix, penalty_index = integer())
      # Registra as penalidades apenas quando o termo nao e fixo (fx=TRUE).
      if (!isTRUE(sm$fixed)) {
        # Um smooth pode ter mais de uma matriz de penalidade.
        for (S in sm$S) {
          # Guarda a matriz e a posicao do bloco nas colunas de X.
          penalties[[length(penalties) + 1L]] <- list(S = S, index = ix)
          # Associa a penalidade a este termo para o resumo.
          smooths[[sm_id]]$penalty_index <- c(smooths[[sm_id]]$penalty_index, length(penalties))
        }
      }
    }
  }
  # Impede fórmulas que aparentam ter suavização mas não geraram uma base.
  if (!length(smooths)) stop("No supported s() terms found in the formula.")
  # Rejeita bases invalidas e discrepancias no numero de observacoes.
  if (nrow(X) != nrow(data) || length(offset) != nrow(data) ||
      any(!is.finite(X)) || any(!is.finite(offset)))
    stop("Invalid additive design/offset or missing values.")
  # A centragem nao elimina toda possivel redundancia entre termos.
  if (ncol(X) && qr(X)$rank < ncol(X))
    stop("Rank-deficient predictor: review the terms and basis dimension k.")
  # sp e fixado pelo usuario; permite um valor comum ou um por penalidade.
  if (!is.numeric(sp) || !length(sp) || any(!is.finite(sp) | sp < 0) ||
      (length(sp) != 1L && length(sp) != length(penalties)))
    stop("sp must be nonnegative, scalar or one value per penalty.")
  # Inicializa a matriz de penalizacao do conjunto de coeficientes do parametro.
  P <- matrix(0, ncol(X), ncol(X))
  # Expande o valor escalar quando existem varias penalidades.
  lambdas <- rep_len(sp, length(penalties))
  # Soma os blocos ponderados nas posicoes correspondentes.
  for (i in seq_along(penalties)) {
    # Extrai o bloco de coeficientes ao qual a penalidade se aplica.
    ix <- penalties[[i]]$index
    # Acumula a contribuicao de penalizacao efetiva.
    P[ix, ix] <- P[ix, ix, drop = FALSE] + lambdas[i] * penalties[[i]]$S
  }
  # Retorna os metadados necessarios para ajuste e previsao.
  list(X = X, offset = offset, terms = tr, xlevels = xlevels, contrasts = contrasts,
       smooths = smooths, P = P, sp = lambdas, formula = formula,
       linear_assign = linear_assign, linear_labels = linear_labels)
}

# Reconstrucao das mesmas bases nos dados futuros, sem reajustar os nos.
garma_new_spline_design <- function(design, newdata) {
  # Reaplica termos parametricos e niveis originais.
  mf <- stats::model.frame(design$terms, data = newdata,
                          na.action = stats::na.fail, xlev = design$xlevels)
  # Preserva a codificacao de fatores do treinamento.
  X <- stats::model.matrix(design$terms, mf, contrasts.arg = design$contrasts)
  # Recupera o offset previsto pela formula.
  offset <- stats::model.offset(mf)
  # Preenche ausencia de offset com zeros.
  if (is.null(offset)) offset <- rep(0, nrow(newdata))
  # Avalia todas as bases suavizadoras previamente armazenadas.
  for (sm in design$smooths) {
    # PredictMat utiliza os mesmos nos, escala e restricoes do ajuste.
    X <- cbind(X, mgcv::PredictMat(sm$object, newdata))
  }
  # Confere dimensoes e finitude antes da recursao preditiva.
  if (nrow(X) != nrow(newdata) || ncol(X) != ncol(design$X) ||
      any(!is.finite(X)) || length(offset) != nrow(newdata) || any(!is.finite(offset)))
    stop("newdata produced an incompatible basis or offset.")
  # Reutiliza os nomes originais para consistencia.
  colnames(X) <- colnames(design$X)
  # Retorna a matriz futura e seu offset.
  list(X = X, offset = offset)
}
