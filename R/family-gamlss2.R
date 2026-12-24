# R/family-gamlss2.R: adaptador de familias gamlss2.

# ARQUIVO: gamlss2_family.R
# Adaptador explícito do contrato pdf/cdf/random/quantile de gamlss2.
# Não emprega o algoritmo de ajuste de gamlss2 nem modifica suas densidades.

# Converte um objeto gamlss2.family em garma_family, com validação de metadados.
as_garma_family <- function(family, type = NULL, defaults = list(),
                            validators = list(), y_valid = NULL,
                            lag_transform = NULL, p_left = NULL) {
  # Aceita construtores além de objetos já resolvidos.
  if (is.function(family)) family <- family()
  # Objetos GAMLSS já seguem o contrato nativo.
  if (inherits(family, "gamlss.family")) return(family)
  # Não tenta interpretar famílias arbitrárias com estrutura desconhecida.
  if (!inherits(family, "gamlss2.family")) stop("Expected a gamlss.family or gamlss2.family object.")
  # Confere a existência de um parâmetro principal mu e de nomes exclusivos.
  pars <- family$names
  # As recursões desta versão são definidas para mu.
  if (!is.character(pars) || !"mu" %in% pars || anyDuplicated(pars)) stop("The family must declare unique parameter names including mu.")
  # Os nomes são usados para construir a assinatura das funções de distribuição.
  if (any(pars %in% c("x", "q", "p", "y", "n", "log", "log.p", "lower.tail", "..."))) stop("Reserved parameter name in gamlss2 family.")
  # Recupera o tipo fornecido pela família, sem assumir continuidade.
  if (is.null(type)) type <- family$type
  # Exige tipo conhecido para o PIT e os resíduos aleatorizados.
  if (length(type) != 1L || !tolower(type) %in% c("continuous", "discrete", "mixed")) stop("Supply type: Continuous, Discrete or Mixed.")
  # Ajusta a capitalização ao contrato de garma_family.
  type <- c(continuous = "Continuous", discrete = "Discrete", mixed = "Mixed")[[tolower(type)]]
  # A densidade, CDF e simulador são necessários a toda a infraestrutura.
  if (!all(vapply(family[c("pdf", "cdf", "random")], is.function, logical(1L)))) stop("The gamlss2 family must provide pdf, cdf and random.")
  # Aceita objetos de ligação ou os nomes das ligações clássicas.
  links <- as.list(family$links)[pars]
  # Evita inferir ligações ausentes ou não documentadas.
  if (any(vapply(links, is.null, logical(1L)))) stop("All distribution parameters need named links.")
  # Valida as ligações; ligações especiais podem ser fornecidas como objetos link-glm.
  links <- lapply(links, parse_link)
  # Retém o validador de resposta original, se disponível.
  if (is.null(y_valid)) y_valid <- family$valid_response
  # Compatibilidade com versões anteriores do contrato.
  if (is.null(y_valid)) y_valid <- family$valid.response
  # Para distribuições mistas, requer o limite estrito explícito.
  if (type == "Mixed" && !is.function(p_left)) stop("Supply p_left(y, ...) for a mixed gamlss2 family.")
  # Constrói funções com argumentos distribucionais explícitos, sem geração textual.
  wrap <- function(kind) {
    # Cria assinatura a partir do primeiro argumento convencional.
    first <- switch(kind, pdf = "x", cdf = "q", random = "n", quantile = "p")
    # Define argumentos obrigatórios de parâmetros naturais.
    required <- rep(list(quote(expr = )), length(pars) + 1L)
    # Nomeia sem alterar a ordem original da família.
    names(required) <- c(first, pars)
    # A densidade aceita o argumento log requerido pelo ajuste.
    if (kind == "pdf") required$log <- FALSE
    # A função é executada no ambiente que retém os objetos da família.
    fn <- function() {
      # Recupera os parâmetros efetivamente recebidos nesta chamada.
      par <- mget(pars, envir = environment(), inherits = FALSE)
      # Recupera o argumento de observação, probabilidade ou tamanho amostral.
      value <- get(first, envir = environment(), inherits = FALSE)
      # As funções vetorizadas de gamlss2 frequentemente esperam um parâmetro por linha.
      size <- if (kind == "random") value else max(length(value), lengths(par))
      # Replica somente parâmetros escalares; rejeita comprimentos incompatíveis.
      if (any(!lengths(par) %in% c(1L, size))) stop("Incompatible parameter lengths.")
      # Harmoniza a dimensão sem reciclagem parcial.
      par <- lapply(par, rep_len, length.out = size)
      # Chama o callback original com argumentos nomeados.
      switch(kind,
             pdf = family$pdf(par = par, y = rep_len(value, size), log = log),
             cdf = family$cdf(par = par, y = rep_len(value, size)),
             random = family$random(par = par, n = value),
             quantile = family$quantile(par = par, p = rep_len(value, size)))
    }
    # Instala a assinatura auditável sem eval(parse()).
    formals(fn) <- as.pairlist(required)
    # Devolve a função adaptada.
    fn
  }
  # Mantém os validadores informados pelo usuário e não supõe restrições conjuntas.
  garma_family(name = family$family[1L], type = type,
               d = wrap("pdf"), p = wrap("cdf"), r = wrap("random"),
               q = if (is.function(family$quantile)) wrap("quantile") else NULL,
               p_left = p_left, mu_link = links$mu,
               extra_links = links[setdiff(pars, "mu")],
               mu_valid = validators$mu, extra_valid = validators,
               y_valid = y_valid, defaults = defaults,
               lag_transform = lag_transform)
}
