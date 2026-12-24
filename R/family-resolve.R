# R/family-resolve.R: resolucao de familias, ligacoes e suportes.

# Familias do gamlss.dist sem media finita em parte do espaco parametrico.
finite_mean_rules <- list(
  TF       = function(nu) nu > 1,
  GT       = function(nu, tau) nu * tau > 1,
  PARETO2  = function(sigma) sigma < 1,
  PARETO2o = function(sigma) sigma > 1,
  IGAMMA   = function(sigma) sigma < 1,
  GB2      = function(sigma, tau) sigma * tau > 1
)

# ------------------------------------------------------------------------------
# Funcao interna: resolve e padroniza ligacoes, validadores, funcoes d/p/r/q,
# limite a esquerda p_left e transformacao de defasagens lag_transform.
# ------------------------------------------------------------------------------
resolve_family <- function(family, distribution = list(), lag_transform = NULL, zero = 0.1) {
  # Se a familia foi informada por nome (ex.: "BE", "PO"), busca no gamlss.dist.
  if (is.character(family) && length(family) == 1L && !is.na(family)) {
    # Recupera o construtor exportado pelo pacote gamlss.dist.
    family <- getExportedValue(asNamespace("gamlss.dist"), family)
  }
  # Guarda o ambiente onde o construtor foi definido (para localizar d/p/r/q).
  source_env <- if (is.function(family)) environment(family) else NULL
  # Se a familia e uma funcao construtora (ex.: BE ou PO), instancia o objeto.
  if (is.function(family)) {
    # Chama o construtor com seus argumentos padrao.
    family <- family()
  }
  # Adapta objetos da interface gamlss2 sem substituir a parametrização.
  if (inherits(family, "gamlss2.family")) family <- as_garma_family(family)
  # Garante que o objeto segue o contrato gamlss.family (inclui garma_family).
  if (!inherits(family, "gamlss.family")) {
    # Interrompe com orientacao clara sobre os tipos aceitos.
    stop("family must be a gamlss.dist name/constructor, a gamlss2.family object, or a garma_family() object.")
  }
  # Extrai o codigo curto identificador da familia (ex.: "BE", "PO", "KUM_Q").
  id <- family$family[[1L]]
  # Extrai o vetor com os nomes de todos os parametros declarados pela familia.
  pars <- names(family$parameters)
  # Garante que a familia declara o parametro dinamico principal 'mu'.
  if (!"mu" %in% pars) {
    # Interrompe caso a familia nao tenha parametro 'mu'.
    stop("The family must declare the dynamic parameter 'mu'.")
  }
  # Define os nomes permitidos dentro da lista opcional 'distribution'.
  allowed_dist <- c("d", "p", "r", "q", "p_left", "score")
  # Valida a lista opcional 'distribution' usada para fornecer ou sobrescrever funcoes.
  if (!is.list(distribution) ||
      (length(distribution) > 0L && is.null(names(distribution))) ||
      any(!names(distribution) %in% allowed_dist)) {
    # Interrompe se houver elementos sem nome ou nomes desconhecidos.
    stop("distribution must be a named list using only d, p, r, q, p_left or score.")
  }

  # Funcao auxiliar interna para localizar cada funcao (d, p, r ou q).
  get_dist_fun <- function(prefix, required = TRUE) {
    # 1a prioridade: funcao passada explicitamente no argumento distribution.
    fun <- distribution[[prefix]]
    # 2a prioridade: funcao embutida no objeto da familia (garma_family / DLS).
    if (is.null(fun) && is.list(family$garma_distribution)) {
      # Recupera a funcao armazenada dentro da familia.
      fun <- family$garma_distribution[[prefix]]
    }
    # 3a prioridade: procura no ambiente do construtor ou no namespace gamlss.dist.
    if (is.null(fun)) {
      # Monta o nome padrao do R, como "dBE", "pPO", "rGA", "qNBI".
      fun_name <- paste0(prefix, id)
      # Tenta localizar no ambiente onde o construtor da familia foi definido.
      if (!is.null(source_env)) {
        # Busca somente uma funcao com esse nome no ambiente de origem.
        fun <- get0(fun_name, envir = source_env, mode = "function", inherits = FALSE)
      }
      # Se nao encontrou, tenta localizar nos exports oficiais do gamlss.dist.
      if (is.null(fun) && fun_name %in% getNamespaceExports("gamlss.dist")) {
        # Extrai a funcao diretamente do namespace do gamlss.dist.
        fun <- getExportedValue("gamlss.dist", fun_name)
      }
    }
    # Se a funcao e obrigatoria e nao foi localizada, interrompe com erro claro.
    if (required && !is.function(fun)) {
      # Indica exatamente qual funcao faltou fornecer para a familia escolhida.
      stop("Could not locate function '", prefix, "' for family ", id,
           ". Provide it in distribution$", prefix, " or via garma_family().")
    }
    # Se for opcional e ausente, retorna NULL; caso contrario, retorna a funcao.
    if (is.function(fun)) fun else NULL
  }

  # Resolve as funcoes obrigatorias: densidade (d), acumulada (p) e gerador (r).
  d <- get_dist_fun("d", required = TRUE)
  # Resolve a funcao de distribuicao acumulada.
  p <- get_dist_fun("p", required = TRUE)
  # Resolve a funcao de geracao de numeros aleatorios.
  r <- get_dist_fun("r", required = TRUE)
  # Resolve a funcao quantilica (opcional; utilizada em curvas de centis).
  q <- get_dist_fun("q", required = FALSE)

  # Recupera a funcao opcional de escore analitico (se fornecida em distribution ou familia).
  score_fun <- distribution$score
  # Se nao veio em distribution, verifica se a familia embute um escore analitico.
  if (is.null(score_fun) && is.list(family$garma_distribution)) {
    # Recupera o gancho opcional de escore da familia.
    score_fun <- family$garma_distribution$score
  }
  validate_score(score_fun, pars)

  # Verifica se a densidade d declara todos os parametros da familia e o argumento 'log'.
  if (!all(pars %in% names(formals(d))) || !"log" %in% names(formals(d))) {
    # Interrompe caso a assinatura da funcao d seja incompativel.
    stop("d must accept all family parameters (",
         paste(pars, collapse = ", "), ") and argument 'log'.")
  }
  # Verifica se alguma funcao exige denominador binomial (bd), ainda fora do escopo.
  has_bd <- any(vapply(list(d, p, r), function(f) "bd" %in% names(formals(f)), logical(1L)))
  # Se exigir denominador binomial, informa claramente ao usuario.
  if (has_bd) {
    # Interrompe explicando a limitacao atual para familias com bd.
    stop("Families with a binomial denominator (bd) are not supported in this version.")
  }

  # Coleta a lista de funcoes de ligacao direta para cada parametro da familia.
  links <- stats::setNames(lapply(paste0(pars, ".linkfun"), function(nm) family[[nm]]), pars)
  # Coleta a lista de funcoes de ligacao inversa para cada parametro da familia.
  inverses <- stats::setNames(lapply(paste0(pars, ".linkinv"), function(nm) family[[nm]]), pars)
  # Coleta a lista de funcoes de validacao de dominio para cada parametro.
  valid <- stats::setNames(lapply(paste0(pars, ".valid"), function(nm) family[[nm]]), pars)
  # Garante que todos os parametros possuem linkfun, linkinv e valid validos.
  if (!all(vapply(c(links, inverses, valid), is.function, logical(1L)))) {
    # Interrompe caso falte alguma ligacao ou validador.
    stop("All family parameters must provide linkfun, linkinv and valid.")
  }
  # Garante que a familia fornece o validador do suporte da resposta y.
  if (!is.function(family$y.valid)) {
    # Interrompe se y.valid nao estiver definido.
    stop("The family must provide y.valid to validate the response support.")
  }

  # Identifica se a familia e discreta (contagens) ou mista (com atomos pontuais).
  is_discrete <- identical(family$type, "Discrete")
  # Identifica se a familia e mista (ex.: BEINF, BEZI, ZAGA).
  is_mixed <- identical(family$type, "Mixed")

  # Tenta obter o limite estrito a esquerda P(Y < y) da lista distribution.
  p_left <- distribution$p_left
  # Se nao veio em distribution, verifica se a familia ja embute p_left.
  if (is.null(p_left) && is.list(family$garma_distribution)) {
    # Recupera p_left diretamente da familia.
    p_left <- family$garma_distribution$p_left
  }
  # Se p_left foi fornecido explicitamente, valida que e uma funcao.
  if (!is.null(p_left) && !is.function(p_left)) {
    # Interrompe se p_left nao for uma funcao.
    stop("distribution$p_left must be a function.")
  }
  # Se p_left ainda e nulo, constroi automaticamente conforme o tipo da distribuicao.
  if (is.null(p_left)) {
    # Caso 1: distribuicao continua => P(Y < y) coincide com P(Y <= y).
    if (identical(family$type, "Continuous")) {
      # Usa a propria acumulada como limite a esquerda.
      p_left <- p
    # Caso 2: distribuicao discreta => P(Y < y) = max(0, P(Y <= y) - P(Y = y)).
    } else if (is_discrete) {
      # Evita chamar p(y - 1) em y = 0, corrigindo o erro das funcoes pPO/pNBI etc.
      p_left <- function(y, ...) {
        # Avalia a acumulada fechada P(Y <= y).
        right <- p(y, ...)
        # Avalia a probabilidade pontual P(Y = y) na escala original.
        mass <- d(y, ..., log = FALSE)
        # Subtrai a massa pontual com protecao numerica para nao ficar < 0.
        pmax(0, right - mass)
      }
    # Caso 3: distribuicoes mistas conhecidas do gamlss.dist com atomos nos extremos.
    } else if (is_mixed) {
      # Mapa dos pontos de massa (atomos) das familias mistas nativas do gamlss.dist.
      known_atoms <- list(
        BEINF  = c(0, 1),
        BEINF0 = 0,
        BEINF1 = 1,
        BEZI   = 0,
        BEOI   = 1,
        ZAGA   = 0,
        ZAIG   = 0
      )
      # Verifica se a familia e nativa do gamlss.dist sem sobrescrita externa de d ou p.
      is_native_mixed <- !any(c("d", "p") %in% names(distribution)) &&
        id %in% names(known_atoms) &&
        identical(environment(d), asNamespace("gamlss.dist"))
      # Se for nativa, cria p_left subtraindo a massa pontual apenas nos atomos.
      if (is_native_mixed) {
        # Recupera os atomos desta familia especifica.
        atoms <- known_atoms[[id]]
        # Constroi a funcao de probabilidade estrita P(Y < y).
        p_left <- function(y, ...) {
          # Avalia a acumulada P(Y <= y) em todas as observacoes.
          right <- p(y, ...)
          # Identifica quais observacoes ocorreram exatamente em algum atomo.
          at_atom <- y %in% atoms
          # Se houver observacoes nos atomos, subtrai suas respectivas massas.
          if (any(at_atom)) {
            # Recicla todos os parametros para o tamanho de y e filtra nos atomos.
            args <- lapply(list(...), function(v) rep_len(v, length(y))[at_atom])
            # Avalia a massa pontual nos atomos via d(..., log = FALSE).
            mass <- do.call(d, c(list(y[at_atom]), args, list(log = FALSE)))
            # Atualiza o limite a esquerda somente nos atomos, sem ficar negativo.
            right[at_atom] <- pmax(0, right[at_atom] - mass)
          }
          # Retorna o vetor completo de probabilidades P(Y < y).
          right
        }
      }
    }
  }

  # Define a transformacao de defasagens g(y*) segundo Benjamin et al. (2003).
  if (is.null(lag_transform)) {
    # Se a familia ja declarou uma transformacao propria, utiliza-a.
    if (is.function(family$garma_lag_transform)) {
      # Reutiliza a transformacao embutida na familia.
      lag_transform <- family$garma_lag_transform
    # Para familias discretas ou mistas com ligacao log, usa y* = max(y, zero).
    } else if ((is_discrete || is_mixed) && identical(family$mu.link, "log")) {
      # Protege zeros apenas dentro das defasagens, sem alterar y na verossimilhanca.
      lag_transform <- function(y) links$mu(pmax(y, zero))
    # Para familias mistas no intervalo [0, 1] (ex.: BEINF), protege 0 e 1.
    } else if (is_mixed && family$mu.link %in% c("logit", "probit", "cloglog", "cauchit")) {
      # Garante corte seguro c <= 0.49 para manter c < 1 - c.
      c_cut <- min(zero, 0.49)
      # Protege os extremos 0 e 1 apenas no calculo das defasagens.
      lag_transform <- function(y) links$mu(pmin(pmax(y, c_cut), 1 - c_cut))
    # Para familias continuas (Beta em (0, 1), Gamma > 0, Normal etc.), usa g(y) puro.
    } else {
      # Nenhuma truncagem artificial e aplicada a dados ja interiores ao dominio.
      lag_transform <- links$mu
    }
  }
  # Garante que a transformacao final e uma funcao valida.
  if (!is.function(lag_transform)) {
    # Interrompe se lag_transform nao for uma funcao.
    stop("lag_transform must be a function.")
  }

  # Retorna o objeto interno padronizado utilizado pelos demais modulos do pacote.
  list(
    # Nome identificador curto da familia.
    id = id,
    # Tipo: "Continuous", "Discrete" ou "Mixed".
    type = family$type,
    # Indicador logico para distribuicoes discretas.
    discrete = is_discrete,
    # Nomes dos parametros estimaveis da familia (com 'mu' sempre incluido).
    pars = pars,
    # Nome textual da ligacao de mu.
    mu_link = family$mu.link,
    # Funcoes de densidade, acumulada, geracao, quantilica, limite a esquerda e escore.
    d = d,
    p = p,
    r = r,
    q = q,
    p_left = p_left,
    score = score_fun,
    # Listas de ligacoes diretas, inversas e validadores de dominio por parametro.
    links = links,
    inv = inverses,
    valid = valid,
    # Funcao que valida o suporte da variavel resposta y.
    y_valid = family$y.valid,
    # Funcao de transformacao g(y*) utilizada nas defasagens AR e MA.
    transform = lag_transform,
    # Chutes iniciais opcionais na escala natural fornecidos por garma_family().
    defaults = if (is.list(family$garma_defaults)) family$garma_defaults else list(),
    # Metadados opcionais (mediana condicional e finitude da media).
    median = family$garma_median,
    mean_finite = if (is.function(family$garma_mean_finite)) {
      family$garma_mean_finite
    } else if (is.null(family$garma_distribution) && is.null(distribution$d)) {
      finite_mean_rules[[id]]
    }
  )
}

# ------------------------------------------------------------------------------
# Funcoes auxiliares de validacao de resposta, parametro e transformacao segura.
# ------------------------------------------------------------------------------
valid_response <- function(y, family) {
  # Verifica se y e numerico, nao vazio, vetor unidimensional e todo finito.
  ok_base <- is.numeric(y) && length(y) > 0L && is.null(dim(y)) && all(is.finite(y))
  # Para familias discretas, exige tambem que todos os valores sejam inteiros.
  ok_int <- !family$discrete || all(y == floor(y))
  # Combina as checagens estruturais com o validador especifico da familia.
  ok_base && ok_int && isTRUE(family$y_valid(y))
}

valid_parameter <- function(x, validator) {
  # Exige que todos os valores do parametro sejam finitos e aprovados pelo validador.
  all(is.finite(x)) && isTRUE(validator(x))
}

transform_response <- function(y, family) {
  # Avalia g(y*) dentro de tryCatch para evitar erros abruptos fora do dominio.
  tryCatch(suppressWarnings(family$transform(y)), error = function(e) NA_real_)
}
