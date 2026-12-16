# ==============================================================================
# ARQUIVO: R/custom_family.R
# OBJETIVO: Fornecer uma interface simples, isolada e sem exigencia de derivadas
#           analiticas — garma_family() — para que o usuario ou desenvolvedor
#           adicione novas distribuicoes ao pacote sem alterar o nucleo.
# ==============================================================================

# ------------------------------------------------------------------------------
# Funcao auxiliar: interpreta uma ligacao informada por nome ("logit", "log")
# ou como lista personalizada contendo as funcoes 'linkfun' e 'linkinv'.
# ------------------------------------------------------------------------------
parse_link <- function(link) {
  # Se a ligacao foi informada como texto (ex.: "logit", "log", "probit")...
  if (is.character(link) && length(link) == 1L && !is.na(link)) {
    # Usa a fabrica padrao do pacote stats para obter linkfun e linkinv.
    obj <- stats::make.link(link)
    # Retorna uma lista padronizada com nome, funcao direta e funcao inversa.
    return(list(name = link, linkfun = obj$linkfun, linkinv = obj$linkinv))
  }
  # Se o usuario forneceu uma ligacao propria com linkfun e linkinv...
  if (is.list(link) && is.function(link$linkfun) && is.function(link$linkinv)) {
    # Usa o nome informado pelo usuario ou o rotulo generico "custom".
    nm <- if (is.character(link$name) && length(link$name) == 1L) link$name else "custom"
    # Retorna a ligacao propria no mesmo formato padronizado.
    return(list(name = nm, linkfun = link$linkfun, linkinv = link$linkinv))
  }
  # Interrompe com mensagem clara se o formato da ligacao for invalido.
  stop("A ligacao deve ser um nome valido (ex.: 'logit', 'log') ou uma lista com 'linkfun' e 'linkinv'.")
}

# ------------------------------------------------------------------------------
# Funcao auxiliar: gera um validador padrao de dominio a partir do nome do link.
# ------------------------------------------------------------------------------
default_param_validator <- function(link_name) {
  # Ligacoes 'log' e 'sqrt' correspondem a parametros estritamente positivos.
  if (link_name %in% c("log", "sqrt")) {
    # Retorna funcao que verifica finitude e positividade (> 0).
    return(function(x) all(is.finite(x) & x > 0))
  }
  # Ligacoes unitarias correspondem a parametros no intervalo aberto (0, 1).
  if (link_name %in% c("logit", "probit", "cloglog", "cauchit")) {
    # Retorna funcao que verifica finitude e pertencimento a (0, 1).
    return(function(x) all(is.finite(x) & x > 0 & x < 1))
  }
  # Para demais ligacoes (como 'identity'), exige apenas valores finitos.
  function(x) all(is.finite(x))
}

# ------------------------------------------------------------------------------
# Funcao exportada: construtor amigavel de distribuicoes proprias no garmaflex.
#
# O usuario precisa fornecer apenas:
#   - d: densidade com argumento 'log = FALSE' (sem precisar programar derivadas);
#   - p: funcao de distribuicao acumulada;
#   - r: gerador aleatorio;
#   - mu_link, extra_links e y_valid para definir ligacoes e suporte.
# ------------------------------------------------------------------------------
garma_family <- function(name,
                         type = c("Continuous", "Discrete", "Mixed"),
                         d,
                         p,
                         r,
                         q = NULL,
                         p_left = NULL,
                         mu_link = "identity",
                         extra_links = list(),
                         mu_valid = NULL,
                         extra_valid = list(),
                         y_valid = NULL,
                         defaults = list(),
                         lag_transform = NULL,
                         median = NULL,
                         mean_finite = NULL,
                         score = NULL) {
  # Valida que 'name' e um texto unico e nao vazio identificando a familia.
  if (!is.character(name) || length(name) != 1L || !nzchar(name)) {
    # Interrompe se o nome nao for valido.
    stop("name deve ser uma string nao vazia identificando a familia.")
  }
  # Valida o tipo da distribuicao entre as tres categorias suportadas.
  type <- match.arg(type)
  # Garante que densidade (d), acumulada (p) e gerador (r) sao funcoes.
  if (!is.function(d) || !is.function(p) || !is.function(r)) {
    # Interrompe se alguma funcao obrigatoria nao foi fornecida.
    stop("Forneca funcoes validas para d (densidade), p (acumulada) e r (geracao).")
  }
  # Se a funcao quantilica q (opcional, usada em centis) foi fornecida, valida.
  if (!is.null(q) && !is.function(q)) {
    # Interrompe caso q nao seja uma funcao.
    stop("q, quando fornecido, deve ser uma funcao quantilica.")
  }
  # Se p_left (opcional, usada em familias mistas) foi fornecido, valida.
  if (!is.null(p_left) && !is.function(p_left)) {
    # Interrompe caso p_left nao seja uma funcao.
    stop("p_left, quando fornecido, deve ser uma funcao.")
  }
  # Se score (opcional, gancho futuro para gradiente analitico) foi fornecido, valida.
  if (!is.null(score) && !is.function(score)) {
    # Interrompe caso score nao seja uma funcao.
    stop("score, quando fornecido, deve ser uma funcao.")
  }
  # Se lag_transform (opcional) foi fornecida, garante que e uma funcao.
  if (!is.null(lag_transform) && !is.function(lag_transform)) {
    # Interrompe caso lag_transform nao seja uma funcao.
    stop("lag_transform, quando fornecido, deve ser uma funcao.")
  }
  # Se median (opcional) foi fornecida, garante que e uma funcao.
  if (!is.null(median) && !is.function(median)) {
    # Interrompe caso median nao seja uma funcao.
    stop("median, quando fornecido, deve ser uma funcao.")
  }
  # Se mean_finite (opcional) foi fornecida, garante que e uma funcao.
  if (!is.null(mean_finite) && !is.function(mean_finite)) {
    # Interrompe caso mean_finite nao seja uma funcao.
    stop("mean_finite, quando fornecido, deve ser uma funcao.")
  }
  # Valida que extra_links e uma lista vazia ou nomeada pelos parametros auxiliares.
  if (!is.list(extra_links) || (length(extra_links) > 0L && is.null(names(extra_links)))) {
    # Interrompe se houver parametros auxiliares sem nome.
    stop("extra_links deve ser uma lista nomeada (ex.: list(phi = 'log')).")
  }
  # Valida que extra_valid e uma lista (vazia ou nomeada).
  if (!is.list(extra_valid)) {
    # Interrompe se extra_valid nao for uma lista.
    stop("extra_valid deve ser uma lista nomeada de funcoes de validacao.")
  }
  # Valida que defaults e uma lista (vazia ou nomeada com chutes iniciais).
  if (!is.list(defaults)) {
    # Interrompe se defaults nao for uma lista.
    stop("defaults deve ser uma lista nomeada com valores iniciais na escala natural.")
  }
  # Impede que 'mu' seja declarado tambem dentro de extra_links.
  if ("mu" %in% names(extra_links)) {
    # Orienta o usuario a configurar a ligacao de mu em mu_link.
    stop("Use mu_link para a ligacao de mu, nao extra_links.")
  }
  # Interpreta a ligacao escolhida para o parametro dinamico mu.
  mu_lk <- parse_link(mu_link)
  # Se o usuario nao informou validador para mu, escolhe o padrao pela ligacao.
  if (is.null(mu_valid)) {
    # Gera automaticamente o validador de dominio para mu.
    mu_valid <- default_param_validator(mu_lk$name)
  }
  # Garante que mu_valid e uma funcao.
  if (!is.function(mu_valid)) {
    # Interrompe se o usuario passou um mu_valid invalido.
    stop("mu_valid deve ser uma funcao.")
  }
  # Se o usuario nao informou validador para a resposta y, cria um padrao seguro.
  if (is.null(y_valid)) {
    # Para distribuicoes discretas, exige inteiros >= 0; demais, finitos.
    y_valid <- if (type == "Discrete") {
      # Validador padrao para contagens em {0, 1, 2, ...}.
      function(y) all(is.finite(y) & y >= 0 & y == floor(y))
    } else {
      # Validador padrao para variaveis continuas ou mistas.
      function(y) all(is.finite(y))
    }
  }
  # Garante que y_valid e uma funcao.
  if (!is.function(y_valid)) {
    # Interrompe se o usuario passou um y_valid invalido.
    stop("y_valid deve ser uma funcao.")
  }

  # Inicializa a lista de parametros estimaveis com mu (sempre obrigatorio).
  params_list <- list(mu = TRUE)
  # Monta a estrutura compativel com objetos gamlss.family e metadados garmaflex.
  fam <- list(
    # Vetor com o codigo identificador curto e uma descricao legivel da familia.
    family = c(name, paste("Custom GARMA family:", name)),
    # Tipo da distribuicao: "Continuous", "Discrete" ou "Mixed".
    type = type,
    # Lista nomeada indicando quais parametros serao estimados.
    parameters = params_list,
    # Nome textual da ligacao de mu.
    mu.link = mu_lk$name,
    # Funcao direta g(mu).
    mu.linkfun = mu_lk$linkfun,
    # Funcao inversa g^{-1}(eta).
    mu.linkinv = mu_lk$linkinv,
    # Funcao que valida o dominio de mu.
    mu.valid = mu_valid,
    # Funcao que valida o suporte da variavel resposta y.
    y.valid = y_valid,
    # Pacote de funcoes distribucionais anexado diretamente ao objeto da familia.
    garma_distribution = list(d = d, p = p, r = r, q = q, p_left = p_left, score = score),
    # Valores iniciais opcionais na escala natural para facilitar a inicializacao.
    garma_defaults = defaults,
    # Transformacao padrao de defasagens (opcional).
    garma_lag_transform = lag_transform,
    # Funcao opcional para extrair a mediana condicional.
    garma_median = median,
    # Funcao opcional que informa se a media condicional e finita.
    garma_mean_finite = mean_finite
  )

  # Percorre cada parametro auxiliar declarado pelo usuario (ex.: phi, sigma, nu).
  for (nm in names(extra_links)) {
    # Interpreta a ligacao escolhida para o parametro auxiliar atual.
    lk <- parse_link(extra_links[[nm]])
    # Marca o parametro auxiliar como ativo na lista de parametros da familia.
    fam$parameters[[nm]] <- TRUE
    # Registra o nome da ligacao no padrao <param>.link.
    fam[[paste0(nm, ".link")]] <- lk$name
    # Registra a funcao de ligacao direta no padrao <param>.linkfun.
    fam[[paste0(nm, ".linkfun")]] <- lk$linkfun
    # Registra a funcao de ligacao inversa no padrao <param>.linkinv.
    fam[[paste0(nm, ".linkinv")]] <- lk$linkinv
    # Usa o validador fornecido pelo usuario ou gera o padrao pela ligacao.
    val_fun <- if (is.function(extra_valid[[nm]])) {
      # Aproveita o validador especifico do usuario.
      extra_valid[[nm]]
    } else {
      # Cria o validador automatico coerente com a ligacao do parametro.
      default_param_validator(lk$name)
    }
    # Registra o validador no padrao <param>.valid.
    fam[[paste0(nm, ".valid")]] <- val_fun
  }

  # Retorna o objeto com classes S3 reconhecidas por resolve_family().
  structure(fam, class = c("garma_family", "gamlss.family", "family"))
}
