# garmaflex 0.3.2 | Previsao fora da amostra com origem fixa
# Para instalar, execute antes em uma sessao nova do R:
# install.packages("garmaflex_0.3.2.tar.gz", repos = NULL, type = "source")
# A dependencia gamlss.dist deve estar instalada.
library(garmaflex)
stopifnot(packageVersion("garmaflex") >= "0.3.2")

# 1. Funcao reutilizavel nos ajustes do artigo.
# Forneca somente as covariaveis e offsets conhecidos na origem.
# Mantenha o mesmo conjunto de treino e a mesma inicializacao MA para
# comparar os metodos. Nao incorpore observacoes do teste na recursao.
comparar_previsoes <- function(ajuste, h = 10L, newdata = NULL,
                               nsim = 100L, seed = 2026L) {
  # O plug-in calcula mu sem consumir numeros aleatorios. Nos modelos
  # quantilicos, mu representa o quantil especificado na parametrizacao.
  plug <- predict(ajuste, newdata = newdata, h = h, method = "plugin")

  # O outro estimador resume a distribuicao de Y em cada horizonte.
  # O intervalo central de 95% e calculado com as mesmas trajetorias.
  sim <- predict(ajuste, newdata = newdata, h = h, method = "simulation",
                 point = "median", nsim = nsim, seed = seed, level = 0.95)
  stopifnot(identical(plug$h, sim$h))
  data.frame(h = plug$h, mu_plugin = plug$mu, mediana_simulada = sim$median,
             inferior = sim$lower, superior = sim$upper)
}

# Exemplo com objetos ja ajustados pelo pesquisador:
# prev_uoa <- comparar_previsoes(ajuste_uoa)
# prev_kar <- comparar_previsoes(ajuste_kar, newdata = covariaveis_futuras)
# Para avaliar o erro somente depois de prever, use a resposta reservada:
# mean(abs(y_teste - prev_uoa$mu_plugin))
# mean(abs(y_teste - prev_uoa$mediana_simulada))

# 2. Teste sintetico dos limites. As series e os offsets abaixo apenas
# exercitam a aritmetica do pacote. Nao sao resultados empiricos do artigo.
validar_limites <- function(familia) {
  set.seed(40)
  treino <- data.frame(y = familia$garma_distribution$r(180, mu = 0.5),
                       deslocamento = 0)
  ajuste <- garma_fit(y ~ 1 + offset(deslocamento), treino, family = familia,
                      ar_lags = 1:2, hessian = FALSE, trace = FALSE)

  # Alterna os dois extremos no link logit sem mexer nas raizes AR.
  futuro <- data.frame(deslocamento = rep(c(28, -28), 5))
  estado <- .Random.seed
  tab <- comparar_previsoes(ajuste, newdata = futuro)
  y <- simulate(ajuste, newdata = futuro, h = 10L, nsim = 100L, seed = 2026L)

  # A mediana retornada por predict deve ser a mediana das 100 colunas.
  # A comparacao numerica detecta valores exatamente iguais a 0 ou 1
  # mesmo quando a formatacao usual do R esconde os ultimos digitos.
  stopifnot(ajuste$convergence == 0L, all(Mod(ajuste$roots$ar) > 1),
            min(tab$mu_plugin) < 1e-10, max(tab$mu_plugin) > 1 - 1e-10,
            identical(estado, .Random.seed), identical(dim(y), c(10L, 100L)),
            all(is.finite(y)), all(y > 0 & y < 1),
            isTRUE(all.equal(tab$mediana_simulada, apply(y, 1, median),
                             tolerance = 1e-14)))

  # Numero de valores no maior double abaixo de 1. Inclui tambem os
  # sorteios que ja resultaram nesse numero sem nenhuma correcao.
  data.frame(familia = familia$family[1], menor_modulo_AR = min(Mod(ajuste$roots$ar)),
             sorteios = length(y), fora_do_suporte = sum(y <= 0 | y >= 1),
             vizinho_de_1 = sum(y == 1 - .Machine$double.eps / 2))
}

# 3. Rscript validar_garmaflex.R executa o teste completo. Se usar source(),
# as funcoes ficam disponiveis sem interferir na semente do seu roteiro.
if (sys.nframe() == 0L) {
  print(R.version.string)
  print(packageVersion("garmaflex"))
  print(packageVersion("gamlss.dist"))
  familias <- list(UO_A(), KUM_Q(), UO_B(), UW_Q())
  print(do.call(rbind, lapply(familias, validar_limites)), row.names = FALSE)
}
