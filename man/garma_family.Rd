\name{garma_family}
\alias{garma_family}
\title{Construtor simplificado de famílias próprias para garma_fit()}
\usage{
garma_family(name, type = c("Continuous", "Discrete", "Mixed"),
             d, p, r, q = NULL, p_left = NULL,
             mu_link = "identity", extra_links = list(),
             mu_valid = NULL, extra_valid = list(), y_valid = NULL,
             defaults = list(), lag_transform = NULL,
             median = NULL, mean_finite = NULL, score = NULL)
}
\arguments{
  \item{name}{Nome identificador único da distribuição (texto não vazio).}
  \item{type}{Natureza do suporte: \code{"Continuous"}, \code{"Discrete"} ou
  \code{"Mixed"}.}
  \item{d}{Função de densidade ou massa \code{d(x, mu, ..., log = FALSE)}.}
  \item{p}{Função de distribuição acumulada \code{p(q, mu, ...)}.}
  \item{r}{Gerador aleatório \code{r(n, mu, ...)}.}
  \item{q}{Função quantílica opcional \code{q(p, mu, ...)}, habilitando
  \code{\link{garma_centiles}()}.}
  \item{p_left}{Função opcional \eqn{P(Y < y)} (obrigatória para famílias
  mistas próprias com átomos de probabilidade).}
  \item{mu_link}{Função de ligação para \code{mu}: nome de link padrão
  (\code{"identity"}, \code{"log"}, \code{"logit"}, \code{"probit"},
  \code{"cloglog"}, \code{"inverse"}, \code{"sqrt"}) ou lista com
  \code{linkfun} e \code{linkinv}.}
  \item{extra_links}{Lista nomeada de funções de ligação para parâmetros
  auxiliares constantes (por exemplo, \code{list(phi = "log")}).}
  \item{mu_valid}{Função validadora opcional para o domínio de \code{mu}.}
  \item{extra_valid}{Lista nomeada opcional de validadores para parâmetros
  auxiliares.}
  \item{y_valid}{Função validadora opcional do suporte da resposta.}
  \item{defaults}{Lista nomeada opcional de valores iniciais padrão na escala
  natural (por exemplo, \code{list(mu = 0.5, phi = 2)}). O ajuste pode usar
  valores padrão da assinatura de \code{d}. Para argumentos obrigatórios,
  tenta a mediana amostral para \code{mu} e candidatos válidos na escala de
  ligação quando necessário.}
  \item{lag_transform}{Função opcional de transformação das defasagens.}
  \item{median}{Função opcional \code{median(mu)} para expor a mediana
  condicional em \code{fitted(fit, type = "median")}.}
  \item{mean_finite}{Função opcional indicando se a média condicional é finita.}
  \item{score}{Opcional. Lista nomeada com as derivadas da log-densidade em
  relação aos parâmetros na escala natural, por exemplo
  \code{list(mu = function(y, mu, sigma) ...)}. Cada função recebe \code{y} e
  os parâmetros da família e devolve um valor por observação. As que não
  concordam com a derivada numérica de \code{d} são ignoradas, com aviso. Os
  parâmetros ausentes usam a derivada numérica.}
}
\description{
Permite criar facilmente uma nova família de distribuição (como Unit-Burr XII,
Unit-Weibull, Kumaraswamy ou distribuições personalizadas) compatível com
\code{\link{garma_fit}()}, sem precisar programar derivadas analíticas.
}
\value{Objeto da classe \code{c("garma_family", "gamlss.family", "family")}.}
\examples{
# Exemplo mínimo: família normal própria via garma_family()
my_no <- garma_family(
  name        = "MyNO",
  type        = "Continuous",
  d = function(x, mu, sigma, log = FALSE) stats::dnorm(x, mu, sigma, log = log),
  p = function(q, mu, sigma) stats::pnorm(q, mu, sigma),
  q = function(p, mu, sigma) stats::qnorm(p, mu, sigma),
  r = function(n, mu, sigma) stats::rnorm(n, mu, sigma),
  mu_link     = "identity",
  extra_links = list(sigma = "log")
)
set.seed(1)
dat <- data.frame(y = stats::rnorm(100))
fit <- garma_fit(y ~ 1, dat, family = my_no, ar_lags = 1, trace = FALSE)
coef(fit)
}
