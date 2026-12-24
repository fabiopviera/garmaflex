\name{dist_unit}
\alias{dist_unit}
\alias{KUM_Q}
\alias{UW_Q}
\alias{UO}
\alias{UO_A}
\alias{UO_B}
\alias{dKUM_Q}
\alias{pKUM_Q}
\alias{qKUM_Q}
\alias{rKUM_Q}
\alias{dUW_Q}
\alias{pUW_Q}
\alias{qUW_Q}
\alias{rUW_Q}
\alias{dUO_A}
\alias{pUO_A}
\alias{qUO_A}
\alias{rUO_A}
\alias{dUO_B}
\alias{pUO_B}
\alias{qUO_B}
\alias{rUO_B}

\title{Famílias distribucionais no intervalo unitário}

\usage{
KUM_Q(mu_link = "logit", tau = 0.5)

UW_Q(mu_link = "logit", tau = 0.5)

UO(param = c("A", "B"), mu_link = "logit")

UO_A(mu_link = "logit")

UO_B(mu_link = "logit")

dKUM_Q(x, mu = 0.5, phi = 2, tau = 0.5, log = FALSE)

pKUM_Q(q, mu = 0.5, phi = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

qKUM_Q(p, mu = 0.5, phi = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

rKUM_Q(n, mu = 0.5, phi = 2, tau = 0.5)

dUW_Q(x, mu = 0.5, s = 2, tau = 0.5, log = FALSE)

pUW_Q(q, mu = 0.5, s = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

qUW_Q(p, mu = 0.5, s = 2, tau = 0.5,
  lower.tail = TRUE, log.p = FALSE)

rUW_Q(n, mu = 0.5, s = 2, tau = 0.5)

dUO_A(x, mu = 0.5, beta = 2, log = FALSE)

pUO_A(q, mu = 0.5, beta = 2,
  lower.tail = TRUE, log.p = FALSE)

qUO_A(p, mu = 0.5, beta = 2,
  lower.tail = TRUE, log.p = FALSE)

rUO_A(n, mu = 0.5, beta = 2)

dUO_B(x, mu = 0.5, alpha = 2, log = FALSE)

pUO_B(q, mu = 0.5, alpha = 2,
  lower.tail = TRUE, log.p = FALSE)

qUO_B(p, mu = 0.5, alpha = 2,
  lower.tail = TRUE, log.p = FALSE)

rUO_B(n, mu = 0.5, alpha = 2)
}

\arguments{
  \item{x}{Vetor de valores em que a densidade será avaliada.}
  \item{q}{Vetor de quantis (valores da variável aleatória) para a
    função de distribuição acumulada.}
  \item{p}{Vetor de probabilidades em \eqn{[0,1]}, ou
    log-probabilidades em \eqn{[-\infty,0]} se \code{log.p = TRUE}.}
  \item{n}{Número de observações a simular. Se \code{length(n) > 1},
    utiliza-se o comprimento de \code{n}, conforme \code{stats::runif()}.}
  \item{mu}{Vetor de medianas (Unit-Omega A/B) ou quantis de ordem
    \code{tau} (Kumaraswamy e Unit-Weibull), estritamente entre zero e um.
    O padrão é 0.5.}
  \item{phi}{Parâmetro de forma positivo e finito da Kumaraswamy
    (padrão 2). Pode ser um vetor.}
  \item{s}{Parâmetro de forma positivo e finito da Unit-Weibull
    (padrão 2). Pode ser um vetor.}
  \item{beta}{Parâmetro de forma positivo e finito da Unit-Omega A
    (padrão 2). Pode ser um vetor.}
  \item{alpha}{Parâmetro original de forma positivo e finito da Unit-Omega B
    (padrão 2). Pode ser um vetor; no modelo GARMA é estimado como constante
    por meio da ligação logarítmica.}
  \item{log}{Lógico escalar. Se verdadeiro, devolve a log-densidade.}
  \item{lower.tail}{Lógico escalar. Se verdadeiro (padrão), utiliza
    \eqn{P(Y \leq q)}; se falso, utiliza \eqn{P(Y > q)}.
    Na função quantílica indica a cauda da probabilidade informada.}
  \item{log.p}{Lógico escalar. Se verdadeiro, as funções acumuladas
    devolvem log-probabilidades e as funções quantílicas recebem
    log-probabilidades.}

  \item{mu_link}{
    Função de ligação para a mediana ou quantil condicional
    \code{mu}, pertencente ao intervalo \eqn{(0, 1)}.
    O padrão é \code{"logit"}.
  }

  \item{tau}{
    Ordem do quantil em \eqn{(0, 1)} parametrizado por
    \code{mu} nas distribuições Kumaraswamy e Unit-Weibull.
    O padrão \code{tau = 0.5} corresponde à mediana
    condicional. Para os construtores, deve ser escalar e fica fixado
    no objeto de família. Nas funções distribucionais públicas pode
    ser um vetor.
  }

  \item{param}{
    Reparametrização da distribuição Unit-Omega na mediana:
    \code{"A"}, com parâmetros \code{mu} e \code{beta},
    ou \code{"B"}, com parâmetros \code{mu} e \code{alpha}.
  }
}

\description{
Conjunto de famílias distribucionais contínuas com suporte
no intervalo aberto \eqn{(0, 1)}, destinadas à modelagem
distribucional de séries temporais por meio da função
\code{\link{garma_fit}()}.

As distribuições são parametrizadas em termos de uma medida
de centralidade ou de um quantil condicional, permitindo
associar o parâmetro \code{mu} a estruturas de regressão
paramétricas, semiparamétricas e dinâmicas.

As implementações utilizam aritmética numericamente estável,
especialmente para probabilidades e valores próximos às
fronteiras do suporte.
}

\details{

\subsection{Uso direto das distribuições}{
As funções com prefixos \code{d}, \code{p}, \code{q} e \code{r}
seguem a convenção do R: densidade, acumulada, quantil e geração
de observações independentes, respectivamente. Podem ser utilizadas
sem criar um objeto de família ou ajustar um modelo GARMA.

Os argumentos numéricos são reciclados até o maior comprimento;
se algum argumento numérico tiver comprimento zero, as funções
\code{d}, \code{p} e \code{q} devolvem um vetor vazio.
Na geração aleatória, o tamanho do resultado é determinado por
\code{n}, com reciclagem dos parâmetros.

Parâmetros ou probabilidades fora de seus domínios produzem
\code{NaN} com aviso; \code{NA} e \code{NaN} de entrada são
propagados elemento a elemento. Por convenção, a densidade é zero
fora do suporte aberto, inclusive em zero e um. A acumulada tem
limites exatos fora do suporte. O quantil da cauda inferior
satisfaz \eqn{Q(0)=0} e \eqn{Q(1)=1}; esses valores se invertem
para a cauda superior.

As duas caudas são calculadas diretamente e admitem escala
logarítmica, evitando a perda de precisão causada por subtrair
probabilidades próximas de um. Quantis interiores que arredondam
a zero ou um são limitados ao valor representável mais próximo
no intervalo aberto; por isso, inversões em caudas extremas
podem não ser exatas em precisão dupla.
}



\subsection{Distribuição Kumaraswamy}{

A função \code{KUM_Q()} constrói a distribuição Kumaraswamy
parametrizada pelo quantil condicional de ordem \eqn{\tau}.

Sua função de distribuição acumulada é dada por

\deqn{
F(y \mid \phi, \psi)
=
1-(1-y^\phi)^\psi,
\quad 0<y<1,
}

em que \eqn{\phi>0} e \eqn{\psi>0} são parâmetros de forma.

A reparametrização quantílica é obtida por

\deqn{
\psi(\mu,\phi)
=
\frac{\log(1-\tau)}
     {\log(1-\mu^\phi)},
}

garantindo que

\deqn{
P(Y \leq \mu \mid \mathcal{F}_{t-1})=\tau.
}

Assim, os parâmetros estimados são:

\itemize{
  \item \code{mu}: quantil condicional de ordem
  \eqn{\tau}, pertencente a \eqn{(0,1)}.

  \item \code{phi}: parâmetro de forma positivo,
  com função de ligação logarítmica.
}

Para \code{tau = 0.5}, o parâmetro \code{mu} representa
a mediana condicional.

O gerador de números aleatórios possui a assinatura
\code{rKUM_Q(n, mu, phi, tau)}.
}

\subsection{Distribuição Unit-Weibull}{

A função \code{UW_Q()} constrói a distribuição Unit-Weibull
parametrizada pelo quantil condicional de ordem \eqn{\tau}.

Sua função de distribuição acumulada é dada por

\deqn{
F(y \mid a,s)
=
\exp\{-a(-\log y)^s\},
\quad 0<y<1,
}

em que \eqn{a>0} e \eqn{s>0}.

A reparametrização quantílica é definida por

\deqn{
a(\mu,s)
=
\frac{-\log(\tau)}
     {(-\log\mu)^s}.
}

Equivalentemente,

\deqn{
F(y \mid \mu,s)
=
\exp\left\{
\log(\tau)
\left(
\frac{\log y}{\log\mu}
\right)^s
\right\}.
}

Essa parametrização garante que

\deqn{
P(Y \leq \mu \mid \mathcal{F}_{t-1})=\tau.
}

Os parâmetros estimados são:

\itemize{
  \item \code{mu}: quantil condicional de ordem
  \eqn{\tau}, pertencente a \eqn{(0,1)}.

  \item \code{s}: parâmetro de forma positivo,
  com função de ligação logarítmica.
}

Para \code{tau = 0.5}, o parâmetro \code{mu} representa
a mediana condicional.

O gerador de números aleatórios possui a assinatura
\code{rUW_Q(n, mu, s, tau)}.
}

\subsection{Distribuição Unit-Omega}{

A distribuição Unit-Omega possui função de sobrevivência

\deqn{
S(y \mid \alpha,\beta)
=
\exp\{-\alpha H(y,\beta)\},
\quad 0<y<1,
}

em que

\deqn{
H(y,\beta)
=
\log\left(
\frac{1+y^\beta}{1-y^\beta}
\right)
=
2\operatorname{arctanh}(y^\beta),
}

com \eqn{\alpha>0} e \eqn{\beta>0}.

Sua função de distribuição acumulada é dada por

\deqn{
F(y \mid \alpha,\beta)
=
1-\exp\{-\alpha H(y,\beta)\}.
}

O pacote disponibiliza duas reparametrizações na mediana
condicional.
}

\subsection{Reparametrização A}{

A função \code{UO_A()}, equivalente a \code{UO("A")},
parametriza a distribuição em termos da mediana condicional
\eqn{\mu\in(0,1)} e do parâmetro de forma \eqn{\beta>0}.

O parâmetro \eqn{\alpha} é determinado por

\deqn{
\alpha(\mu,\beta)
=
\frac{\log(2)}{H(\mu,\beta)}.
}

Assim,

\deqn{
F(\mu \mid \mu,\beta)=0.5.
}

Os parâmetros estimados são:

\itemize{
  \item \code{mu}: mediana condicional.

  \item \code{beta}: parâmetro de forma positivo,
  com função de ligação logarítmica.
}

O gerador de números aleatórios possui a assinatura
\code{rUO_A(n, mu, beta)}.
}

\subsection{Reparametrização B}{

A função \code{UO_B()}, equivalente a \code{UO("B")},
parametriza a distribuição em termos da mediana condicional
\eqn{\mu\in(0,1)} e do parâmetro original de forma
\eqn{\alpha>0}, constante ao longo do tempo no modelo GARMA.

O parâmetro \eqn{\beta} é induzido pela mediana:
\deqn{
\beta(\mu,\alpha)=
\frac{\log\{\tanh[\log(2)/(2\alpha)]\}}{\log\mu}.
}

Assim, \eqn{F(\mu\mid\mu,\alpha)=0.5}.
O núcleo trabalha internamente com a coordenada equivalente
\deqn{
\lambda=-\log\{\tanh[\log(2)/(2\alpha)]\},
\qquad \beta=\frac{\lambda}{-\log\mu}.
}
Essa coordenada é apenas um recurso computacional e não pertence à
interface pública. A forma logarítmica evita formar valores de
\eqn{\lambda} muito pequenos ou muito grandes na escala natural.

Os parâmetros estimados são:
\itemize{
  \item \code{mu}: mediana condicional.
  \item \code{alpha}: parâmetro de forma positivo e constante,
  com função de ligação logarítmica.
}

A geração direta usa \code{rUO_B(n, mu, alpha)}.
No ajuste, \code{coef(fit)} e \code{vcov(fit)} mantêm a escala da
otimização, com a coordenada \code{"link:alpha"} igual a
\eqn{\log\alpha}. O \code{summary(fit)$extra_inference} fornece
a estimativa de \eqn{\alpha}, erro padrão aproximado pelo método
delta e intervalo de Wald de 95\% transformado da escala
logarítmica. Quando a covariância não está disponível, o erro padrão
e os limites também não estão disponíveis. O teste de Wald na tabela
da escala logarítmica corresponde à hipótese \eqn{\alpha=1}, não
a \eqn{\alpha=0}.

As reparametrizações A e B representam a mesma família
distribucional em um único instante. Entretanto, ao manter
\eqn{\beta} constante em A e \eqn{\alpha} constante em B e atribuir
dinâmica à mediana, podem produzir modelos condicionais distintos
ao longo do tempo.

\strong{Compatibilidade:} revisões anteriores da versão 0.3.2 usavam
\code{lambda} como terceiro argumento de \code{dUO_B()},
\code{pUO_B()}, \code{qUO_B()} e \code{rUO_B()}, e estimavam
\code{"link:lambda"}. Para reproduzir os mesmos valores distribucionais,
converta \eqn{\lambda} em
\eqn{\alpha=\log(2)/H(e^{-\lambda},1)} e informe
\code{alpha} explicitamente. Para valores antigos moderados, a conversão
em R é \code{log(2)/(2*atanh(exp(-lambda)))}. Valores iniciais do modelo
devem ser convertidos para \code{"link:alpha"}.
Objetos de ajustes ou famílias UO_B serializados em versões antigas devem
ser reajustados ou usados apenas com a versão que os criou; não reutilize
as funções ou os argumentos posicionais antigos sem conversão.
}

\subsection{Integração com o garmaflex}{

Todas as famílias fornecem:

\itemize{
  \item \code{d}: função de densidade e log-densidade.

  \item \code{p}: função de distribuição acumulada.

  \item \code{q}: função quantílica.

  \item \code{r}: gerador de números aleatórios.

  \item Funções de ligação e suas inversas.

  \item Validadores dos parâmetros e do suporte da resposta.

  \item Valores iniciais para os procedimentos de otimização.
}

As famílias integram-se diretamente às funções de estimação,
simulação, previsão e diagnóstico do pacote, incluindo:

\itemize{
  \item \code{\link{garma_fit}()}.

  \item \code{\link{garma_diagnostics}()}.

  \item \code{\link{garma_centiles}()}.

  \item \code{\link{garma_envelope}()}.

  \item \code{\link{garma_pit}()}.

  \item \code{residuals()}.

  \item \code{predict()}.

  \item \code{simulate()}.
}

A resposta deve pertencer estritamente ao intervalo
\eqn{(0,1)}. Valores exatamente iguais a zero ou um não
pertencem ao suporte dessas famílias.

Por se tratar de distribuições contínuas, os resíduos
quantílicos e de Cox-Snell são obtidos diretamente
da função de distribuição acumulada condicional.
}

}

\value{
As funções de prefixo \code{d}, \code{p} e \code{q} devolvem
vetores numéricos de densidades, probabilidades e quantis,
respectivamente. As funções \code{r} devolvem um vetor numérico
com as observações simuladas. Quando solicitado, densidades e
probabilidades são devolvidas em escala logarítmica.

Os construtores \code{KUM_Q()}, \code{UW_Q()}, \code{UO()},
\code{UO_A()} e \code{UO_B()} devolvem um
objeto de família distribucional contínua com suporte
no intervalo unitário, compatível com a função
\code{\link{garma_fit}()}.

O objeto contém as funções distribucionais, as funções
de ligação, os validadores de domínio, os parâmetros
da família e os valores iniciais para estimação.
}



\references{

Bayer, F. M., Bayer, D. M. and Pumi, G. (2017).
Kumaraswamy autoregressive moving average models for double bounded
environmental data.
\emph{Journal of Hydrology}, \bold{555}, 385--396.
\href{https://doi.org/10.1016/j.jhydrol.2017.10.006}{DOI}.

Dombi, J., Jónás, T., Tóth, Z. E. and Árva, G. (2019).
The omega probability distribution and its applications in reliability
theory.
\emph{Quality and Reliability Engineering International},
\bold{35}(2), 600--626.
\href{https://doi.org/10.1002/qre.2425}{DOI}.

Mazucheli, J., Menezes, A. F. B., Fernandes, L. B.,
de Oliveira, R. P. and Ghitany, M. E. (2020).
The unit-Weibull distribution as an alternative to the Kumaraswamy
distribution for the modeling of quantiles conditional on covariates.
\emph{Journal of Applied Statistics}, \bold{47}(6), 954--974.
\href{https://doi.org/10.1080/02664763.2019.1657813}{DOI}.

Prataviera, F. and Cordeiro, G. M. (2024).
The Unit Omega Distribution, Properties and Its Application.
\emph{American Journal of Mathematical and Management Sciences},
\bold{43}(2), 109--122.
\href{https://doi.org/10.1080/01966324.2024.2310648}{DOI}.

Pumi, G., Prass, T. S. and Taufemback, C. G. (2024).
Unit-Weibull autoregressive moving average models.
\emph{TEST}, \bold{33}(1), 204--229.
\href{https://doi.org/10.1007/s11749-023-00893-8}{DOI}.

}

\seealso{
\code{\link{garma_family}},
\code{\link{garma_fit}},
\code{\link{garma_diagnostics}},
\code{\link{garma_envelope}},
\code{\link{garma_centiles}},
\code{\link{garma_pit}}
}

\examples{
# Funcoes distribucionais independentes de um ajuste GARMA.
dUO_A(0.5, mu = 0.6, beta = 2)
pUO_A(0.6, mu = 0.6, beta = 2)
qUO_A(0.95, mu = 0.6, beta = 2)
pUO_A(0.99, mu = 0.6, beta = 2, lower.tail = FALSE, log.p = TRUE)

# Quantil parametrizado nas distribuicoes Kumaraswamy e Unit-Weibull.
qKUM_Q(0.25, mu = 0.6, phi = 2, tau = 0.25)
qUW_Q(0.25, mu = 0.6, s = 2, tau = 0.25)

# Avaliacao vetorial nas duas reparametrizacoes da Unit-Omega.
mu <- c(0.4, 0.6, 0.8)
pUO_A(mu, mu = mu, beta = 2)
pUO_B(mu, mu = mu, alpha = log(2)/(2*atanh(mu^2)))

# Geração de dados Unit-Omega na parametrização A.

set.seed(123)

dados <- data.frame(y = rUO_A(150, mu = 0.6, beta = 2.5))

# Ajuste Kumaraswamy.

fitK <- garma_fit(
  y ~ 1, dados,
  family = KUM_Q(),
  ar_lags = 1,
  condition = 5,
  trace = FALSE
)

# Ajuste Unit-Weibull.

fitW <- garma_fit(
  y ~ 1, dados,
  family = UW_Q(),
  ar_lags = 1,
  condition = 5,
  trace = FALSE
)

# Ajuste Unit-Omega A.

fitA <- garma_fit(
  y ~ 1, dados,
  family = UO_A(),
  ar_lags = 1,
  condition = 5,
  trace = FALSE
)

# Ajuste Unit-Omega B.

fitB <- garma_fit(
  y ~ 1, dados,
  family = UO_B(),
  ar_lags = 1,
  condition = 5,
  trace = FALSE
)

# Comparação dos critérios de informação.
# Os modelos utilizam o mesmo período de condicionamento.

AIC(fitK, fitW, fitA, fitB)

BIC(fitK, fitW, fitA, fitB)

# Resumo do modelo.

summary(fitA)

# Diagnóstico dos resíduos quantílicos.

garma_diagnostics(fitA, plot = FALSE)

}

\keyword{distribution}
\keyword{models}
\keyword{ts}