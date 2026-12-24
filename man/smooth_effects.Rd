\name{smooth_effects}
\alias{smooth_effects}
\alias{smooth_summary}
\alias{plot_smooth}
\alias{s}
\title{Bases de spline e efeitos suaves no preditor GARMA}
\usage{
smooth_effects(object, term = NULL, newdata = NULL, level = 0.95,
               method = c("selected", "hessian", "sandwich"))
smooth_summary(object)
plot_smooth(object, term = NULL, newdata = NULL, level = .95,
            method = c("selected", "hessian", "sandwich"), ...)
}
\arguments{
  \item{object}{Ajuste da classe garmaflex que contém termos suaves.}
  \item{term}{Rótulo, vetor de rótulos ou posições dos termos, por exemplo
  \code{"s(x)"}. NULL devolve todos.}
  \item{newdata}{Dados para avaliação das bases. NULL usa as observações originais.}
  \item{level}{Nível nominal dos intervalos pontuais.}
  \item{method}{Matriz de covariância auditada selecionada, de curvatura
  penalizada ou sandwich.}
  \item{...}{Argumentos adicionais do gráfico base.}
}
\description{
\code{s} é reexportada de \pkg{mgcv} (ver \code{\link[mgcv]{s}}).
Na fórmula de \code{\link{garma_fit}}, especifica uma base suave univariada
numérica, centrada e com dimensão k. Exemplos: \code{s(x, k = 8, bs = "tp")}
ou \code{s(x, k = 8, bs = "cr")}. O parâmetro sp é fixado na função de ajuste.
}
\details{
\code{smooth_effects} calcula a contribuição isolada da base na escala do
link, e não o efeito marginal total sobre a trajetória recursiva.
Em especial, a recursão \code{ar_type="direct"} pode propagar essa
contribuição aos instantes futuros através do componente AR.
Os intervalos são pontuais, condicionais a sp e à aproximação de covariância
selecionada; se a inferência for indisponível, os limites são NA.
\code{smooth_summary} retorna a dimensão da base após centragem e EDF
aproximados pelo traço do bloco de influência. Não reporta testes
de significância dos termos suaves. \code{plot_smooth} retorna os dados
invisivelmente, permitindo exportação ou gráficos personalizados.
}
\value{Tabela longa de valores, erros padrão e limites, ou tabela de resumo
por termo.}
\examples{
set.seed(1)
d <- data.frame(x = seq(0, 1, length.out = 100))
d$y <- sin(2*pi*d$x) + rnorm(100, sd = .3)
m <- garma_fit(y ~ s(x, k = 8, bs = "cr"), d, sp = 1, trace = FALSE)
smooth_summary(m)
head(smooth_effects(m))
plot_smooth(m)
}
