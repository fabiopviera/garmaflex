\name{as_garma_family}
\alias{as_garma_family}
\title{Adaptador de famílias GAMLSS e gamlss2}
\usage{
as_garma_family(family, type = NULL, defaults = list(),
                validators = list(), y_valid = NULL,
                lag_transform = NULL, p_left = NULL)
}
\arguments{
  \item{family}{Objeto ou construtor gamlss.family ou gamlss2.family.}
  \item{type}{Tipo Continuous, Discrete ou Mixed, se ausente no objeto.}
  \item{defaults}{Lista de valores iniciais na escala natural.}
  \item{validators}{Lista nomeada de funções de validação dos parâmetros.}
  \item{y_valid}{Função para validar o suporte da resposta.}
  \item{lag_transform}{Transformação da observação usada na recursão.}
  \item{p_left}{CDF estrita com assinatura tradicional
  \code{function(y, mu, ...)} para famílias mistas.}
}
\description{
Adapta o contrato gamlss2 (pdf, cdf, random e quantile, com lista par)
às funções distribucionais de garmaflex, sem alterar a parametrização.
}
\details{
O objeto deve declarar nomes únicos, incluir mu, tipo da distribuição e
links reconhecidos por stats::make.link ou objetos de link personalizados.
A família deve fornecer pdf, cdf e random. A função quantile é opcional.
Famílias mistas exigem p_left explícito. Restrições de domínio não
dedutíveis pelos links devem ser passadas por validators; a densidade deve
rejeitar parâmetros inválidos, inclusive restrições conjuntas. Objetos
gamlss.family são retornados sem modificação. Objetos gamlss2.family
compatíveis também podem ser passados diretamente a garma_fit. Não há
dependência obrigatória do pacote gamlss2, nem suporte irrestrito a todas as
suas famílias especiais; o adaptador não chama seus algoritmos RS ou CG.
}
\value{Objeto gamlss.family para uso em garma_fit.}
