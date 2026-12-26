<img src="../altdoc/logo.svg" alt="Logo do garmaflex" width="120" align="right">

# garmaflex: modelos GARMA flexíveis para séries temporais

**[Site do pacote](https://fabiopviera.github.io/garmaflex/)** ·
[Primeiros passos](https://fabiopviera.github.io/garmaflex/vignettes/01-primeiros-passos.html) ·
[Tutoriais](https://fabiopviera.github.io/garmaflex/vignettes/tutoriais.html) ·
[Índice de funções](https://fabiopviera.github.io/garmaflex/vignettes/documentacao.html)

O `garmaflex` ajusta modelos autorregressivos de médias móveis generalizados (GARMA) a
séries temporais contínuas, de contagens ou restritas ao intervalo (0, 1), por máxima
verossimilhança condicional. A dinâmica AR e MA entra no parâmetro `mu` da distribuição
condicional, e os demais parâmetros podem ter regressores próprios.

A teoria está em [Benjamin, Rigby e Stasinopoulos (2003)](https://doi.org/10.1198/016214503388619238).
O pacote segue a estrutura distribucional dos modelos GAMLSS, de
[Rigby e Stasinopoulos (2005)](https://doi.org/10.1111/j.1467-9876.2005.00510.x), e usa as
distribuições do [`gamlss.dist`](https://cran.r-project.org/package=gamlss.dist).

## Instalação

```r
install.packages("remotes")
remotes::install_github("fabiopviera/garmaflex")
```

## Exemplo rápido

```r
library(garmaflex)
set.seed(2026)
t_idx <- seq_len(180)
s12 <- sin(2 * pi * t_idx / 12)
c12 <- cos(2 * pi * t_idx / 12)
dados <- data.frame(y = rKUM_Q(180, mu = plogis(0.35 + 0.45 * s12), phi = 4), s12, c12)

ajuste <- garma_fit(y ~ s12 + c12, data = dados, family = KUM_Q(tau = 0.5),
                    ar_lags = 1, ma_lags = 1, condition = 2, trace = FALSE)
summary(ajuste)
```

## Previsão

![Série observada até t = 168 e previsão de 12 passos, com intervalos e valores observados](../altdoc/previsao.png)

Série Gama simulada, com previsão de 12 passos. O código está em
[Previsão e avaliação](https://fabiopviera.github.io/garmaflex/vignettes/02-previsao.html).

## Domínios suportados

| Domínio | Suporte | Famílias |
|:--|:--|:--|
| Reta real | (−∞, +∞) | `NO()`, `TF()`, `GU()` |
| Reais positivos | (0, +∞) | `GA()`, `IG()`, `LOGNO()`, `WEI()` |
| Contagens | {0, 1, 2, ...} | `PO()`, `NBI()`, `DLS()` |
| Unitária | (0, 1) | `BE()`, `KUM_Q()`, `UO_A()`, `UO_B()`, `UW_Q()` |

Novas distribuições podem ser declaradas com
[`garma_family()`](https://fabiopviera.github.io/garmaflex/man/garma_family.html).

## Ajuda e licença

Encontrou um problema? [Relate aqui](https://github.com/fabiopviera/garmaflex/issues).
Para citar o pacote, veja [Como citar](https://fabiopviera.github.io/garmaflex/CITATION.html).

Autor: Fábio Prataviera. Licença: [GPL-3](../LICENSE.md).
