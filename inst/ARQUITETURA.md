# Arquitetura do garmaflex

A pasta `R/` não admite subpastas; o prefixo do arquivo indica a camada.

| Camada | Arquivos | Responsabilidade |
|---|---|---|
| fit | `fit-interface`, `fit-control`, `fit-design`, `fit-start`, `fit-gradient`, `fit-multistart`, `fit-optimizer`, `fit-select` | Interface, opções, estimação e seleção |
| family | `family-resolve`, `family-custom`, `family-gamlss2`, `family-dls`, `family-unit*` | Distribuições, ligações e suportes |
| predictor | `predictor-splines`, `predictor-effects`, `predictor-parameters` | Parte sistemática e efeitos suaves |
| dynamics | `dynamics-recursion`, `dynamics-roots` | Recursão AR/MA, usada no ajuste, previsão e simulação |
| inference | `inference-derivatives`, `inference-covariance`, `inference-profile` | Derivadas numéricas, covariâncias e intervalos |
| forecast | `forecast`, `forecast-uncertainty`, `forecast-accuracy` | Simulação, previsão, incerteza dos parâmetros e métricas |
| diag | `diag-residuals`, `diag-plots`, `diag-envelope`, `diag-centiles` | Diagnósticos |
| methods | `methods-basic`, `methods-summary` | Métodos S3 |

## Fluxo de um ajuste

`garma_fit()` -> `resolve_family()` -> desenho (`model.matrix` ou splines) ->
`fit_garma_design()` -> valores iniciais -> otimizador sobre a recursão
`walk_garma()` -> `garma_inference()` -> objeto `garmaflex`.

## Onde mexer

- Nova família: criar `family-<nome>.R`, documentar em `man/` e testar em `tests/`.
- Novo resíduo ou diagnóstico: arquivo `diag-*`.
- Mudança na dinâmica: apenas `dynamics-recursion.R`.
- Nova opção técnica: `garma_control()` e o bloco correspondente em `garma_fit()`.
