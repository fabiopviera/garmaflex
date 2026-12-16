# garmaflex 0.3.2

O pacote ajusta modelos GARMA por máxima verossimilhança condicional, com defasagens AR e MA esparsas, covariáveis e termos de `offset`. Aceita distribuições de `gamlss.dist`, famílias log-simétricas discretas (`DLS`), Unit-Omega (`UO_A` e `UO_B`), Unit-Weibull (`UW_Q`), Kumaraswamy (`KUM_Q`) e famílias próprias (`garma_family`).

## Instalação

Extraia o ZIP inteiro. Abra garmaflex.Rproj no RStudio e inicie uma sessão nova.
Na aba Console, execute

```r
# Instala a dependência se necessário e carrega o pacote.
source("instalar.R")
packageVersion("garmaflex")
```

Em sessões futuras basta executar `library(garmaflex)`. Depois de editar
os scripts, salve os arquivos, reinicie a sessão e rode o instalador novamente.
Os arquivos em R/ são módulos do pacote. O R carrega as funções em conjunto.
Não é necessário executar cada módulo manualmente.

Sem RStudio, abra o terminal na pasta que contém DESCRIPTION e execute
`Rscript instalar.R`. Se gamlss.dist já estiver disponível, também pode
usar `R CMD INSTALL .`. O ZIP contém fontes editáveis e deve ser extraído
antes da instalação. A instalação requer uma biblioteca R com permissão de escrita.

## Onde editar

| Arquivos em R/ | Assunto |
|---|---|
| fit.R, optimizer.R, inference.R | Ajuste, otimização e inferência |
| recursion.R, prediction.R | Recursão, previsão e simulação |
| diagnostics.R, residuals.R, envelope.R | Seleção, centis e diagnóstico |
| family.R, custom_family.R | Integração com gamlss.dist e famílias próprias |
| dist_kumaraswamy.R, dist_unit_omega.R, dls.R | Kumaraswamy, Unit-Omega, Unit-Weibull e famílias discretas |
| methods.R | Métodos S3 |

A pasta man/ reúne a ajuda e tests/ contém os testes. O arquivo NAMESPACE
controla as exportações. Ao criar uma função pública, atualize também
o NAMESPACE, a documentação e os testes.

## Previsões com origem fixa

```r
# Exemplo sintético de KAR(2) com a mediana como parâmetro condicional.
set.seed(40)
fam <- KUM_Q(tau = 0.5)
treino <- data.frame(y = fam$garma_distribution$r(180, mu = 0.5, phi = 2))
ajuste <- garma_fit(y ~ 1, treino, family = fam, ar_lags = 1:2, trace = FALSE)

# O benchmark usa a coluna mu da previsão determinística.
plug <- predict(ajuste, h = 10, method = "plugin")

# A mediana preditiva por simulação é um estimador separado.
sim <- predict(ajuste, h = 10, method = "simulation", point = "median",
               nsim = 100, seed = 2026)
data.frame(h = plug$h, mu_plugin = plug$mu, mediana_simulada = sim$median)
```

O plug-in preserva o histórico filtrado e fixa as inovações futuras em zero. A coluna `eta` contém o preditor linear e `mu` é sua transformação pela inversa da ligação. Para `KUM_Q(tau)` e `UW_Q(tau)`, `mu` representa o quantil de ordem `tau`. Em vários passos, mesmo com `tau = 0.5`, o valor plug-in pode diferir da mediana das trajetórias.

Sem `method`, a previsão usa simulação. Para modelos com covariáveis ou termos de `offset`, forneça as linhas futuras em `newdata`. O exemplo instalado contém uma função para comparar os dois métodos e um teste de suporte para cada família unitária.

```r
# Carrega as funções sem executar o teste de estresse.
source(system.file("examples", "validar_garmaflex.R", package = "garmaflex"))
comparar_previsoes(ajuste)
validar_limites(UO_A())
```

## Compatibilidade dos ajustes MA

| Objetivo ao reajustar | Valor de `ma_init` | Regra no trecho condicionado |
|---|---|---|
| Reproduzir o padrão da 0.2.2 | `"regression"` (padrão da 0.3.2) | Preditor inicial da regressão |
| Reproduzir o padrão da 0.3.0 | `"zero_error"` | Inovação inicial zero na escala escolhida |

`"baseline"` e `"backcast"` são sinônimos de `"regression"`. A escala `ma_scale = "predictor"` usa a diferença na escala do preditor e `"response"` usa a diferença na escala da resposta. Para reproduzir estimativas, registre explicitamente as duas opções e o número de observações de condicionamento. A previsão a partir de ajustes salvos reutiliza o estado filtrado.

## Validação e seleção

- As quatro famílias unitárias preservam o suporte aberto na inversão de probabilidades interiores. Resultados arredondados para 0 ou 1 são movidos para o número representável vizinho no interior, sem novo sorteio. Os dados de treino continuam sujeitos ao suporte estrito. Em cenários extremos, vários valores podem coincidir junto à fronteira.
- `garma_family()` aceita densidades com argumentos obrigatórios sem valores padrão. Para escolher valores iniciais específicos, use `defaults` na escala natural ou `start` no ajuste.
- `garma_select()` usa condicionamento comum e restringe `best` a candidatos convergidos, com critério finito e todas as raízes AR e MA de módulo maior que 1. A tabela mantém os candidatos excluídos e indica a elegibilidade em `eligible`. Sem vencedor admissível, `best` é `NULL`. Com `refit_best = FALSE` a função devolve a grade sem reajuste.
- O pacote também oferece inferência via Hessiana, OPG e sanduíche, resíduos quantílicos e de Cox–Snell, envelopes simulados, diagnóstico e curvas de centis.

## Centis condicionais

Desde a 0.3.2, `garma_centiles()` fornece uma probabilidade por observação
a `q` e verifica a saída antes de calcular a calibração. Com
`KUM_Q(tau = 0.5)`, C50 coincide com `fitted(m)[m$keep]`. A escolha
de `tau` define qual quantil corresponde a `mu`. Os percentuais em
`cent` escolhem as curvas que serão calculadas a partir do ajuste.
