<style>#quarto-sidebar, #quarto-margin-sidebar, .quarto-secondary-nav { display: none !important; }</style>
<div class="abertura">
<h1>Modelos GARMA flexíveis para séries temporais</h1>
<img src="logo.svg" alt="Logo do garmaflex" width="150">
<p>O garmaflex estima modelos GARMA(<i>p, q</i>) por máxima verossimilhança condicional, com defasagens selecionáveis e as distribuições do <code>gamlss.dist</code>. Novas famílias são declaradas com <a href="man/garma_family.html"><code>garma_family()</code></a>, sem derivadas analíticas.</p>
</div>

<div class="lateral">
<p class="lateral-titulo">Comece aqui</p>
<ul>
<li><a href="vignettes/01-primeiros-passos.html">Primeiros passos</a></li>
<li><a href="vignettes/tutoriais.html">Tutoriais</a></li>
<li><a href="vignettes/documentacao.html">Índice de funções</a></li>
</ul>
<p class="lateral-titulo">Projeto</p>
<ul>
<li><a href="https://github.com/fabiopviera/garmaflex">Código no GitHub</a></li>
<li><a href="https://github.com/fabiopviera/garmaflex/issues">Relatar um problema</a></li>
<li><a href="CITATION.html">Como citar</a></li>
<li><a href="logo.svg" download="garmaflex.svg">Baixar o logo</a></li>
</ul>
<p class="lateral-titulo">Autor</p>
<ul><li>Fábio Prataviera</li></ul>
<p class="lateral-titulo">Versão</p>
<ul>
<li><b class="versao">0.8.1</b></li>
<li><a href="LICENSE.html">GPL-3</a></li>
</ul>
<p class="lateral-titulo">Dependências</p>
<ul><li>gamlss.dist, mgcv</li></ul>
</div>

## Do ajuste à previsão

<div class="exemplo">
<div class="codigo">

```r
ajuste <- garma_fit(
  y ~ s12 + c12, data = treino,
  family = gamlss.dist::GA(),
  ar_lags = 1
)

plot_forecast(
  ajuste, teste, seed = 1,
  observed = teste$y
)
```

</div>
<div class="grafico"><img src="previsao.png" alt="Série observada até t = 168 e previsão de 12 passos, com intervalos e valores observados"></div>
</div>

<p class="legenda">Série Gama simulada: 168 observações no ajuste e previsão de 12 passos. O código completo está em <a href="vignettes/02-previsao.html">Previsão e avaliação</a>.</p>

## Funções principais

- Ajuste e escolha das defasagens: <a href="man/garma_fit.html"><code>garma_fit()</code></a>, <a href="man/garma_diagnostics.html"><code>garma_select()</code></a>.
- Previsão: <a href="man/predict.garmaflex.html"><code>predict()</code></a>, <a href="man/plot_forecast.html"><code>plot_forecast()</code></a>, <a href="man/garma_update.html"><code>garma_update()</code></a>.
- Avaliação: <a href="man/garma_accuracy.html"><code>garma_accuracy()</code></a>, <a href="man/garma_cv.html"><code>garma_cv()</code></a>.
- Diagnósticos: <a href="man/plot_diagnostics.html"><code>plot_diagnostics()</code></a>, <a href="man/garma_envelope.html"><code>garma_envelope()</code></a>.

## Domínios suportados

| Domínio | Suporte | Famílias |
|:-----------|:---------|:------------------------------|
| Reta real | (−∞, +∞) | `NO()`, `TF()`, `GU()` |
| Reais positivos | (0, +∞) | `GA()`, `IG()`, `LOGNO()`, `WEI()` |
| Contagens | {0, 1, 2, ...} | `PO()`, `NBI()`, `DLS()` |
| Unitária | (0, 1) | `BE()`, `KUM_Q()`, `UO_A()`, `UO_B()`, `UW_Q()` |

No caso gaussiano com ligação identidade, o modelo equivale a um ARMAX. Nos reais
positivos, `mu.link` é detectado automaticamente e a Hessiana central é auditada. Nas
contagens, há proteção de zeros nas defasagens e resíduos quantílicos em y = 0. Em
(0, 1), as famílias são parametrizadas por mediana ou quantil, com proteção de
fronteira.

## Instalação

Com o arquivo `.tar.gz` do pacote:

```r
install.packages(c("gamlss.dist", "mgcv"))
install.packages(file.choose(), repos = NULL, type = "source")
library(garmaflex)
```

## Formulação GARMA

Para defasagens arbitrárias $P, Q \subset \mathbb{N}_+$, o preditor dinâmico
$\eta_t = g(\mu_t)$ segue

$$
\eta_t = x_t^\top \beta
  + \sum_{j \in P} \phi_j \{ z_{t-j} - \kappa\, x_{t-j}^\top \beta \}
  + \sum_{k \in Q} \theta_k e_{t-k}
$$

em que $z_t$ é a resposta transformada, $e_t$ é a inovação, e $\kappa = 1$
(`ar_type = "centered"`, padrão) ou $\kappa = 0$ (`ar_type = "direct"`).

<div class="nota"><b>Inicialização MA:</b> o padrão é <code>ma_init = "regression"</code>; <code>"zero_error"</code> impõe inovação nula no trecho condicionado. Veja a vinheta sobre defasagens.</div>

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

## Referência

Benjamin, M. A., Rigby, R. A. e Stasinopoulos, D. M. (2003). Generalized
autoregressive moving average models. *Journal of the American Statistical
Association*, 98(461), 214–223.
