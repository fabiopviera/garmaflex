<style>#quarto-sidebar, .quarto-secondary-nav { display: none !important; }</style>
<div class="hero">
<div class="hero-texto">
<h1>garmaflex: Modelos GARMA Flexíveis para Séries Temporais</h1>
<p>Estimação por máxima verossimilhança condicional de modelos GARMA(<i>p, q</i>) com defasagens selecionáveis, construído sobre a arquitetura GAMLSS (<code>gamlss.dist</code>), com famílias unitárias e discretas integradas e criação declarativa de novas distribuições via <code>garma_family()</code> <b>sem derivadas analíticas</b>.</p>
<div class="botoes"><a class="principal" href="vignettes/01-primeiros-passos.html">Primeiros Passos</a> <a href="vignettes/documentacao.html">Documentação (.Rd)</a> <a class="destaque" href="vignettes/publicacoes.html">Publicações</a></div>
<div class="meta"><span>Versão: <b class="versao">0.7.3</b></span> <span>Licença: GPL-3</span> <span>R puro</span> <span>Dependências: gamlss.dist, mgcv</span></div>
</div>
<div class="hero-logo"><img src="logo.svg" alt="Logo do garmaflex" width="190"><a href="logo.svg" download="garmaflex.svg">Baixar garmaflex.svg</a></div>
</div>

## Os Quatro Domínios Suportados

<div class="dominios">
<div class="dominio"><div class="suporte">(−∞, +∞) • Reta Real</div><div class="familias">NO(), TF(), GU()</div><div class="nota-curta">Equivalência com ARMAX no caso Gaussiano com ligação identidade.</div></div>
<div class="dominio"><div class="suporte">(0, +∞) • Reais Positivos</div><div class="familias">GA(), IG(), LOGNO(), WEI()</div><div class="nota-curta">Detecção automática de <code>mu.link</code> e Hessiana central auditada.</div></div>
<div class="dominio"><div class="suporte">{0, 1, 2, ...} • Contagens</div><div class="familias">PO(), NBI(), DLS()</div><div class="nota-curta">Proteção de zeros nas defasagens e resíduos quantílicos em y = 0.</div></div>
<div class="dominio"><div class="suporte">(0, 1) • Unitária</div><div class="familias">BE(), KUM_Q(), UO_A/B(), UW_Q()</div><div class="nota-curta">Famílias parametrizadas por mediana ou quantil, com proteção de fronteira.</div></div>
</div>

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

## Exemplo Rápido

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
