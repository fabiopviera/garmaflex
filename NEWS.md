# garmaflex 0.8.2

Versao de documentacao. O codigo nao muda.

- Toda a ajuda foi reescrita em ingles.
- Paginas novas: uma geral do pacote (?garmaflex), uma dos metodos do ajuste
  (?residuals.garmaflex, ?summary.garmaflex e outros), garma_select() e
  garma_centiles(), que estavam na pagina de diagnosticos.
- A ajuda descreve os componentes do ajuste, as matrizes de covariancia, a leitura
  de cada grafico de diagnostico e a definicao dos geradores de DLS().
- Trechos sobre versoes antigas foram retirados.

# garmaflex 0.8.1

Versao de correcoes. As estimativas dos modelos nao mudam.

- Correcao: se faltava uma covariavel em newdata, a previsao podia usar outra
  variavel de mesmo nome do ambiente, em mu e nos demais parametros. Agora ha
  erro com o nome da covariavel ausente. O numero de linhas tambem e conferido.
- A resposta do proprio instante nao pode mais ser regressor, nem em formula nem
  em param_formula. Para valores passados, use ar_lags.
- confint(method = "profile") distingue o cruzamento do corte da fronteira do
  dominio e confere a convergencia dos reajustes. Limites irregulares geram aviso
  e o atributo "status".
- Correcao: ajustes salvos ate a 0.7.1, com gradient = "exact", voltam a
  funcionar no bootstrap e nos envelopes. O nome antigo e aceito, com aviso.
- predict() nao calcula a media quando ela nao e finita em TF, GT, PARETO2,
  PARETO2o, IGAMMA e GB2: point = "auto" usa a mediana e "mean" da erro.
- A tabela starts informa o escore final e separa, nos modelos com splines, a
  log-verossimilhanca do valor penalizado. Um erro no primeiro ponto inicial nao
  impede mais os demais.
- O aviso de que AR e MA quase se cancelam mede a correlacao entre os efeitos dos
  dois blocos. Antes, aparecia sem motivo em defasagens esparsas.
- Ajuda: quando informar lag_transform, com o exemplo da LOGNO.

# garmaflex 0.8.0

- garma_fit() ganha param_formula: regressores lineares nos demais parametros da
  distribuicao, como em param_formula = list(sigma = ~ x). A dinamica AR/MA
  continua apenas em mu. Sem o argumento, nada muda.
- Previsao, simulacao, residuos, envelope, centis, metricas, garma_update() e
  confint() usam o valor do parametro em cada instante. Na simulacao, newdata
  precisa dos regressores desses parametros.
- fitted(fit, type = "sigma") devolve os valores de um parametro da distribuicao.

# garmaflex 0.7.3

- garma_accuracy() e garma_cv() informam tambem o escore logaritmico (LogS) e o
  escore do intervalo (IS). Nos dois, menor e melhor.
- Novo: confint() com method = "profile", intervalos por perfil de
  verossimilhanca. O padrao, "wald", mantem o comportamento anterior.

# garmaflex 0.7.2

- garma_fit() e garma_control() ganham n_starts (1 a 5): o modelo e ajustado a
  partir de varios valores iniciais de AR e MA e fica o melhor. O padrao, 1,
  mantem o comportamento anterior.
- O escore final e calculado mesmo com hessian = FALSE (max_score).
  garma_select() o mostra na tabela e avisa quando o do modelo escolhido passa
  da tolerancia.
- summary() informa quantas avaliacoes do gradiente recorreram a diferencas
  numericas e, depois de garma_update(), separa as observacoes da estimacao das
  acrescentadas.
- Novo aviso quando os termos AR e MA quase se cancelam.
- gradient = "exact" passa a se chamar "semianalytic".
- Ajuda de predict() corrigida: no plug-in, z futuro e lag_transform(mu).

# garmaflex 0.7.1

- Correção: predict(method = "plugin") falhava em modelos sem defasagens AR
  quando `lag_transform` não era válida em `mu`, embora ela não fosse usada.
  Agora a transformação só é exigida quando um passo futuro depende dela, no
  plug-in e na simulação.

# garmaflex 0.7.0

- O ajuste passa a usar o gradiente exato da recursao GARMA, inclusive com
  splines. A derivada da densidade e numerica e nao exige mudanca nas familias.
  As estimativas podem mudar nas ultimas casas decimais.
- garma_control() ganha gradient ("exact" ou "numeric").
- garma_family(score = ) passa a ter efeito: recebe uma lista de derivadas da
  log-densidade, conferidas numericamente antes do uso.
- optimizer aceita "nlminb" e "optim"; o algoritmo de optim() fica em method.
  optimizer = "Nelder-Mead" ainda funciona, com aviso.

# garmaflex 0.6.1

- uncertainty = "bootstrap" passa a corrigir o vies das reestimativas. Sem a
  correcao, os intervalos ficavam tao estreitos quanto os do padrao em series
  curtas.

# garmaflex 0.6.0

- predict(), simulate(), garma_accuracy() e garma_cv() ganham uncertainty
  ("none", "parameters" ou "bootstrap"), que inclui a incerteza dos parametros
  nas previsoes, e innovation ("model" ou "residual"), que reamostra os
  residuos do ajuste. Os padroes mantem os resultados anteriores.
- garma_cv() ganha refit: com FALSE, os parametros do primeiro ajuste sao
  mantidos em todas as origens.
- Novo: garma_update() incorpora novas observacoes sem reestimar.
- Novo: plot_forecast() mostra a serie, a previsao e o intervalo.

# garmaflex 0.5.1

- garma_accuracy() e garma_cv() ganham o argumento point ("optimal",
  "median" ou "mean") para a previsao pontual do MAE e do RMSE.
- Licenca alterada de MIT para GPL-3; autor e mantenedor definidos.

# garmaflex 0.5.0

- Novo: garma_accuracy() calcula MAE, RMSE, CRPS e cobertura em um conjunto
  de teste.
- Novo: garma_cv() faz validacao com origem movel (janela crescente ou fixa).

# garmaflex 0.4.0

- Arquitetura em camadas: arquivos de R/ renomeados por prefixo (fit, family,
  predictor, dynamics, inference, forecast, diag, methods).
- Novo: garma_control(), aceito no argumento `control` de garma_fit(). O uso
  anterior de `control` como lista continua válido.
- Documento inst/ARQUITETURA.md.

# garmaflex 0.3.7

- Reorganização interna: fit.R, dist_unit.R, diagnostics.R e methods.R foram
  divididos em arquivos menores. Nenhuma mudança em funções ou interface.

# garmaflex 0.3.6

- Correção: `predict(method = "plugin")` agora aplica o `lag_transform` a
  `mu` nas defasagens AR futuras (antes usava `eta`). As inovações MA
  futuras continuam iguais a zero.

# garmaflex 0.3.5 — recursão AR configurável (22/12/2026)

- Novo argumento `ar_type = "centered"` (padrão, mantido) ou `"direct"`
  em `garma_fit()`. A parcela AR passa a usar, à escolha, z[t-i] - b[t-i]
  ou z[t-i], com suporte a covariáveis, offsets, splines e lags esparsos.
- Os caminhos vetorizado, filtro recursivo em C e recursão sequencial
  implementam a mesma especificação. Inicialização e escala MA inalteradas.
- `predict()`, `simulate()` e `garma_envelope()` usam o ar_type armazenado;
  os reajustes do envelope preservam a especificação. Ajustes anteriores
  sem ar_type usam centered por compatibilidade.
- `garma_select(ar_type = c("centered", "direct"))` compara ambas as
  recursões, além das defasagens, sob condicionamento comum.
  Com uma escolha, avalia apenas essa especificação. A tabela e o vencedor
  registram a escolha; modelos sem AR podem aparecer em ambas as categorias.
- `print()`, `summary()` e diagnósticos identificam a regra AR.
- Testes de regressão independentes para os três caminhos, verossimilhança,
  previsão, simulação, seleção e bootstrap com recursão direta.
- Não há novos parâmetros livres, dinâmica em parâmetros auxiliares ou
  garantia geral de estacionariedade/invertibilidade em modelos não lineares.

# garmaflex 0.3.2 — Unit-Omega B com alpha (21/12/2026)

- UO_B e d/p/q/rUO_B usam mu e alpha; alpha tem link log, padrão 2.
  lambda permanece apenas como coordenada interna em escala logarítmica.
- Cálculos de B pelo risco acumulado e pela razão hiperbólica em log;
  a inversão evita underflow simultâneo quando alpha é pequeno.
- summary exibe alpha na escala natural com erro padrão delta e IC
  log-Wald de 95%, preservando coeficientes, Hessiana e vcov no link.
- Alteração incompatível com argumentos lambda e coeficientes
  link:lambda de revisões anteriores: converter os parâmetros e reajustar
  objetos antigos. As demais famílias permanecem inalteradas.

# garmaflex 0.3.2 — API distribucional unitária (21/12/2026)

- Exporta d/p/q/r para KUM_Q, UW_Q, UO_A e UO_B com os mesmos parâmetros
  e valores padrão das famílias anteriores. Divisão em caudas e escala
  logarítmica em p/q; validação e reciclagem de argumentos.
- Construtores e funções públicas compartilham o núcleo matemático;
  preservadas as assinaturas legadas dos construtores e q(u, ...).
- Consolida as definições em R/dist_unit.R, remove as duas cópias
  duplicadas e atualiza o help único e os testes de consistência.

# garmaflex 0.3.2 — revisão integrada (20/12/2026)

Versão experimental de desenvolvimento com o mesmo número solicitado pelo
autor. Adota pacote único, mas ainda não incorpora a dinâmica multiparamétrica
experimental de garmaflexs.

- garma_fit() aceita s(x, k, bs) e sp fixo, com uma ou várias splines
  univariadas no preditor de mu.
- Otimização com nlminb, optim (BFGS, CG ou Nelder-Mead) e atalho
  optimizer = "Nelder-Mead"; controles nativos preservados.
- Hessiana em dois passos, escore da função penalizada, curvatura e
  condicionamento auditados; EDF local aproximado; AIC/BIC do ajuste
  penalizado usam EDF quando disponível. AICc somente para ajuste não penalizado.
- PIT aleatorizado para famílias discretas e mistas; diagnóstico unificado
  quantílico ou Cox-Snell; gráficos independentes e extração dos dados.
- Envelopes normal, meio-normal e exponencial com reajuste e a mesma
  penalização. Falhas de réplica são registradas, e bandas são ponto a ponto.
- Extração e gráfico de efeitos suaves, intervalos pontuais condicionais a sp.
- Adaptador para objetos compatíveis com o contrato gamlss2.family,
  preservando gamlss.dist e garma_family().
- Corrige desalinhamento de parâmetros vetoriais no limite CDF estrito de DLS.
- Mediana condicional via função quantílica quando não há mediana explícita.
- Mantém recursões, condições de inicialização MA, previsão, simulação,
  seleção de defasagens e métodos S3 anteriores.
- Mensagens, rótulos e argumentos em inglês; comentários e helps em português.

## Escopo da revisão
Não há estimação REML/GCV automática de sp, bandas simultâneas, produtos
tensoriais nem dinâmica nos parâmetros auxiliares. AIC/BIC penalizados,
inferência e EDF são aproximações locais para valores fixos de sp.
A distinção entre mu e média depende da parametrização da família.
O adaptador gamlss2 foi testado com um objeto de contrato equivalente e com
o construtor Gaussian do código-fonte fornecido, não com uma instalação
completa de gamlss2. Continua sem suporte a denominadores binomiais bd.
