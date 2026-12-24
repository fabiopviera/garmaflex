# ROTEIRO DE TESTE: garmaflex 0.3.2 integrado.
# Execute em uma sessão nova do R após instalar o pacote.
library(garmaflex)

# Gera observações Normal com uma função suave e erros AR(1).
set.seed(721)
# Define o comprimento da série em ordem cronológica.
n <- 150L
# Cria a covariável não linear e a covariável com efeito linear.
data <- data.frame(x = seq(0, 1, length.out = n), z = rnorm(n))
# Soma as contribuições sistemáticas e o erro temporal.
data$y <- sin(2*pi*data$x) + .3*data$z +
  as.numeric(arima.sim(list(ar = .4), n = n, sd = .25))

# Ajusta a spline com penalidade fixa, usando nlminb.
fit <- garma_fit(y ~ s(x, k = 8, bs = "cr") + z, data,
                 family = "NO", ar_lags = 1, condition = 5,
                 sp = 1, optimizer = "nlminb", trace = TRUE)
# Reajusta a mesma estrutura com BFGS, para comparação de otimização.
fit_bfgs <- garma_fit(y ~ s(x, k = 8, bs = "cr") + z, data,
                      family = "NO", ar_lags = 1, condition = 5,
                      sp = 1, optimizer = "optim", method = "BFGS",
                      control = list(maxit = 1000), trace = FALSE)
# Mostra a diferença entre valores objetivos e o código de convergência.
print(data.frame(optimizer = c("nlminb","BFGS"),
                 convergence = c(fit$convergence,fit_bfgs$convergence),
                 penalized_logLik = c(fit$penalized_log_likelihood,
                                       fit_bfgs$penalized_log_likelihood)))
# Exibe as estimativas, critérios de informação e auditoria da Hessiana.
print(summary(fit))
# Extrai a tabela de efeitos suaves na escala do preditor.
print(smooth_summary(fit))
# Calcula as bandas pontuais, condicionais ao sp fixo.
effects <- smooth_effects(fit)
# Desenha o efeito suave separado da dinâmica GARMA.
plot_smooth(fit)

# Obtém os diagnósticos de ambas as escalas com semente reprodutível.
dq <- garma_diagnostics(fit, type = "quantile", seed = 42, plot = FALSE)
# Cox-Snell segue referência exponencial padrão.
dc <- garma_diagnostics(fit, type = "cox-snell", seed = 42, plot = FALSE)
# Exibe os momentos e testes exploratórios de autocorrelação.
print(dq)
# Desenha um painel de diagnóstico e depois um gráfico individual.
plot(dq, which = c("series", "qq", "pit", "acf", "pacf", "worm"))
# Exibe o Q-Q exponencial, ACF e PACF de Cox-Snell.
plot(dc, which = c("qq", "acf", "pacf"))
# Os dados podem ser exportados diretamente para outro sistema gráfico.
pit <- garma_pit(fit, seed = 42, plot = FALSE)
# Extração da série residual e respectivos índices.
rq_table <- garma_plot_data(dq, "series")
# Extrai o objeto acf padrão do R.
acf_table <- garma_plot_data(dq, "acf")

# Ajuste com covariável suave de contagens para exercitar PIT aleatorizado.
data$count <- rpois(n, exp(1 + .5*sin(2*pi*data$x)))
# Utiliza a distribuição Poisson do gamlss.dist.
fit_po <- garma_fit(count ~ s(x, k = 6), data, family = "PO", sp = 1,
                    trace = FALSE)
# Diagnóstico PIT da distribuição discreta.
plot(garma_diagnostics(fit_po, seed = 42, plot = FALSE), which = "pit")

# Envelope com 20 réplicas apenas para teste rápido da implementação.
# Aumente nsim para análise final e examine o número de falhas.
env <- garma_envelope(fit, nsim = 20, type = "both", seed = 42,
                      plot = FALSE, show_out = TRUE)
# Os dois painéis compartilham as mesmas séries simuladas.
plot(env)
# Verifica as réplicas válidas e eventuais erros de reajuste.
print(list(valid = env$valid, failures = env$failures))
# Envelope de Cox-Snell com distribuição de referência adequada.
env_cs <- garma_envelope(fit, nsim = 20, type = "exponential",
                         seed = 42, plot = FALSE)
# Exibe o Q-Q exponencial com bandas simuladas.
plot(env_cs)
