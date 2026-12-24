# Roteiro do garmaflex

| Etapa | Entrega | Situação |
|---|---|---|
| 0 | Licença (MIT ou GPL-3), autores, CI | Licença (GPL-3) e autor definidos; falta CI |
| 1 | Resultados de referência | `checar.bat` compara com a 0.3.7; faltam testes de Maxwell, Rayleigh e KUM |
| 2 | Arquitetura em camadas e `garma_control()` | Concluída na 0.4.0: check 0/0/0 e resultados idênticos |
| 2b | Métricas de previsão: MAE, RMSE, CRPS e cobertura | Concluída na 0.5.1: check 0/0/0 e resultados idênticos |
| 2c | Previsão: incerteza dos parâmetros, bootstrap, resíduos reamostrados, origem móvel sem reajuste | Concluída na 0.6.0: check 0/0/0 e resultados idênticos |
| 2c.1 | Correção de viés do bootstrap | Concluída na 0.6.1: check 0/0/0; cobertura confirmada em simulação |
| 2d | Referências de todos os métodos na `DESCRIPTION`, na ajuda e no site | A fazer, obrigatória antes de divulgar ou submeter |
| 3 | Gradiente exato da recursão, `score` opcional, `optimizer` separado de `method` | Concluída na 0.7.0: check 0/0/0 e resultados equivalentes |
| 3b | 0.7.2: vários pontos iniciais, escore final, contagem do gradiente, aviso de AR e MA cancelados | Concluída: check 0/0/0 e resultados equivalentes |
| 3c | Validação sem mudar o pacote: bootstrap em outras famílias, cobertura de Wald, `gamlss2` instalado | A fazer |
| 3d | 0.7.3: interval score, log score, perfil de verossimilhança | Concluída: check 0/0/0 e resultados equivalentes |
| 3e | 0.8.0: regressores em outros parâmetros da distribuição (`param_formula`) | Concluída: check 0/0/0 e resultados equivalentes |
| 3f | 0.8.1: correções (covariáveis futuras, resposta como regressor, perfil, objetos antigos, média finita, tabela `starts`, aviso AR/MA) | Concluída: check 0/0/0 e resultados equivalentes |
| 3f.1 | 0.8.2: ajuda reescrita em inglês, com páginas novas; faltam a revisão do autor e as referências | Check 0/0/0 e resultados equivalentes; falta a revisão |
| 3g | 0.9.0: dinâmica própria em `sigma` | A fazer, depois da 0.8.1 |
| 4 | Escolha automática de `sp` | A fazer |
| 5 | Novas famílias e calibração | A fazer |
| 6 | Vinhetas, dados de exemplo, referências e `testthat` | A fazer |

Regra: nenhuma etapa começa antes de a anterior passar no check, com um
pacote dela guardado em `versions/`.

## Referências a incluir (etapa 2d)

Lista de trabalho. **Nenhuma foi conferida, salvo onde indicado**: antes de citar, verificar autores,
ano, periódico e DOI na fonte, e se o artigo propõe mesmo o método usado aqui.

| Parte do pacote | Referência candidata |
|---|---|
| Modelo GARMA | Benjamin, Rigby e Stasinopoulos (2003) |
| Arquitetura GAMLSS | Rigby e Stasinopoulos (2005) |
| Splines penalizados | Wood (2017) |
| Famílias DLS, KUM, Unit-Weibull, Unit-Omega | Artigo original de cada uma, a localizar |
| Covariância sanduíche e OPG | White (1982); Berndt et al. (1974) |
| Resíduos quantílicos | Dunn e Smyth (1996) |
| Resíduos de Cox-Snell | Cox e Snell (1968) |
| Envelope simulado | Atkinson (1985) |
| MAE, RMSE e previsão pontual | Gneiting (2011) |
| CRPS, escore logarítmico e escore do intervalo | Gneiting e Raftery (2007) |
| Intervalos por perfil de verossimilhança | Venzon e Moolgavkar (1988) |
| Origem móvel | Tashman (2000) |
| Previsão com bootstrap e reestimação | Pascual, Romo e Ruiz (2004) |
| Correção de viés do bootstrap | Kilian (1998), Review of Economics and Statistics 80(2), 218-230; Kim (2001), Journal of Business & Economic Statistics 19(1), 117-128; Clements e Taylor (2001), International Journal of Forecasting 17(2), 247-267. Dados bibliográficos conferidos; falta ler e comparar o método |
| Sorteio assintótico dos parâmetros e resíduos reamostrados | A localizar |
