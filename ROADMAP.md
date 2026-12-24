# Roteiro do garmaflex

| Etapa | Entrega | Situação |
|---|---|---|
| 0 | Licença (MIT ou GPL-3), autores, CI | Licença (GPL-3) e autor definidos; falta CI |
| 1 | Resultados de referência | `checar.bat` compara com a 0.3.7; faltam testes de Maxwell, Rayleigh e KUM |
| 2 | Arquitetura em camadas e `garma_control()` | Concluída na 0.4.0: check 0/0/0 e resultados idênticos |
| 2b | Métricas de previsão: MAE, RMSE, CRPS e cobertura | Concluída na 0.5.1: check 0/0/0 e resultados idênticos |
| 3 | Família como objeto com escore; gradiente analítico (hoje `score` não tem efeito) | A fazer |
| 4 | Escolha automática de `sp` | A fazer |
| 5 | Novas famílias e calibração | A fazer |
| 6 | Vinhetas, dados de exemplo, referências e `testthat` | A fazer |

Regra: nenhuma etapa começa antes de a anterior passar no check, com um
pacote dela guardado em `versions/`.
