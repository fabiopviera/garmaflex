# Mapa técnico de auditoria do garmaflex

## Organização do código R

Ver `ARQUITETURA.md`.

## Contrato estatístico

O preditor de mu é b_t = X_t beta + offset; quando existem termos s(), X
inclui bases de spline centradas. O filtro GARMA continua a operar sobre
esse mesmo preditor. A função objetivo penalizada é
Q = -ell + beta' P beta / 2. A penalidade é fixa e só incide sobre os
coeficientes suaves. O escore total auditado é o escore da verossimilhança
menos P beta. A matriz OPG decorre das contribuições individuais não
penalizadas. Os métodos de curvatura e sandwich têm interpretação
condicional a sp; a Hessiana deve ser positiva definida e numericamente
estável entre dois passos. EDF = tr(I - Hp^-1 P), quando válido. Não
confundir esse EDF aproximado com resultado exato de um modelo aditivo
independente.

## Testes de regressão

Os scripts em tests/ testam as famílias próprias, suporte de dados,
recursões e inicializações, inferência, previsão, centis, seleção de ordens,
envelopes e os módulos integrados. additive.R verifica equivalência do
valor objetivo entre algoritmos, EDF, reconstrução das bases, diagnóstico
com reajuste e spline de contagem. pit-and-adapter.R verifica aleatorização
PIT e restauração da semente, Cox-Snell, gráficos, o contrato gamlss2 e a
correção DLS para parâmetros vetoriais.

Para auditoria independente, execute cada arquivo em uma sessão R nova
ou use R CMD check. Os testes são sintéticos e não estabelecem consistência,
estabilidade ou cobertura em toda família/dinâmica.

## API distribucional unitária

Os arquivos family-unit*.R concentram os núcleos de densidade, risco acumulado
e inversão das distribuições KUM_Q, UW_Q, UO_A e UO_B. As funções públicas
d/p/q/r compartilham esses núcleos com os construtores de família. As
opções lower.tail e log.p são avaliadas sem calcular 1-p na escala natural.
O parâmetro tau é fixo no construtor, mas pode variar nas funções públicas.
A geração aleatória é por inversão, preservando a semente e o número de
sorteios (não há rejeição). Os quantis interiores arredondados às
fronteiras são deslocados ao vizinho representável do suporte aberto.

O teste unit-public.R verifica a normalização, formas analíticas da CDF,
CDF/quantil, caudas, vetorização, dados ausentes e consistência entre a
API pública e as famílias. As verificações não constituem uma garantia
de precisão em todo o espaço paramétrico, sobretudo perto dos limites
da aritmética de ponto flutuante. DLS e a interface externa não foram
alteradas nesta revisão.

## Unit-Omega B: alpha constante

A revisão usa alpha como parâmetro livre (link log), e calcula
log(lambda) = log(H(exp(-log(2)/alpha),1)) apenas internamente. A
log-densidade usa w = -beta*log(y), com a razão w/sinh(w) em log,
e o inverso usa a razão de duas funções H para evitar underflow
simultâneo. Em caudas extremas são usados limites com erro
inferior à precisão usual de ponto flutuante; quantis interiores
arredondados aos extremos continuam sendo movidos ao vizinho
representável. Não há garantia de recuperação de parâmetros em
regimes quase degenerados.

O coeficiente link:alpha e a covariância permanecem na escala log.
O resumo apresenta alpha, EP pelo método delta e IC Wald
transformado. O teste unit-alpha.R verifica equivalência com a
parametrização antiga e com fórmulas analíticas, estabilidade
de mediana e inferência. Objetos UO_B das versões em lambda não
devem ser reutilizados com esta revisão sem reajuste.

## Recursões centered e direct

ar_type define kappa = 1 ou 0 em eta[t] = b[t] + soma phi(i)*
(z[t-i] - kappa*b[t-i]) + soma theta(j)*e[t-j]. A escolha não é
estimada. Os três caminhos de walk_garma (AR vetorizado, MA na escala
do preditor via stats::filter, e recursão sequencial) utilizam a
mesma parcela AR. A inferência diferencia a função objetivo que
contém a regra escolhida, com a mesma penalidade e auditoria.

O ajuste guarda ar_type; garma_history recupera a opção para previsão
e envelopes, usando centered para objetos antigos sem o campo.
garma_select cruza as defasagens com as opções solicitadas e a tabela
registra inclusive candidatos inválidos; o reajuste usa a mesma opção.
Não se modifica a convenção de estado inicial MA nem o critério
de raízes. Admissibilidade polinomial não é uma demonstração
de estabilidade estocástica geral.

Os testes ar-type.R confrontam as equações com referências escritas
independentemente do núcleo, incluindo entradas variadas e lags esparsos.
A equivalência de intercepto constante precisa de estados e inovações
iniciais compatíveis. Testes sintéticos não reproduzem, por si sós,
uma aplicação publicada do modelo Rayleigh.

## Questões abertas

- Generalizar fórmulas e recursões por parâmetro em uma estrutura única.
- Selecionar sp com critérios fundamentados para dependência temporal.
- Avaliar identificabilidade, curvatura e frequência de falhas por simulação.
- Estudar inferência simultânea de efeitos.
- Validar a previsão com incerteza dos parâmetros em outras famílias.
- Ampliar testes com famílias e parametrizações não exercitadas, inclusive
  instalação de gamlss2 e casos de inflação de zeros/uns.
