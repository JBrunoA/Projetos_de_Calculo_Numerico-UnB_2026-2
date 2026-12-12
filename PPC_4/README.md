# PPC-4 - Otimização de potências de aquecimento em uma barra pelo método do gradiente
## Resumo

Código que determina a distribuição de potências de aquecedores ao longo de uma barra para que sua temperatura se aproxime de um perfil desejado. É um problema inverso resolvido por **minimização de uma função objetivo** com o método da máxima descida (gradiente), com passo ótimo calculado analiticamente. O sistema térmico é tridiagonal e resolvido pelo algoritmo de Thomas, que é reutilizado no cálculo do estado, do vetor adjunto e do passo.

A barra de comprimento $L$ é dividida em $n$ volumes, cada um com um aquecedor de potência $Q_i$ e perda de calor lateral por convecção.

## Modelo térmico

O balanço de energia em regime permanente para cada volume resulta no sistema:

$$ A\,\mathbf{T} = \mathbf{Q} + C\,T_\infty\,\mathbf{1} $$

com:

$$ G = \frac{k A_c}{\Delta x}, \quad C = h P \Delta x, \quad \Delta x = \frac{L}{n} $$

e a matriz tridiagonal e simétrica:

$$ A_{ii} = 2G + C\ (\text{nós internos}), \quad A_{00} = A_{n-1,n-1} = G + C, \quad A_{i,i\pm1} = -G $$

As extremidades são adiabáticas, por isso a diagonal $G + C$ nelas.

onde as variáveis são:

- $k$: Condutividade térmica ($W/mK$)
- $A_c$: Área da seção transversal ($m^2$)
- $P$: Perímetro da seção ($m$)
- $h$: Coeficiente convectivo lateral ($W/m^2K$)
- $G$: Condutância entre volumes vizinhos ($W/K$)
- $C$: Condutância convectiva de cada volume ($W/K$)

## Problema de otimização

Dado o perfil desejado $T_d$, a função objetivo adimensional é:

$$ J(\mathbf{Q}) = \frac{1}{2\Delta T_{ref}^2}\|\mathbf{T}(\mathbf{Q}) - \mathbf{T}_d\|^2 + \frac{\lambda}{2 Q_{ref}^2}\|\mathbf{Q}\|^2 $$

O primeiro termo mede o erro térmico e o segundo penaliza (regulariza) o uso de potência, sendo $\lambda$ o peso da penalização. O perfil desejado utilizado é uma gaussiana centrada na barra:

$$ T_{d,i} = T_\infty + 60\,\exp\left[-\left(\frac{x_i - L/2}{0{,}20\,L}\right)^2\right], \quad x_i = (i+0{,}5)\Delta x $$

### Gradiente pelo método adjunto

Definindo o resíduo $\mathbf{r} = \mathbf{T} - \mathbf{T}_d$, e como $A$ é simétrica, o gradiente é obtido resolvendo um único sistema adicional:

$$ A\,\mathbf{p} = \frac{\mathbf{r}}{\Delta T_{ref}^2}, \qquad \nabla J = \mathbf{p} + \frac{\lambda}{Q_{ref}^2}\mathbf{Q} $$

### Passo ótimo

Como $J$ é quadrática em $\mathbf{Q}$, o passo da busca linear ao longo de $-\nabla J$ tem forma fechada. Resolvendo $A\,\mathbf{z} = \nabla J$:

$$ \alpha = \frac{\nabla J^T\nabla J}{\dfrac{\mathbf{z}^T\mathbf{z}}{\Delta T_{ref}^2} + \dfrac{\lambda}{Q_{ref}^2}\nabla J^T\nabla J} $$

e a atualização é:

$$ \mathbf{Q}^{k+1} = \mathbf{Q}^{k} - \alpha\,\nabla J $$

O processo se repete até $\|\nabla J\| \le tol$ ou até atingir o número máximo de iterações.

## Dicionário de Variáveis utilizadas:
### Dados do problema
- L - Comprimento da barra
- k - Condutividade térmica
- Ac - Área da seção transversal
- P - Perímetro da seção
- h - Coeficiente convectivo lateral
- Tinf - Temperatura ambiente
- n - Número de volumes (e de aquecedores)
- DeltaTref - Escala de temperatura
- Qref - Escala de potência
- lamb_list - Lista de pesos de penalização $\lambda$ a serem testados
- maxite - Número máximo de iterações
- tol - Tolerância para a norma do gradiente
### Calculadas
- Dx - Tamanho de cada volume
- G - Condutância entre volumes
- C - Condutância convectiva de cada volume
- Td - Lista com a temperatura desejada em cada volume
### Otimização
- A - Matriz tridiagonal do sistema térmico
- b - Vetor independente do sistema térmico
- Q - Lista de potências dos aquecedores
- T - Temperatura calculada em cada volume
- r - Resíduo entre temperatura calculada e desejada
- bp, p - Termo independente e solução do sistema adjunto
- gradJ - Gradiente da função objetivo
- z - Solução de $A\,z = \nabla J$, usada no passo ótimo
- gtg, ztz - Produtos $\nabla J^T\nabla J$ e $z^Tz$
- a - Passo ótimo $\alpha$
- norma - Norma do gradiente, critério de parada
- normaQ - Norma das potências $\|Q\|$
- ite - Número de iterações
- J, Jog - Função objetivo final e inicial (com $Q=0$)
- Jhist - Histórico de $J$ por iteração
- JhistGlob - Valor final de $J$ para cada $\lambda$
- ET - Erro quadrático médio da temperatura (RMSE)
### Funções
- Thomas(A, b, n) - Resolve o sistema tridiagonal
- A_criar(G, C, n) - Monta a matriz A
- b_criar(Q, C, Tinf, n) - Monta o vetor independente
- J_simp(Q, r, DeltaTref, Qref, lamb, n) - Calcula J a partir do resíduo
- J_calc(Q, A) - Calcula J a partir de Q
- Oimizacao_multidimensional(G, C, Tinf, n, lamb) - Executa o laço de otimização

## Dependências e Bibliotecas:

Foi utilizado o Numpy para cálculo, Pandas para salvar os resultados em CSV, Math para a gaussiana e Matplotlib para geração de gráficos.

## Entradas e Saídas:

### Dados de Entrada:

Os dados esperados são as variáveis do problema, alteradas no início do código:

| Variável | Valor | Unidade |
|---|---|---|
| L | 0,30 | m |
| k | 50 | W/mK |
| Ac | 1e-4 | m² |
| P | 0,040 | m |
| h | 20 | W/m²K |
| Tinf | 25 | °C |
| n | 20 | - |
| DeltaTref | 60 | K |
| Qref | 1 | W |
| lamb_list | [0.001] | - |
| maxite | 10000 | - |
| tol | 1e-6 | - |

No `PPC_4.py` apenas $\lambda = 0{,}001$ está ativo; para varrer os três valores utilizados abaixo, use `lamb_list = [0.001, 0.02, 0.2]`.

### Dados de Saída:

Para cada $\lambda$ são impressos no terminal: número de iterações, norma do gradiente, $J(Q_0)$, $J(Q)$, erro quadrático médio da temperatura, norma das potências e o vetor $Q$ ótimo. Também é salvo um arquivo `dados_<lambda>.csv` (separador `;`) com as colunas `T`, `Q` e `grad_J`, e são gerados os gráficos:

- Função objetivo por iteração
- Temperatura calculada contra desejada
- Potência ao longo da barra
- Mapa de cores da temperatura da barra
- Valor de $J$ para cada $\lambda$

As figuras e os CSV estão nesta pasta e em `Outputs`.

## Resultados:

Partindo de $Q = 0$ ($J(Q_0) = 2{,}5066$), com a execução de `PPC_4.py` para os três valores de $\lambda$:

| $\lambda$ | Iterações | $J(Q)$ | Erro quadrático médio de T (K) | $\|Q\|$ (W) | $Q_{min}$ / $Q_{max}$ (W) |
|---|---|---|---|---|---|
| 0,001 | 1206 | 0,0162 | 0,474 | 5,585 | -0,891 / 2,852 |
| 0,02 | 132 | 0,2200 | 4,483 | 4,052 | -0,505 / 1,889 |
| 0,2 | 28 | 0,8924 | 13,45 | 1,975 | -0,216 / 0,833 |

Quanto menor $\lambda$, melhor o ajuste da temperatura, porém com potências maiores e mais iterações para convergir.

## Procedimento de Execução:

1. Altere o caminho de salvamento do CSV na linha `fim.to_csv(...)`, que no código está apontando para uma pasta local do computador do autor. Sem isso, o código dá erro ao salvar.
2. Rode `PPC_4.py` em um ambiente Python. O notebook `PPC-4.ipynb` apresenta o mesmo cálculo passo a passo, incluindo a checagem do gradiente por diferenças finitas centrais, e a versão completa na última célula.

No notebook a variável `Q` não é reiniciada entre os valores de $\lambda$ (cada caso parte do resultado anterior), então o número de iterações (189 e 33 para $\lambda = 0{,}02$ e $0{,}2$) e o $J(Q_0)$ impresso diferem dos do `PPC_4.py`, em que cada $\lambda$ parte de $Q = 0$. O resultado final é o mesmo.

## Interpretação dos resultados:

**1. Por que a temperatura de um volume depende das potências vizinhas?**
Porque os volumes trocam calor por condução. A potência aplicada em um volume aquece também seus vizinhos, tornando o sistema acoplado. Matematicamente, $A^{-1}$ é uma matriz cheia.

**2. Por que $\Delta T_{ref}$ e $Q_{ref}$? O que significa aumentar $\lambda$?**
São escalas de referência que tornam os dois termos de $J$ adimensionais e comparáveis, independentes das unidades. Aumentar $\lambda$ dá mais peso à penalização das potências, de modo que a solução usa menos potência e se afasta do perfil desejado.

**3. Por que $-\nabla J$ é direção de descida?**
O gradiente aponta na direção de maior crescimento local de $J$; para um deslocamento pequeno, $J$ varia com $\nabla J^T\Delta Q$, que é negativo quando $\Delta Q = -\alpha\nabla J$ com $\nabla J \neq 0$.

**4. Como a regularização afeta o erro térmico e a intensidade das potências?**
Quanto maior $\lambda$, maior o erro térmico (RMSE de 0,47 K para 13,45 K na tabela) e menor a intensidade das potências ($\|Q\|$ de 5,59 W para 1,98 W). Com $\lambda$ baixo o ajuste é melhor, porém com potências maiores e mais iterações.

**5. Alguma potência ótima foi negativa?**
Sim, principalmente nas extremidades da barra, em todos os $\lambda$ testados. Fisicamente, representam regiões que retiram calor da barra, o que não é possível com resistências elétricas. Seria necessária uma restrição $Q_i \ge 0$ (por exemplo, projetando os valores negativos em zero ou usando um método com restrições), ou resfriamento em tais regiões.

**6. Por que reutilizar Thomas em vez de calcular $A^{-1}$?**
Calcular $A^{-1}$ explicitamente e multiplicar por $b$ tem custo muito maior ($O(n^3)$ para a inversa, $O(n^2)$ por produto) e perde a estrutura esparsa da matriz. O algoritmo de Thomas resolve cada sistema em $O(n)$, e $A$ é utilizada três vezes por iteração (estado, adjunto e passo).

## Validação Metodológica:

O critério de convergência $\|\nabla J\| < 10^{-6}$ foi atingido nos três casos (valores finais de $9{,}9\times10^{-7}$, $9{,}6\times10^{-7}$ e $5{,}7\times10^{-7}$ no `PPC_4.py`), e o gradiente na coluna `grad_J` dos CSV é da ordem de $10^{-7}$. O resultado é simétrico em relação ao centro da barra, como esperado pela simetria do problema e do perfil desejado. O gradiente analítico pode ser conferido contra diferenças finitas centrais pelo bloco de checagem do notebook.

Observação: nos gráficos, a posição $x$ dos volumes é traçada como $i\Delta x$, enquanto os centros dos volumes estão em $(i+0{,}5)\Delta x$ (como usado em $T_d$); isso desloca os gráficos em meio volume.

## Bibliografia:

Instruções do Professor.
