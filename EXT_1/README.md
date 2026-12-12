# EXT-1 - Método de Gauss-Seidel para condução de calor 2D em regime permanente
## Resumo

Código que calcula a distribuição de temperatura em uma placa quadrada em regime permanente, resolvendo a equação de Laplace bidimensional por diferenças finitas e pelo método iterativo de Gauss-Seidel. O código permite escolher o tamanho da malha e a temperatura de cada lado da placa, e compara o número de iterações necessárias para diferentes refinamentos.

A equação governante, sem geração interna e com propriedades constantes, é:

$$ \frac{\partial^2 T}{\partial x^2} + \frac{\partial^2 T}{\partial y^2} = 0 $$

## Discretização

Para uma malha uniforme com $\Delta x = \Delta y$, a discretização por diferenças centrais resulta, para cada nó interno $(i,j)$, em:

$$ 4T_{i,j} - T_{i-1,j} - T_{i+1,j} - T_{i,j-1} - T_{i,j+1} = 0 $$

ou seja, a temperatura de cada nó é a média dos quatro vizinhos. Para $n$ nós internos por direção, a malha completa tem $(n+2)\times(n+2)$ nós, sendo os nós das bordas as condições de contorno (temperatura prescrita).

## Método de Gauss-Seidel

O método resolve o sistema linear gerado de forma iterativa, atualizando cada nó com a equação:

$$ T_{i,j}^{(k+1)} = \frac{T_{i-1,j}^{(k+1)} + T_{i+1,j}^{(k)} + T_{i,j-1}^{(k+1)} + T_{i,j+1}^{(k)}}{4} $$

Os valores já atualizados na varredura atual (vizinhos $(i-1,j)$ e $(i,j-1)$) são usados imediatamente, sem necessidade de guardar uma cópia da malha anterior, como seria no método de Jacobi. O critério de parada é o maior módulo da variação de temperatura entre iterações:

$$ \varepsilon = \max_{i,j}\left|T_{i,j}^{(k+1)} - T_{i,j}^{(k)}\right| < tol $$

## Dicionário de Variáveis utilizadas:
### Função Temp
- n - Número de nós internos por direção
- T_int - Temperatura inicial dos nós internos
- T_inf - Temperatura da borda inferior (não é a temperatura do ambiente)
- T_sup - Temperatura da borda superior
- T_dir - Temperatura da borda direita
- T_esq - Temperatura da borda esquerda
- plotagem - Se True, gera o mapa de cores
- printar - Se True, escreve os resultados no terminal
- T - Matriz $(n+2)\times(n+2)$ de temperaturas
- ite - Contador de iterações
- ite_max - Número máximo de iterações
- tol - Tolerância de convergência
- erro - Maior variação de temperatura na varredura
- T_old - Valor do nó antes da atualização
- dif - Variação do nó atualizado
- n_conv - Variável para controlar o loop
- r - Resíduo da equação discretizada em cada nó
- aten - Maior valor do resíduo (atendimento das equações)
### Comparação de malhas
- n_var - Lista de tamanhos de malha
- ite_var, erro_var, T_var, aten_var - Listas com iterações, erro, temperaturas e atendimento para cada malha

## Dependências e Bibliotecas:

Foi utilizado o Numpy para cálculo e Matplotlib para geração de gráficos.

## Entradas e Saídas:

### Dados de Entrada:

A função `Temp(n, T_int, T_inf, T_sup, T_dir, T_esq, plotagem, printar)` recebe o número de nós internos, a temperatura inicial interna e a temperatura de cada borda. O caso base é $n = 5$, com a borda inferior a $100\ °C$ e todo o resto a $20\ °C$:

```python
T_5, ite_5, erro_5, aten_5 = Temp(5, 20, 100, 20, 20, 20)
```

A linha $i = 0$ da matriz corresponde à borda inferior (o gráfico usa `origin="lower"`).

### Dados de Saída:

A função retorna a matriz `T`, o número de iterações `ite`, o último `erro` e o atendimento das equações `aten`. Com `printar=True` escreve no terminal a matriz de temperaturas, e com `plotagem=True` gera o mapa de cores. Os mapas das três malhas estão na pasta `Outputs`.

## Resultados:

Para a malha de $n = 5$, as temperaturas obtidas convergem com erro final de $8{,}5\times10^{-7}$. Número de iterações necessárias com $tol = 10^{-6}$:

| Malha (n) | Iterações |
|---|---|
| 5 | 55 |
| 10 | 177 |
| 20 | 597 |

O número de iterações cresce aproximadamente com o quadrado de $n$ (cada vez que $n$ dobra, as iterações são multiplicadas por cerca de 3,3).

## Procedimento de Execução:

Rode `PPC-Extra.py` em um ambiente Python. O notebook `PPC-Extra_Gauss_Siedel.ipynb` contém o desenvolvimento do código e a versão final em forma de função.

## Validação Metodológica:

Para o caso base (borda inferior a $100\ °C$ e demais bordas a $20\ °C$), por superposição e simetria, o nó central da placa deve ter $20 + (100-20)/4 = 40\ °C$. O código obtém $39{,}99999745\ °C$ no nó central ($i = j = 3$ para $n = 5$), em concordância com o valor esperado.

**Pontos pendentes no código atual:**

- **Nó central impresso.** O código usa `n_cent = round((n+2)/2)`, que para $n = 5$ resulta no índice 4 e imprime $T(4,4) = 29{,}70\ °C$, que não é o nó central. O nó central é o índice 3 ($40{,}00\ °C$). Para $n$ par (10 e 20) não existe nó central exato.
- **Atendimento das equações.** O cálculo de `r` percorre `range(n)` a partir do índice 0, incluindo nós de contorno e usando o índice $-1$ do Python (que dá a volta na matriz), além de usar o máximo sem módulo. Por isso retorna $160$ em vez de um valor próximo de zero. Restringindo o laço aos nós internos (`range(1, n+1)`) e usando o módulo, o maior resíduo é de $1{,}7\times10^{-6}$ para $n = 5$, coerente com a tolerância.
- **Bordas superior e direita.** A atribuição usa `T[n+2][j]` e `T[i][n+2]`, índices fora da matriz (o último índice é `n+1`). Só funciona enquanto `T_sup` e `T_dir` forem iguais a `T_int`; caso contrário ocorre `IndexError`.

## Questões rápidas:

**a)** As temperaturas das bordas não são atualizadas, pois são as condições de contorno do problema e devem permanecer fixas.

**b)** O método de Gauss-Seidel é mais direto: usa imediatamente os valores já atualizados, sem precisar de uma matriz auxiliar para guardar a iteração anterior.

**c)** Quanto mais refinada a malha, maior o número de iterações para convergir, pois há mais nós e a informação das bordas precisa se propagar por mais pontos (55, 177 e 597 iterações para $n = 5, 10$ e $20$).

## Bibliografia:

Instruções do Professor.
