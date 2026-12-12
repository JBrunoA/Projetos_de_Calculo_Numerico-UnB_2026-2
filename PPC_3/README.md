# PPC-3 - Método de Thomas para condução de calor transiente 1D com geração interna
## Resumo

Código que resolve a equação do calor unidimensional transiente, com geração interna de calor, em uma barra (pastilha de urânio de $2{,}54\ cm$). A discretização é feita por diferenças finitas com esquema implícito (Euler implícito), o que resulta, a cada passo de tempo, em um sistema linear **tridiagonal**, resolvido pelo algoritmo de Thomas.

A equação governante é:

$$ \rho C_p \frac{\partial T}{\partial t} = k\frac{\partial^2 T}{\partial x^2} + q $$

com as condições de contorno:

- $x = 0$: parede adiabática (simetria), $\dfrac{\partial T}{\partial x} = 0$;
- $x = L$: convecção com o ambiente, $-k\dfrac{\partial T}{\partial x} = h\,(T - T_\infty)$;
- condição inicial: $T(x,0) = T_0$ uniforme.

onde as variáveis são:

- $T$: Temperatura ($°C$)
- $k$: Condutividade térmica ($W/mK$)
- $\rho$: Massa específica ($kg/m^3$)
- $C_p$: Calor específico ($J/kgK$)
- $q$: Taxa volumétrica de geração interna de calor ($W/m^3$)
- $h$: Coeficiente de convecção ($W/m^2K$)
- $T_\infty$: Temperatura do ambiente ($°C$)

## Discretização

Com $n$ nós igualmente espaçados, $\Delta x = L/(n-1)$, e passo de tempo $\Delta t$, definem-se os números adimensionais:

$$ Fo = \frac{\alpha\,\Delta t}{\Delta x^2}, \quad Bi = \frac{h\,\Delta x}{k}, \quad \alpha = \frac{k}{\rho C_p} $$

Para os nós internos ($0 < i < n-1$) o esquema implícito fornece:

$$ -Fo\,T_{i-1}^{j+1} + (1+2Fo)\,T_i^{j+1} - Fo\,T_{i+1}^{j+1} = T_i^{j} + \frac{q\,\Delta t}{\rho C_p} $$

Para o nó adiabático ($i=0$), usando um nó fantasma por simetria:

$$ (1+2Fo)\,T_0^{j+1} - 2Fo\,T_1^{j+1} = T_0^{j} + \frac{q\,\Delta t}{\rho C_p} $$

Para o nó convectivo ($i=n-1$), usando um nó fantasma com a condição de convecção:

$$ -2Fo\,T_{n-2}^{j+1} + (1+2Fo+2FoBi)\,T_{n-1}^{j+1} = T_{n-1}^{j} + 2FoBi\,T_\infty + \frac{q\,\Delta t}{\rho C_p} $$

Resultando no sistema $A\,\mathbf{T}^{j+1} = \mathbf{b}(\mathbf{T}^{j})$, em que $A$ é tridiagonal e constante no tempo (montada uma única vez).

## Método de Thomas

O algoritmo de Thomas é a eliminação de Gauss aplicada a matrizes tridiagonais, com custo $O(n)$ em vez de $O(n^3)$. Chamando $g$ a diagonal inferior, $f$ a principal e $e$ a superior:

Eliminação progressiva, para $i = 1 \rightarrow n-1$:

$$ m = \frac{g_{i-1}}{f_{i-1}}, \quad f_i = f_i - m\,e_{i-1}, \quad b_i = b_i - m\,b_{i-1} $$

Substituição regressiva:

$$ T_{n-1} = \frac{b_{n-1}}{f_{n-1}}, \quad T_i = \frac{b_i - e_i\,T_{i+1}}{f_i}, \ \text{para}\ i = (n-2) \rightarrow 0 $$

## Dicionário de Variáveis utilizadas:
### Parâmetros físicos
- T_inicial - Temperatura inicial da barra
- T_inf - Temperatura do ambiente
- h - Coeficiente de transferência de calor por convecção
- L - Comprimento da barra
- k - Condutividade térmica do sólido
- q - Taxa de geração interna de calor
- rho - Massa específica do material
- Cp - Calor específico à pressão constante
### Parâmetros numéricos
- n - Número de nós
- tempo - Tempo total de análise
- deltax - Passo espacial
- deltat - Passo de tempo
### Calculadas
- alpha - Difusividade térmica
- Aq - Termo $q/(\rho C_p)$
- Bi - Número de Biot da malha
- Fo - Número de Fourier da malha
### Funções e cálculo principal
- A - Matriz tridiagonal do sistema
- b - Vetor independente do sistema
- e, f, g - Diagonais superior, principal e inferior de A (dentro de Thomas)
- m - Fator de eliminação do método de Thomas
- T - Lista de temperaturas no instante atual
- tempos - Lista de instantes de tempo calculados
- T_hist - Lista com as temperaturas de todos os nós para cada instante
### Plotagem
- T_hist_mid - Temperatura do nó central ao longo do tempo
- t_desejado - Instante escolhido para o mapa de cores
- idx_t - Índice do instante calculado mais próximo de t_desejado
- T_instante - Perfil de temperatura no instante escolhido
- altura, y - Espessura artificial usada apenas para a visualização 2D
- T_2D - Perfil de temperatura repetido na direção y

## Dependências e Bibliotecas:

Foi utilizado o Numpy para cálculo e Matplotlib para geração de gráficos.

## Entradas e Saídas:

As variáveis de entrada são:
- T_inicial, T_inf, h, L, k, q, rho, Cp
- n, tempo, deltat

As de saída são:
- tempos
- T_hist

### Dados de Entrada:

Os dados esperados são apenas as variáveis físicas e numéricas, sendo necessário alterar seus valores no início do código. Foram utilizados valores típicos de uma pastilha de urânio:

| Variável | Valor | Unidade |
|---|---|---|
| T_inicial | 100 | °C |
| T_inf | 25 | °C |
| h | 6000 | W/m²K |
| L | 0,0254 | m |
| k | 27,5 | W/mK |
| q | 100e6 | W/m³ |
| rho | 19050 | kg/m³ |
| Cp | 300 | J/kgK |
| n | 1000 | - |
| tempo | 100 | s |
| deltat | 0,1 | s |

### Dados de Saída:

São criadas as listas de tempo e a matriz com a temperatura de todos os nós para todos os instantes, assim como os gráficos:

- Temperatura do ponto central da barra ao longo do tempo
- Mapa de cores da temperatura da barra em $t = tempo/2$

As figuras geradas estão na pasta `Outputs`.

## Procedimento de Execução:

Rode o código `PPC-3.py` em um ambiente Python (o notebook `Thomas.ipynb` contém o mesmo código dividido em células). Com os parâmetros atuais, a execução leva poucos segundos.

O esquema é implícito, portanto estável para qualquer $\Delta t$. Nos parâmetros utilizados, $Fo \approx 744$.

## Validação Metodológica:

O resultado é preciso para análise, os valores condizem bem com o método analítico.

## Bibliografia:

Instruções do Professor.
