import numpy as np
import matplotlib.pyplot as plt

#Funções criadas para o programa

#Função para método de Thomas
def Thomas(A, b):
    b = b.copy()
    #Tamanho da matriz
    n = len(b)

    #coletar e, f, g
    e = []      #Diagonal superior
    f = []      #Diagonal principal
    g = []      #Diagonal inferior

    #Coletar os valores
    for i in range(n):
        f.append(A[i][i])
        if i < n-1:
            e.append(A[i][i+1])
        if i > 0:
            g.append(A[i][i-1])

    #Eliminação progressiva
    for i in range(1, n):
        m = g[i-1] / f[i-1]
        f[i] = f[i] - m * e[i-1]
        b[i] = b[i] - m * b[i-1]

    T = [None]*n    #Cria uma lista vazia

    T[n-1] = b[n-1]/f[n-1]  #Valor da última temperatura
    #Substituição das temperaturas
    for i in range(n-2, -1, -1):
        T[i] = (b[i] - e[i]*T[i+1])/f[i]

    return T

#Criação da matriz A com as condições dadas
def A_criar(n):
    A = []
    for i in range(n):
        A_p = [0]*n     #Criando uma lista populada por zeros
        for j in range(n):
            #Para a diagonal principal
            if i == j:      
                if i == n-1:    #Caso seja o último valor
                    A_p[j] = 1+2*Fo+2*Fo*Bi
                else:           #Para todos os outros
                    A_p[j] = 1+2*Fo

            #Para a diagonal superior
            elif j == i+1:  
                if i == 0:      #Caso seja a primeira linha
                    A_p[j] = -2*Fo
                else:
                    A_p[j] = -Fo

            #Para a diagonal interior
            elif j == i-1:
                if i == n-1:    #Caso seja a última linha
                    A_p[j] = -2*Fo
                else:
                    A_p[j] = -Fo
        A.append(A_p)
    return A

#Criação do vetor b com as condições dadas
def b_criar(n, T):
    b = []
    for i in range(n):
        if i == n-1:    #Caso seja o último valor da lista
            b.append(T[i]+Fo*(2*Bi*T_inf+(q*deltax**2)/k))
        else:
            b.append(T[i]+Aq)   #Para todos os outros valores
    return b

#---------------------------------------------------------------------------------------------

#Foram utilizado valores de coeficiênte para uma barra de Urânio utilizada em uma usina, 2,54 cm é uma pastilha de urânio
# Parâmetros iniciais
T_inicial = 100      #Temperatura inicial do corpo (°C)
T_inf = 25          #Temperatura do ambiente (°C)
h = 6000              #Coeficiente de transferência de calor por convecção (W/m²K)
L = 0.0254               #Comprimento do corpo (m)
k = 27.5              #Condutividade térmica do solido (W/mK)

q = 100e6             #Taxa de geração interna de calor (W/m³)
rho = 19050           #Massa específica do material (kg/m³)
Cp = 300              #Calor específico à pressão constante (J/kgK) 

# Constantes para rodar
n = 1000               #Número de nós
tempo = 100         #Tempo de análise (s)
deltax = L/(n-1)        #Delta de x
deltat = 0.1        #Delta de t

# Coeficientes calculados
alpha = k/(rho*Cp)          #Difusividade térmica do material (m²/s)
Aq = q/(rho*Cp)
Bi = h*deltax/k          #Número de Biot
Fo = alpha*deltat/deltax**2

#Código Principal
tempos = []     #lista de tempo corrido para print
T_hist = []     #lista de conjunto de temperatura nos pontos para cada ponto no tempo
A = A_criar(n)

#Para cada passo te tempo será calculado o valor de T baseado nos valores anteriores, salvando a lista de valores anteriores
for i in range(int(tempo/deltat)):
    t = i*deltat    #Instante de tempo

    if i == 0:  #Lista de temperatura inicial
        T = [T_inicial]*n   

    else:
        b = b_criar(n, T)   #Valores novos de b, baseados na temperatura do tempo anterior
        T = Thomas(A, b)    #Nova temperatura com os valores novos de b
    T_hist.append(T)
    tempos.append(t)    


#-------------------------------------------------
#Plotagem gráfica do caso

#Plotagem de um ponto no meio da barra ao longo do tempo
T_hist_mid = [] #Lista de temperatura no ponto central
for i in range(len(T_hist)):
    T_hist_mid.append(T_hist[i][int(n/2)])

plt.figure()
plt.plot(tempos, T_hist_mid)
plt.title('Temperatura no ponto central da barra ao longo do tempo')
plt.ylabel('Temperatura ($°C$)')
plt.xlabel('Tempo (s)')
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()

# Instante que deseja visualizar
t_desejado = tempo/2

tempos = np.array(tempos)
T_hist = np.array(T_hist)

# Encontrar o instante calculado mais próximo
idx_t = np.argmin(np.abs(tempos - t_desejado))

# Temperaturas ao longo da barra nesse instante
T_instante = T_hist[idx_t, :]

# Criar uma espessura apenas para visualização
altura = 1
y = np.linspace(0, altura, 20)

# Repetir o perfil de temperatura na direção y
T_2D = np.tile(T_instante, (len(y), 1))

# Criar o gráfico
plt.figure(figsize=(12, 3))

plt.imshow(
    T_2D,
    extent=[0, L, 0, altura],
    origin='lower',
    aspect='auto',
    cmap='inferno',
    vmin=min(T_instante),
    vmax=max(T_instante)
)

plt.colorbar(label='Temperatura (°C)')
plt.xlabel('Comprimento da barra, x (m)')
plt.title(
    f'Temperatura da barra em t = {tempos[idx_t]:.2f} s')
plt.yticks([])
plt.tight_layout()
plt.show()