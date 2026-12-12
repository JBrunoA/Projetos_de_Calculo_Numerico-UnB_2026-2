import numpy as np
import pandas as pd
import math as mt
import matplotlib.pyplot as plt

#Função para método de Thomas
def Thomas(A, b, n):
    b = b.copy()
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
def A_criar(G, C, n):
    A = []
    for i in range(n):
        A_p = [0]*n     #Criando uma lista populada por zeros
        for j in range(n):
            #Para a diagonal principal
            if i == j:      
                if i == 0 or i == n-1:    #Caso seja o primeiro e último valor
                    A_p[j] = (G + C)
                else:           #Para todos os outros
                    A_p[j] = (2*G + C)

            #Para a diagonal superior
            elif j == i+1 or j == i-1:
                A_p[j] = -G

        A.append(A_p)
    return A

#Criação do vetor b com as condições dadas
def b_criar(Q, C, Tinf, n):
    b = []
    for i in range(n):
        b.append(Q[i] + C*Tinf)   #Para todos os valores
    return b

def J_simp(Q, r, DeltaTref, Qref, lamb, n):
    rtr = 0
    QtQ = 0
    for i in range(n):
        rtr += r[i]**2
        QtQ += Q[i]**2
    J = rtr/(2*DeltaTref**2) + lamb*QtQ/(2*Qref**2)
    return J

def J_calc(Q, A):
    b = b_criar(Q, C, Tinf, n)
    T = Thomas(A, b, n)
    r = [T[i] - Td[i] for i in range(n)]
    return J_simp(Q, r, DeltaTref, Qref, lamb, n)

#Função de otimização
def Oimizacao_multidimensional(G, C, Tinf, n, lamb):
    #Vetores iniciais
    Q = [0]*n               #Calor inicial
    norma = 1
    ite = 0
    #Histórico de J para análise
    Jhist = []
    while norma > tol and ite < maxite:
        #Montagem das matrizes e vetores para cálculo
        A = A_criar(G, C, n)
        b = b_criar(Q, C, Tinf, n)
        T = Thomas(A, b, n)

        #Cálculo do vetor R
        r = [T[i]-Td[i] for i in range(n)]

        #Salvar o valor original
        if ite == 0:
            J = J_calc(Q, A)
            Jog = J
            Jhist.append(Jog)

        #Cálculo do vetor auxiliar p
        bp = [i/(DeltaTref**2) for i in r]

        p = Thomas(A, bp, n)

        #cálculo do gradiente da função objetivo
        gradJ = [p[i] + (lamb*Q[i]/(Qref**2)) for i in range(n)]

        checkgradJ = []
        epsilon = 1e-5

        # for j in range(n):
        #     Qp = Q.copy(); Qp[j] += epsilon
        #     Qm = Q.copy(); Qm[j] -= epsilon
        #     checkgradJ.append((J_calc(Qp) - J_calc(Qm)) / (2*epsilon))

        #Vetor auxiliar
        z = Thomas(A, gradJ, n)

        #Passo ótimo
        gtg = 0
        ztz = 0
        for i in range(n):
            gtg += gradJ[i]**2
            ztz += z[i]**2

        #Calculo de alpha
        a = gtg/((ztz/DeltaTref**2)+(lamb/Qref**2)*gtg)

        #Passagem de Q para o novo valor calculado pela iteração
        for i in range(n):
            Q[i] = Q[i]-a*gradJ[i]

        #Função de otimização
        J = J_calc(Q, A)

        #Adicionar ao histórico
        Jhist.append(J)


        #Cálculo da norma do grad e Q
        norma = 0
        normaQ = 0
        for i in range(n):
            normaQ += Q[i]**2
            norma += gradJ[i]**2
        norma = np.sqrt(norma)
        normaQ = np.sqrt(normaQ)

        ite += 1

    return T, Q, J, Jog, r, gradJ, ite, norma, normaQ, Jhist

#Dados Preliminares
L = 0.30        #Comprimento da barra (m)
k = 50          #Condutividade térmica (W/(m K))
Ac = 1e-4       #Área da seção transversal (m**2)
P = 0.040       #Perímetro da seção (m)
h = 20          #Coeficiente convectivo lateral (W/(m**2 K))
Tinf = 25       #Temperatura ambiente (°C)
n = 20          #Número de volumes/aquecedores (-)
DeltaTref = 60  #Escala de temperatura (K)
Qref = 1        #Escala de potência (W)
lamb_list = [0.001]#, 0.02, 0.2]      #Peso da penalização (-)
maxite = 10000
tol = 1e-6

#Dados calculados
Dx = L/n
G = (k*Ac)/Dx   #Condutância entre volumes
C = h*P*Dx

#Distribuição de temperatura desejado
Td = [Tinf + (60*mt.exp(-((((i + 0.5) * Dx) - L/2)/(0.20*L))**2)) for i in range(n)]

#Lista para histórico J global (variação de lambda)
JhistGlob = []

for lamb in lamb_list:
    #Valores calculados pela função de otimização
    T, Q, J, Jog, r, gradJ, ite, norma, normaQ, Jhist = Oimizacao_multidimensional(G, C, Tinf, n, lamb)
    
    #Salvar o valor de J para o histórico global
    JhistGlob.append(J)

    #Erro quadrático médio 
    ET = 0
    for i in range(n):
        ET += r[i]**2
    ET = ET/n
    ET = np.sqrt(ET)

    #Criar um dataframe do pandas para os dados.
    dados = {
        'T': T,
        'Q': Q,
        'grad_J': gradJ,
    }

    #Salvamento de dados, por favor colocar onde os dados devem ser salvos
    fim = pd.DataFrame(dados)
    fim.to_csv(f'/run/media/caveira-de-cartola/RESPOSTA-42/Códigos/codes_calc/PPC-4/dados_{lamb}.csv', index=False, sep=';', encoding='utf-8-sig')


    #Printar resultados
    print('---------------------------------------')
    print('Resultados  obtidos')
    print('---------------------------------------')

    print('Iterações:', ite)
    print(f'norma do erro: {norma:12.4}')
    print(f'J(Q0): {Jog:12.4f}')
    print(f'J(Q): {J:12.4f}')
    print(f'Erro quadrático médio da Temperatura (ET):{ET:12.4}')
    print(f'Norma das potências ||Q||:{normaQ:12.4}')
    print(f'Q otimizado:')
    for i in range(n):
        print(f'{Q[i]:12.4}')

    #Geração gráfica
    itehist = list(range(ite+1))

    plt.figure()
    plt.plot(itehist, Jhist)
    plt.title(f'Valor da função objetivo J(Q) por iteração para $\\lambda = {lamb}$')
    plt.ylabel('Valor da função objetivo J(Q)')
    plt.xlabel('Número de iterações')
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.show()

    x = []
    for i in range(n):
        x.append(Dx*i)
    plt.figure()
    plt.plot(x, T, label = 'Temperatura calculada')
    plt.plot(x, Td, label = 'Temperatura desejada')
    plt.legend()
    plt.ylabel('Temperatura (°C)')
    plt.xlabel('Comprimento x (m)')
    plt.title(f'Temperatura da barra ao longo de x para $\\lambda = {lamb}$')
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.show()

    plt.figure()
    plt.plot(x, Q, label = 'Potência calculada')
    plt.legend()
    plt.ylabel('Potência (W)')
    plt.xlabel('Comprimento x (m)')
    plt.title(f'Potência na barra ao longo de x para $\\lambda = {lamb}$')
    plt.grid(True, linestyle='--', alpha=0.5)
    plt.show()



    #Mapa da barra
    # Criar uma espessura apenas para visualização
    altura = 1  # m
    y = np.linspace(0, altura, 20)

    # Repetir o perfil de temperatura na direção y
    T_2D = np.tile(T, (len(y), 1))
    Td_2D = np.tile(Td, (len(y), 1))

    # Criar o gráfico
    plt.figure(figsize=(12, 3))

    plt.imshow(
        T_2D,
        extent=[0, L, 0, altura],
        origin='lower',
        aspect='auto',
        cmap='inferno',
        # vmin=T_inf,
        # vmax=T_inicial
    )

    plt.colorbar(label='Temperatura (°C)')
    plt.xlabel('Comprimento da barra, L (m)')
    plt.title(
        f'Temperatura da barra para $\\lambda = {lamb}$')

    # A espessura é apenas ilustrativa
    plt.yticks([])
    plt.tight_layout()
    plt.show()

#Plot da comparação de J para cada lambda
plt.figure()
plt.plot(lamb_list, JhistGlob)
plt.ylabel('Função objetivo J(Q)')
plt.xlabel('Lambda $\\lambda$')
plt.title(f'Valor de J(Q) para cada valor de $\\lambda$')
plt.grid(True, linestyle='--', alpha=0.5)
plt.show()


#--------------------------------------------------------
#Interpretação de resultados

#1. Por que a temperatura de um volume depende também das potências aplicadas nos volumes vizinhos?

# A potência aplicada em um volume irá transferir energia para seus vizinhos, os aquecendo e resultando em um sistema que deve ser 
# interdependente entre os seus pontos.

#2. Por que introduzimos ∆Tref e Qref ? O que significa aumentar λ?

# Ambos foram introduzidos como escalas de referência para que seja possível trabalhar com valores adimensionais, simplificando a análise
# e a universalizando, também sendo possível que todos os cálculos sejam normalizados em uma escala que independa da temperatura real.
# Aumentar λ aumenta a "inércia" da solução, a variação de Q para cada iteração é maior quanto menor é λ, como resultado, aumentar esse 
# valor resulta em menor variação e resultados mais distântes do desejado.

#3. Por que a direção −∇J é uma direção de descida, quando o gradiente é não nulo?

# A direção de descida é dada por −∇J pelo gradiente ser o quanto a função varia no espaço, utilizar esse valor como parâmetro para encontrar
# qual direção deve ser utilizada para as iterações, permite que o cálculo encontre um caminho para a solução mais rápido que chutar valores não
# relacionados com a função.

#4. Como a regularização afeta o erro térmico e a intensidade das potências?

# A regularização vai afetar o peso da variação da resposta, como resultado quanto maior o termo, maior é o erro térmico e menor é a intensidade
# das potências, se a regularização for baixa, o resultado é mais extremo e com uma aproximação maior, entretanto requerendo mais iterações.

#5. Alguma potência ótima foi negativa? Qual a interpretação física e que restrição 
# seria necessária em um sistema composto somente por resistências elétricas?

# Houveram resistências negativas, principalmente para as pontas da barra. As potências negativs fisicamente representam regições de troca de 
# calor da barra que retiram temperatura, seria necessário criar uma restrição impedindo valores negativos e, para cada solução que encontre pontos
# negativos, os considere como zero, ou que procure calcular esses pontos como pontos de convecção para retirada de calor.

#6. Por que reutilizar o algoritmo de Thomas é mais apropriado do que calcular explicitamente A^−1 ?

# Calcular explicitamente A^⁻1 e depois multiplicar com o vetor de soluções, normalmente chamado de b, requer custo computacional maior do que
# simplesmente utilizar do algoritmo de Thomas para calcular diretamente, devido à natureza diagonal da matriz.