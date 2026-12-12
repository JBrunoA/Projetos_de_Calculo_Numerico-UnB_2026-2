import numpy as np
import matplotlib.pyplot as plt

#Função principal
def Temp(n, T_int, T_inf, T_sup, T_dir, T_esq, plotagem=True, printar=True):
    #número de nós internos

    #Criação de uma matriz T (n+2)x(nx2) -------------
    #Todos internos terão 20 °C
    T = []
    for i in range(n+2):
        t = []
        for j in range(n+2):
            t.append(T_int)
        T.append(t)

    #Alteração dos valores do contorno
    #Todos da borta inferior
    if T_inf != T_int:
        for j in range(n+2):
            T[0][j] = T_inf
    #Todos da borta superior
    if T_sup != T_int:
        for j in range(n+2):
            T[n+2][j] = T_sup
    #Todos da borta esquerda
    if T_esq != T_int:
        for i in range(n+2):
            T[i][0] = T_esq
    #Todos da borta direita
    if T_dir != T_int:
        for i in range(n+2):
            T[i][n+2] = T_dir

    #Variáveis da iteração
    ite = 0         #contador de iterações
    #Variáveis máximas
    ite_max = 100000
    tol = 1e-6

    #loop principal
    n_conv = False  #enquanto não convergir será dado como falso
    while n_conv == False:
        erro = 0
        for j in range(1, n+1):     #Só queremos os pontos internos, deixando de lado as parede
            for i in range(1, n+1):
                T_old = T[i][j]
                #Equação para discretização dos nós
                T[i][j] = (T[i-1][j]+T[i+1][j] + T[i][j-1]+T[i][j+1])/4

                #Diferença e erro calculados
                dif = np.abs(T[i][j]-T_old)
                erro = max([erro, dif])

        #Checagem dos resultados
        #Checa iterações
        if ite == ite_max:
            print('Não convergiu dentro das iterações máximas')
            n_conv = True
        #Caso o erro seja baixo, vai parar a contagem
        if erro < tol:
            break
        ite+=1

    if printar == True:
        #print de checagem de T
        print(f'Erro encontrado: {erro}')
        print(f'T na iteração {ite}:')
        for x in range(len(T)):
            print([f'{num:.2f}' for num in T[x]])
        print('----------')

        #Valor do nó central
        #coordenadas do ponto:
        n_cent = round((n+2)/2)
        print(f'Temperatura no ponto T({n_cent},{n_cent}): {T[n_cent][n_cent]:.2f}')
        print('----------')

    if plotagem == True:
        #plotagem de mapa de cores
        plt.figure()
        plt.imshow(T, extent=[0, n+2, 0, n+2], origin="lower")
        plt.colorbar(label='Temperatura')
        plt.show()

    #Atendimento das equações
    r = []
    for i in range(n):
        r_i = []
        for j in range(n):
            r_i.append(4*T[i][j] - (T[i-1][j]+T[i+1][j] + T[i][j-1]+T[i][j+1]))
        r.append(r_i)
    
    r_max = []  #lista de maior valor para cada linha de r
    for i in range(n):
        r_max.append(max(r[i]))
    
    aten = max(r_max)


    return T, ite, erro, aten

#-------------------------------------------------------------

#APRESENTAR RESULTADOS
    
#Para o caso base de n = 5
T_5, ite_5, erro_5, aten_5 = Temp(5, 20, 100, 20, 20, 20)


#Comparação entre diferentes tamanhos de matriz
n_var = [5, 10, 20]
#Lista de valores encontrados em cada iteração
ite_var = []
erro_var = []
T_var = []
aten_var = []
for n in n_var:
    t, it, er, at,  = Temp(n, 20, 100, 20, 20, 20, True, False) #Variáveis temporárias para adicionar às listas
    ite_var.append(it)
    erro_var.append(er)
    T_var.append(t)
    aten_var.append(at)

#Comparação de valores
for i in range(len(n_var)):
    print(f'Iterações necessárias para malha {n_var[i]}: {ite_var[i]} iterações')
    print(f'Atendimento das equações para malha {n_var[i]}: max|r(i,j)| = {aten_var[i]}')
    print()


#QUESTÕES RÁPIDAS
# a) As temperaturas nas bordas não sao atualizadas por serem as condições de contorno do problema e, portanto, devem ser mantidas fixas

# b) Gauss siedel é mais direto, alterando diretamente os valores, sem requerer um passo a mais para fazê-lo

# c) Quanto mais é refinada a malha, maior é o número de iterações requeridas para convergência devido as matrizes de malha serem maiores,
# resultando em mais nós para convergir.

    
