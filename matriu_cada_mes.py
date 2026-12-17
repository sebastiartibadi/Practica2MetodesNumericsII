import numpy as np
import matplotlib.pyplot as plt
import ast


file = open("r_RK-4_0001.txt","r")
r = np.array(ast.literal_eval(str(file.read())))*152.100 * 10**9
file.close()

file = open("theta_RK-4_0001.txt","r")
th = np.array(ast.literal_eval(str(file.read())))
file.close()


N = len(r) # Numero de punts
T = 365.256 * 24 * 3600 # Volta al sol (s)

epsilon = np.radians(23.43578) # Inclinació Terra (rad)

omega = 2*np.pi / (23.9344696*60*60) # Rotació Terra (rad/s)
t = np.linspace(0, T, N)
Omega = omega * t


# Vector posició Sol (1 any sencer)

sx = r*(-np.cos(th)*np.cos(epsilon)*np.cos(Omega)- np.sin(th)*np.sin(Omega))

sy = r*(np.cos(th)*np.cos(epsilon)*np.sin(Omega)- np.sin(th)*np.cos(Omega))

sz = r*np.cos(th)*np.sin(epsilon)

si = np.column_stack((sx, sy, sz))


# Coordenades Facultat de Física

lat = np.radians(41.501096)
lon = np.radians(2.109157)


# Vectors locals

e_E = np.array([-np.sin(lon),np.cos(lon),0]) # Est

e_N = np.array([-np.sin(lat)*np.cos(lon),-np.sin(lat)*np.sin(lon),np.cos(lat)]) # Nord

e_Z = np.array([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]) # Zenit


# Projecció

s_E = np.dot(si, e_E)
s_N = np.dot(si, e_N)
s_Z = np.dot(si, e_Z)

s = np.column_stack((s_E,s_N,s_Z))

h = np.degrees(np.arctan2(s_Z,np.sqrt(s_E**2 + s_N**2)))


# Dividim els vectors en 12 mesos

s_mes = np.array_split(s, 12)
h_mes = np.array_split(h, 12)

mesos = ["Jul", "Ago", "Set", "Oct", "Nov", "Des",
         "Gen", "Feb", "Mar", "Abr", "Mai", "Jun"]


# Vector normal a la placa

def n(th, ph): return([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])

th = np.linspace(0,np.pi/2,50)
ph = np.linspace(0,2*np.pi,50)


# Constants

sigma = 5.670400*10**-8 # Constant Stefan-Boltzmann
Ts = 5772 # K
R = 695700 *10**3 # m
A = 2 # m^2
S = sigma*(Ts**4)*(R**2)

rendiment = 0.2


# Angles i energies òptimes mensuals

tho = []
pho = []
ETo = []


for i in range(12):

    s_dia = s_mes[i][h_mes[i] >= 0]

    s_dia_n = []

    for j in range(len(s_dia)):
        s_dia_n.append(s_dia[j]/np.linalg.norm(s_dia[j]))

    s_dia_n = np.array(s_dia_n)

    angles = []

    for thi in th:
        for phi in ph:

            v = np.dot(s_dia_n, n(thi, phi)) # Cosinus angle incidència
            v = np.maximum(v, 0)

            I = (S*v/np.linalg.norm(s_dia, axis=1)**2)

            ET = rendiment*np.sum(I)*A*t[1]/(3600*1000) # kWh

            punt = [np.degrees(thi), np.degrees(phi), ET]
            angles.append(punt)

    angles = np.array(angles)

    indexImax = np.argmax(angles[:,2])

    tho.append(angles[indexImax][0])
    pho.append(angles[indexImax][1])
    ETo.append(angles[indexImax][2])

    print(f"Mes: {mesos[i]}")
    print(f"Theta òptim: {tho[i]} graus")
    print(f"Phi òptim: {pho[i]} graus")
    print(f"Energia total: {ETo[i]} kWh")
    print()


print(f"Energia total anual: {np.sum(ETo)} kWh")


# Inclinació òptima mensual

plt.plot(mesos, tho, marker="o")

plt.xlabel("Mes")
plt.ylabel(r"$\theta$ (°)")
plt.title("Inclinació òptima mensual")
plt.grid()

plt.show()


# Orientació òptima mensual

plt.plot(mesos, pho, marker="o")

plt.xlabel("Mes")
plt.ylabel(r"$\phi$ (°)")
plt.title("Orientació òptima mensual")
plt.grid()

plt.show()


# Energia produïda mensualment

plt.bar(mesos, ETo)

plt.xlabel("Mes")
plt.ylabel("Energia generada (kWh)")
plt.title("Energia generada mensualment")

plt.show()