import numpy as np
import matplotlib.pyplot as plt
import pandas as pd
import ast
from pathlib import Path


# Font dels gràfics (Times New Roman)
plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman"]
plt.rcParams["mathtext.fontset"] = "stix"

# Mida de text pel LaTeX
plt.rcParams.update({
    # Marges
    "figure.subplot.left": 0.087,
    "figure.subplot.bottom": 0.086,
    "figure.subplot.right": 0.988,
    "figure.subplot.top": 0.940,
    "figure.subplot.wspace": 0.2,
    "figure.subplot.hspace": 0.2,

    # Mida de les fonts
    "font.size": 16,
    "axes.labelsize": 24,
    "axes.titlesize": 24,
    "xtick.labelsize": 15,
    "ytick.labelsize": 15,
    "legend.fontsize": 22,
})



# CONSTANTS
# Constants inicials
G = 6.67430*10**(-11) # m3/(kg*s2)
M = 1.989*10**30 # kg
ri = 152.100 * 10**9 # m
t0 = (ri**3/(G*M))**(1/2)

# Constants físiques
sigma = 5.670400*10**-8 # Constant Stefan-Boltzmann
Ts = 5772 # Temperatura Sol (K)
Rs = 695700*10**3 # Radi Sol (m)
A_panell = 2 # Àrea Placa (m^2)
rendiment = 0.2 # Rendiment Placa


# LLEGIR L’ÒRBITA RK-4 ∆t = 0.0001
directori = Path(__file__).resolve().parent

with open(directori / "r_RK-4_0001.txt","r") as file:
    r = np.array(ast.literal_eval(file.read()))*ri

with open(directori / "theta_RK-4_0001.txt","r") as file:
    th = np.array(ast.literal_eval(file.read()))

if len(r) != len(th):
    raise ValueError("Els fitxers r i theta han de tenir la mateixa longitud.")


# POSICIÓ DEL SOL: coordenades i canvi de referència

# Coordenades Facultat de Física
lat = np.radians(41.501096)
lon = np.radians(2.109157)


N = len(r)
t = np.arange(N)*0.0001*t0

epsilon = np.radians(23.43578) # Inclinació Terra
omega = 2*np.pi/(23.9344696*60*60) # Rotació Terra
Omega = omega*t

# Vector posició Sol
sx = r*(-np.cos(th)*np.cos(epsilon)*np.cos(Omega)-np.sin(th)*np.sin(Omega))
sy = r*(np.cos(th)*np.cos(epsilon)*np.sin(Omega)-np.sin(th)*np.cos(Omega))
sz = r*np.cos(th)*np.sin(epsilon)

s = np.column_stack((sx, sy, sz))


# Vectors locals
e_E = np.array([-np.sin(lon),np.cos(lon),0])
e_N = np.array([-np.sin(lat)*np.cos(lon),-np.sin(lat)*np.sin(lon),np.cos(lat)])
e_Z = np.array([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)])

# Projeccions
s_E = np.dot(s, e_E)
s_N = np.dot(s, e_N)
s_Z = np.dot(s, e_Z)

# Elevació i azimut
h = np.degrees(np.arctan2(s_Z,np.sqrt(s_E**2+s_N**2)))
A = np.degrees(np.arctan2(s_E,s_N)) % 360


# ENERGIA SOLAR: PLACA ESTÀTICA

# Orientació de la placa

# Vectors locals (Est, Nord, Zenit)
s_l = np.column_stack((s_E,s_N,s_Z))

# Punts de dia (sol per sobre l'horitzó --> h >= 0)
s_dia = s_l[h >= 0]

# Constant Intensitat normalitzada
I0 = np.linalg.norm(s_dia, axis=1)
Ii = sigma*Ts**4*Rs**2 /I0**2

# S_dia normalitzat
s_dia_n = []
for i in range(len(s_dia)): s_dia_n.append(s_dia[i]/np.linalg.norm(s_dia[i]))

s_dia_n = np.array(s_dia_n)

# Vector normal al panell
def n(th, ph): return np.array([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])

th = np.linspace(0,np.pi/2,50) # Agafem 50 punts theta
ph = np.linspace(0,2*np.pi,50) # Agafem 50 punts theta


angles = []

for thi in th:
    for phi in ph:
        v = np.maximum(np.dot(s_dia_n,n(thi,phi)),0) # Cosinus de l'angle incidencia
        I = Ii*v
        Imax = np.minimum(I,1000) # Limitar a 1000 W/m^2
        ET = rendiment*np.sum(Imax)*A_panell*t[1]/(3600*1000) # kWh
        angles.append([np.degrees(thi),np.degrees(phi),ET])

angles = np.array(angles)

indexImax = np.argmax(angles[:,2])
tho, pho, ETmax = angles[indexImax]


# ENERGIA SOLAR: DOS CANVIS D’INCLINACIÓ L’ANY

# Divisió de l'any en 12 mesos
s_mes = np.array_split(s_l,12)
h_mes = np.array_split(h,12)

ph_sud = 3*np.pi/2 # Orientació fixa cap al sud

# Matriu de 0 12 columnes (mesos) per a cada inclinacio
E_mes = np.zeros((12,len(th)))

# Omple matriu amb produccio energia de cada mes en cada inclinació theta (50 valors)
for mes in range(12):

    s_dia_mes = s_mes[mes][h_mes[mes]>=0]
    I0_mes = np.linalg.norm(s_dia_mes,axis=1)
    s_dia_n_mes = s_dia_mes/I0_mes[:,None] # [:,None] afageix dimensio per dividir per la norma
    Ii_mes = sigma*Ts**4*Rs**2/I0_mes**2

    for k in range(len(th)):

        v = np.maximum(np.dot(s_dia_n_mes,n(th[k],ph_sud)),0)
        Imax = np.minimum(Ii_mes*v,1000)
        ET = rendiment*np.sum(Imax)*A_panell*t[1]/(3600*1000) #kWh

        E_mes[mes,k] = ET


combinacions = []

for i in range(12):
    for j in range(i+1,12):

        # Primer periode
        E1 = np.sum(E_mes[i:j],axis=0)

        # Segon periode
        E2 = np.sum(E_mes[j:],axis=0) + np.sum(E_mes[:i],axis=0)

        # Índexs òptims
        index1 = np.argmax(E1)
        index2 = np.argmax(E2)

        # Inclinacions òptimes
        theta1 = np.degrees(th[index1])
        theta2 = np.degrees(th[index2])

        # Energia total
        ET = E1[index1] + E2[index2]

        combinacions.append([i,j,theta1,theta2,ET])

combinacions = np.array(combinacions)

# Combinació òptima
indexImax = np.argmax(combinacions[:,4])

i = int(combinacions[indexImax][0])
j = int(combinacions[indexImax][1])

# 2 Canvis inclinacio
theta1 = combinacions[indexImax][2]
theta2 = combinacions[indexImax][3]

# Energia Total
ET_dos_canvis = combinacions[indexImax][4]


# CONSUM ENERGÈTIC


# Llegir el fitxer CSV local (no necessita cap token).
ruta_csv = Path(__file__).resolve().parent / "curva_carga_horaria_simulacio.csv"
dades = pd.read_csv(ruta_csv,sep=";",decimal=",")

hores = np.array(dades["Hora"])
consum = np.array(dades["AE_kWh"])

if len(consum) != 8760:
    raise ValueError("El CSV ha de contenir 8760 hores de consum.")


consum_hora = []

for i in range(1,25):
  E = 0
  for j in range(len(hores)):
    if hores[j] == i:
      E += consum[j]
  consum_hora.append(E)


consum_hora = np.array(consum_hora)


# NOMBRE DE PLAQUES

E_consum = np.sum(consum_hora)

# Criteri del notebook: nombre de plaques a partir de dos canvis anuals.
# La producció horària posterior correspon a la placa estàtica (tho, pho).

N_plaques = int(round(E_consum/ET_dos_canvis)) #arrodoneix en int

print(f"Nombre de plaques = {N_plaques}")


# POTÈNCIA GENERADA

# S normalitzat
s_l_n = s_l/np.linalg.norm(s_l,axis=1)[:,None]

# Irradiància solar
Ii = sigma*Ts**4*Rs**2/r**2

v = np.maximum(np.dot(s_l_n,n(np.radians(tho),np.radians(pho))),0) # Cosinus

# Irradiància sobre la placa
I = np.minimum(Ii*v,1000)
I[h < 0] = 0 #Eliminar totes les contribucions (negatives) d'intensitat a la nit

# Potència de totes les plaques (array de cada potencia a cada t discretitzat de 8 min.) en (W)
P = N_plaques*rendiment*A_panell*I


# INTERPOLACIÓ LINEAL DE LA POTÈNCIA

# INTERPOLACIÓ

t_hores = np.arange(8761)*3600 # array d'hores 1 any (necessitem 1 punt més que hores 8760 intervals (h) --> 8761 punts)

if t[-1] < t_hores[-1]:
    raise ValueError("Les dades de RK4 no cobreixen les 8760 hores de la simulació.")

P_hores = np.interp(t_hores,t,P) # Interpolació lineal P a cada hora

# np.interp(): Tenim P(t) discretitzat cada 8 min, al fer la interpolació obtenim P_hores(t_hores) discretitzat cada 1h exacta


# INTEGRACIÓ HORÀRIA PER TRAPEZIS

# Energia generada durant cada hora
E = []

for i in range(len(P_hores)-1):
    E.append((P_hores[i]+P_hores[i+1])/2/1000) #kWh

E = np.array(E)


# Exactament igual que abans hem calculat la consum x hora, fem la producció x hora
produccio_hora = []

for i in range(1,25):
    Ei = 0
    for j in range(len(hores)):
        if hores[j] == i:
            Ei += E[j]
    produccio_hora.append(Ei)

produccio_hora = np.array(produccio_hora)


# Gràfic
plt.figure(figsize=(12,7))

plt.bar(range(1,25),consum_hora,color="#0072B2",width=0.8,label="Consum")
plt.bar(range(1,25),produccio_hora,color="#E69F00",width=0.8,alpha=0.6,label="Producció")

plt.xlabel("Hora del dia (h)")
plt.ylabel("Energia (kWh)")
plt.xticks(range(1,25))

plt.grid(axis="y",linestyle="--",color="gray",alpha=0.25)
plt.tick_params(which="both",direction="in",top=True,right=True)
plt.legend(loc="center",bbox_to_anchor=(0.15, 0.7))
plt.show()


# MODEL DE LA BATERIA

def bateria(Bmax):

    B = np.zeros(len(E)+1) # Energia emmagatzemada
    xarxa = np.zeros(len(E)) # Energia a comprar a la xarxa
    excedent = np.zeros(len(E)) # Energia que sobra

    for i in range(len(E)):

        Qi = B[i] + E[i] - consum[i]

        # Bateria acabada
        if Qi < 0:
            B[i+1] = 0
            xarxa[i] = -Qi

        # Bateria saturada
        elif Qi > Bmax:
            B[i+1] = Bmax
            excedent[i] = Qi-Bmax

        # Bateria carregant
        else:
            B[i+1] = Qi

    return B, xarxa, excedent


# AUTOSUFICIÈNCIA EN FUNCIÓ DE LA CAPACITAT

C = np.linspace(0,20,200) # Capacitat: Provem la capacitat màxima de la bateria des de 0 a 20 kWh
S = [] # Autosuficiència

for Bmax in C:

    B, xarxa, excedent = bateria(Bmax)

    Si = 100*(1-np.sum(xarxa)/np.sum(consum))

    S.append(Si)

# Autosuficiència per a 0, 10 i 20 kWh
capacitats = [0,10,20]
autosuf = []

for Bmax in capacitats:

    B, xarxa, excedent = bateria(Bmax)

    Si = 100*(1-np.sum(xarxa)/np.sum(consum))
    autosuf.append(Si)

    print(f"Bateria de {Bmax} kWh: {Si:.4f}%")

# Millora de l'autosuficiència
print(f"Millora de 0 a 10 kWh: {autosuf[1]-autosuf[0]:.4f} punts percentuals")
print(f"Millora de 10 a 20 kWh: {autosuf[2]-autosuf[1]:.4f} punts percentuals")

# GRÀFIC DE L’AUTOSUFICIÈNCIA

plt.figure(figsize=(12,7))

# Fer linies i punt dels 10 kWh
plt.scatter(10,autosuf[1],color="#FFC11C",s=70,zorder=3)
plt.vlines(10,0,autosuf[1],color="#D55E00",ls="--",lw=2)
plt.hlines(autosuf[1],0,10,color="#D55E00",ls="--",lw=2)

plt.plot(C,S,color="#0072B2",lw=2.5)

plt.xlabel("Capacitat de la bateria (kWh)")
plt.ylabel("Autosuficiència (%)")
plt.xlim(0,20)
plt.ylim(0,100)
plt.tick_params(direction="in",top=True,right=True)
plt.grid(True,alpha=0.3)

plt.show()