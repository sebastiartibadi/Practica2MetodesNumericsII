import numpy as np
import matplotlib.pyplot as plt
import ast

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


# Divisió de l'any en 12 mesos

s_mes = np.array_split(s, 12)
h_mes = np.array_split(h, 12)

mesos = ["Jul", "Ago", "Set", "Oct", "Nov", "Des","Gen", "Feb", "Mar", "Abr", "Mai", "Jun"]


# Vector normal a la placa

def n(th, ph): return([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])

th = np.linspace(0,np.pi/2,50)
ph = 3*np.pi/2 # Orientació fixa cap al sud


# Constants

sigma = 5.670400*10**-8 # Constant Stefan-Boltzmann
Ts = 5772 # K
R = 695700 *10**3 # m
A = 2 # m^2
S = sigma*(Ts**4)*(R**2)

rendiment = 0.2

# Matriu de 0 12 columnes (mesos) per a cada inclinacio
E_mes = np.zeros((12,len(th)))

# Omple matriu amb produccio energia de cada mes en cada inclinació theta (50 valors)
for mes in range(12):

    s_dia = s_mes[mes][h_mes[mes] >= 0]
    s_dia_n = s_dia / np.linalg.norm(s_dia, axis=1)[:,None] # None: afageix dimensio per dividir per la norma

    for thi in range(len(th)):

        v = np.dot(s_dia_n, n(th[thi],ph))
        v = np.maximum(v,0)

        I = S*v/np.linalg.norm(s_dia, axis=1)**2
        Imax = np.minimum(I,1000)

        ET = rendiment*np.sum(Imax)*A*t[1]/(3600*1000) # kWh

        E_mes[mes,thi] = ET




# Optimització dels dos canvis anuals

combinacions = []

for i in range(12): # Qualsevol dels 12 mesos
    for j in range(i+1,12): # Qualsevol dels mesos que queden (11-i)

        # Primer periode
        E1 = np.sum(E_mes[i:j],axis=0)

        # Segon periode
        E2 = np.sum(E_mes[j:],axis=0) + np.sum(E_mes[:i],axis=0)
        

        # Index Òptim
        index1 = np.argmax(E1)
        index2 = np.argmax(E2)

        # Inclinacions òptimes
        theta1 = np.degrees(th[index1])
        theta2 = np.degrees(th[index2])

        # Energia total
        ET = E1[index1] + E2[index2]

        punt = [i,j,theta1,theta2,ET]
        combinacions.append(punt)


combinacions = np.array(combinacions)


# Combinació òptima
indexImax = np.argmax(combinacions[:,4])

i = int(combinacions[indexImax][0])
j = int(combinacions[indexImax][1])

# 2 Canvis inclinacio
theta1 = combinacions[indexImax][2]
theta2 = combinacions[indexImax][3]


print(f"Primer canvi: {mesos[i]}")
print(f"Segon canvi: {mesos[j]}")


# Gràfic de les 66 combinacions
plt.figure(figsize=(10,8))
plt.scatter(combinacions[:,0],combinacions[:,1], c=combinacions[:,4],cmap="inferno",s=200)
plt.colorbar(label="Energia generada 1 any (kWh)")
plt.scatter(i,j,marker="x",s=100,color="black")

plt.xticks(range(12),mesos)
plt.yticks(range(12),mesos)
plt.tick_params(axis="both", direction="in")
plt.xlabel("Mes del primer canvi")
plt.ylabel("Mes del segon canvi")

plt.show()




# Inclinacions òptimes per a cada mes
tho_mensual = np.degrees(th[np.argmax(E_mes,axis=1)])

# Inclinació òptima placa estàtica
tho_estatica = 34.9 #º

# Inclinacions amb dos canvis anuals
tho_dos_canvis = []

for k in range(12):
    if i < k <= j: tho_dos_canvis.append(theta1)
    else: tho_dos_canvis.append(theta2)

tho_dos_canvis = np.array(tho_dos_canvis)


# Comparació de les inclinacions
plt.figure(figsize=(10,8))
plt.plot(mesos,tho_mensual,marker="o",lw=2,color="#3D5A80",label="Canvis mensuals")
plt.step(mesos,tho_dos_canvis,color="#EE6C4D",lw=2,label="Dos canvis anuals")
plt.axhline(tho_estatica,lw=2,linestyle="--",color="#98A2B3", label="Placa estàtica")

plt.grid(True, linestyle="--", color="gray", alpha=0.25, linewidth=0.3)
plt.xlabel("Mes")
plt.ylabel(r"$\theta$ (°)")
plt.legend(loc="center",bbox_to_anchor=(0.55, 0.25))
plt.tick_params(which='both', direction='in', top=True, right=True)
plt.savefig("er_r.png", dpi=300)

plt.show()
