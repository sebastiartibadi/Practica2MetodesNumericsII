import matplotlib.pyplot as plt
import numpy as np
import ast
from datetime import datetime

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
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 18,
})

colors = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#332288", "#88CCEE", "#44AA99", "#AA4499", "#999933"]
colors2 = ["#245B7A", "#A87925", "#176B50", "#963F2B", "#895477", "#347B9E", "#A69A32", "#28245F", "#527F91", "#286F63", "#79456F", "#74732F"]
mesos = ["Juliol", "Agost","Setembre", "Octubre", "Novembre", "Desembre","Gener", "Febrer", "Març", "Abril","Maig", "Juny"]

file = open("r_RK-4_001.txt","r")
r = np.array(ast.literal_eval(str(file.read())))*152.100 * 10**9
file.close()
file = open("theta_RK-4_001.txt","r")
th = np.array(ast.literal_eval(str(file.read())))
file.close()

N = len(r) # Numero de punts
T = 365.256 * 24 * 3600  # Volta al sol (s)

epsilon = np.radians(23.43578) # Inclinació Terra (rad)

omega = 2*np.pi / (23.9344696*60*60) # Rotació Terra (rad/s) (1 dia = 23.9344696 hores)
omega_0 = 0.0 # Angle inicial (cap a on està mirant la Terra a t = 0)
t = np.linspace(0, T, N) # Tots el temps separat en N punts
Omega = omega * t + omega_0 

# Vector posició Sol (1 any sencer)
sx , sy, sz = [], [], []

sx = r*(-np.cos(th)*np.cos(epsilon)*np.cos(Omega)- np.sin(th)*np.sin(Omega))

sy = r*(np.cos(th)*np.cos(epsilon)*np.sin(Omega)- np.sin(th)*np.cos(Omega))

sz = r*np.cos(th)*np.sin(epsilon)

# vector s(t) = [ sx(t) , sy(t) , sz(t) ]
s = np.column_stack((sx, sy, sz)) 

# Coordenades Facultat de Física
lat = np.radians(41.501096)  # Latitud
lon = np.radians(2.109157)   # Longitud (positiva cap a l'est)

# Vectors locals

e_E = np.array([-np.sin(lon),np.cos(lon),0]) # Est

e_N = np.array([-np.sin(lat)*np.cos(lon),-np.sin(lat)*np.sin(lon),np.cos(lat)]) # Nord

e_Z = np.array([np.cos(lat)*np.cos(lon),np.cos(lat)*np.sin(lon),np.sin(lat)]) # Zenit 

# Projecció

s_E = np.dot(s, e_E)
s_N = np.dot(s, e_N)
s_Z = np.dot(s, e_Z)

# Altura h = arctan2(sz, √(se^2+sn^2))
h = np.degrees(np.arctan2(s_Z,np.sqrt(s_E**2 + s_N**2)))

# Azimutal A = arctan2(se, sn)
A = np.degrees(np.arctan2(s_E, s_N)) % 360 # Fem el modul en 360º


# Llistat de segons per al dia 5 de cada mes (5 juliol 2026 a 5 juny 2027)
dates = [0.0, 2678400.0, 5356800.0, 7948800.0, 10627200.0, 13219200.0, 15897600.0, 18576000.0, 21168000.0, 23846400.0, 26438400.0, 29116800.0]

# Gràfic
fig, ax = plt.subplots(figsize=(14, 7))

for i in range(12):

    t_0 = dates[i] # Temps al que comença el dia
    t_f = t_0 + 24*60*60 # Temps al que acaba el dia (s)

    # Guardar punts entre t_0 i t_f nomes de dia (h>0)
    A0, h0 = [], []
    for j in range(N):
        if t_0 <= t[j] <= t_f and h[j] >= 0:
            A0.append(A[j])
            h0.append(h[j])

    ax.scatter(A0, h0,color=colors2[i],s=5, zorder=3)
    ax.plot(A0, h0,color=colors[i],linewidth=2,label=mesos[i])


# Format
ax.set_xlabel("Azimut (°)")
ax.set_ylabel("Elevació (°)")
ax.set_xlim(0, 360)
ax.set_ylim(0, 80)
ax.set_xticks(np.arange(0, 361, 45)) # Arreglar ticks eix x 
ax.tick_params(direction='in', top=True, right=True)
ax.grid(True, alpha=0.3)
ax.legend(title="Mes",loc="center left",bbox_to_anchor=(1.005, 0.5),frameon=True,borderpad=0.8,labelspacing=0.6) # Llegenda a la dreta
fig.subplots_adjust(left=0.10,right=0.83,bottom=0.12,top=0.90) # Marges
plt.savefig("posicio_sol.png", dpi=300)
plt.show()