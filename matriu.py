import numpy as np
import matplotlib.pyplot as plt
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
    "font.size": 22,
    "axes.labelsize": 30,
    "axes.titlesize": 30,
    "xtick.labelsize": 23,
    "ytick.labelsize": 23,
    "legend.fontsize": 22,
})


file = open("r_RK-4_0001.txt","r")
r = np.array(ast.literal_eval(str(file.read())))*152.100 * 10**9
file.close()
file = open("theta_RK-4_0001.txt","r")
th = np.array(ast.literal_eval(str(file.read())))
file.close()


dt = 0.0001
tmax = int(2*np.pi/dt)
t = np.linspace(0, 365*24*3600,tmax)

N = len(r) # Numero de punts
T = 365.256 * 24 * 3600  # Volta al sol (s)

epsilon = np.radians(23.43578) # Inclinació Terra (rad)

omega = 2*np.pi / (23.9344696*60*60) # Rotació Terra (rad/s) (1 dia = 23.9344696 hores)
t = np.linspace(0, T, N) # Tots el temps separat en N punts
Omega = omega * t

# Vector posició Sol (1 any sencer)
sx , sy, sz = [], [], []

sx = r*(-np.cos(th)*np.cos(epsilon)*np.cos(Omega)- np.sin(th)*np.sin(Omega))

sy = r*(np.cos(th)*np.cos(epsilon)*np.sin(Omega)- np.sin(th)*np.cos(Omega))

sz = r*np.cos(th)*np.sin(epsilon)

# vector s(t) = [ sx(t) , sy(t) , sz(t) ]
si = np.column_stack((sx, sy, sz)) 

# Coordenades Facultat de Física
lat = np.radians(41.501096)  # Latitud
lon = np.radians(2.109157)   # Longitud (positiva cap a l'est)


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

s_dia = s[h >= 0]

s_dia_n = []

for i in range(len(s_dia)):
    s_dia_n.append(s_dia[i]/np.linalg.norm(s_dia[i]))


def n(th, ph): return([np.sin(th)*np.cos(ph),np.sin(th)*np.sin(ph),np.cos(th)])

th = np.linspace(0,np.pi/2, 50)
ph = np.linspace(0,2*np.pi, 50)

angles = []

sigma = 5.670400*10**-8 # Constant Stefan-Boltzman
Ts = 5772 #K
R = 695700 *10**3 #m
A = 2 # m^2
S = sigma*(Ts**4)*(R**2)
I0 = np.linalg.norm(s_dia, axis=1) # Valor per normalitzar el vector I


rendiment = 0.2

for thi in th:
    for phi in ph:
        v = np.dot(s_dia_n, n(thi, phi)) # Cos(th)
        v = np.maximum(v, 0)
        I=(S*v/I0**2)
        Imax = np.minimum(I,1000)
        ET = rendiment*np.sum(Imax)*A*t[1]/(3600 * 1000) # kWh
        punt = [np.degrees(thi), np.degrees(phi), ET]
        angles.append(punt)

angles = np.array(angles)

indexImax = np.argmax(angles[:,2])
tho = angles[indexImax][0]
pho = angles[indexImax][1]
print(f"La possició òptima és theta: {angles[indexImax][0]}, phi: {angles[indexImax][1]}")
print(f"L'energia total: {angles[indexImax][2]} kWh")


plt.figure(figsize=(10,8))
plt.scatter(angles[:,1], angles[:,0],c=angles[:,2], marker="s",cmap="inferno", s=100)

cbar = plt.colorbar()
cbar.set_label("Energia anual (kWh)", fontsize=26)
cbar.ax.tick_params(labelsize=22)
plt.scatter(pho, tho,marker="x", s=100, color="black")
plt.tick_params(which='both', direction='in', top=True, right=True)
plt.xlabel(r"$\phi$ (º)")
plt.ylabel(r"$\theta$ (º)")

plt.show()