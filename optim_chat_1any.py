import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
import pandas as pd

#definiexio els vecotrs unitaris
q=np.pi/180 #factor per passar de graus a radiants
e=0
#23.44*q #angle que està rotada la terra
mhu=1.99*10**(-7) #velocitat terra respecta el sol s
theta=7.2722*10**(-5) #velocitat angular que es mou la terra respecte ella mateixa s
beta=0
#41.50157*q #angle de latitiud
alfa=np.linspace(0,np.pi,50)
eta=np.linspace(0,np.pi*2,50)
gamma=0
#2.1038*q #angle de longitud
rt=6387*10**(3)
rs= 109*rt

NP = 3         # instants de sol que calculem per cada dia

#tema de treure la nit
dades = pd.read_csv("hore_sol.csv")
data = dades["data"]
sortida_sol = dades["surt_el_sol"]
posta_sol = dades["es_pon_el_sol"]
durada_dia = dades["durada_del_dia"]

dia = np.arange(len(dades))

#minuts del dia en què surt el sol, es pon i durada
min_dia_sortida = pd.to_timedelta(sortida_sol).dt.total_seconds().to_numpy() / 60
min_dia_posta   = pd.to_timedelta(posta_sol).dt.total_seconds().to_numpy() / 60
min_duradadia = pd.to_timedelta(durada_dia + ":00").dt.total_seconds().to_numpy() / 60

# minuts des de les 00:00 del solstici
minutsol = min_dia_sortida + dia*24*60       # surt el sol
minutposta = min_dia_posta + dia*24*60       # es pon el sol

#vector
def r1(t,t0):
    return([np.cos(e)*(np.cos(mhu*(t+t0))*np.cos(theta*t)-np.sin(mhu*t)*np.sin(theta*t)),
    np.sin(theta*-t)*np.cos(mhu*t)-np.sin(mhu*t)*np.sin(theta*t),
    np.sin(e)*(-np.cos(mhu*t)*np.cos(theta*t)-np.sin(mhu*t)*np.sin(theta*t))])

r2=[np.cos(beta)*np.cos(gamma),np.cos(beta)*np.sin(gamma), np.sin(beta)]
def n(x, y):
    return([np.cos(x-beta)*np.cos(y-gamma),np.sin(x-beta)*np.cos(y-gamma),np.cos(x-beta)])
'''
def n(x, y):
    return([np.sin(x-beta)*np.cos(y-gamma),np.sin(x-beta)*np.sin(y-gamma),np.cos(x-beta)])
'''

# ---- instants de sol (minuts des del solstici): NP per dia, de la sortida a la posta ----
instants = (minutsol[:, None] + np.linspace(0, 1, NP)[None, :]*min_duradadia[:, None]).ravel()

# ---- vector cap al sol per a tots els instants alhora ----
R = np.array(r1(instants*60, 0))                          # (3, N)
v = rs*R.T - rt*np.array(r2)                              # (N, 3)
vnorm = v/np.linalg.norm(v, axis=1, keepdims=True)        # normalitzem

# ---- normal a cada punt (alfa, eta) ----
F, I = np.meshgrid(alfa, eta, indexing='ij')
nvec = np.stack(n(F, I), axis=-1)                         # (50, 50, 3)

# ---- producte escalar per a cada (instant, alfa, eta) ----
P = np.einsum('ijk,tk->tij', nvec, vnorm)                 # (N, 50, 50)

print(np.max(P))
print(np.min(P))

# ---- figura ----
fig3, ax3 = plt.subplots()
mapa = ax3.imshow(P[0], origin='lower', extent=[eta[0], eta[-1], alfa[0], alfa[-1]],
                  aspect='auto', cmap='inferno', vmin=P.min(), vmax=P.max())
fig3.colorbar(mapa, ax=ax3, label='Producte escalar')

ax3.set_xlabel("eta (rad)")
ax3.set_ylabel("alfa (rad)")

#funcio d'animació
def actualitzar(moment):
    mapa.set_data(P[moment])
    minuts_dia = instants[moment] % (24*60)               # hora del dia en minuts
    k = int(instants[moment] // (24*60))                  # dia des del solstici
    ax3.set_title(f"Dia {k+1} ({data[k]})  Hora: {int(minuts_dia//60):02d}:{int(minuts_dia%60):02d}")
    return mapa,

salt = 5                                                  # mostra 1 de cada 'salt' instants (1 = tots)
animacio = FuncAnimation(fig3, actualitzar, frames=range(0, len(instants), salt), interval=30, blit=False)
plt.show()

# ---- energia solar acumulada durant tot l'any ----

# Reorganitzem P: (dies, instants del dia, alfa, eta)
P_dies = P.reshape(len(dades), NP, len(alfa), len(eta))

# Només comptem la radiació que arriba frontalment
P_dies = np.maximum(P_dies, 0)

# Temps de cada instant de cada dia, en segons
temps_dies = (
    min_dia_sortida[:, None]
    + np.linspace(0, 1, NP)[None, :] * min_duradadia[:, None]
) * 60

# Integra cada dia per separat
E_dies = np.trapezoid(P_dies, x=temps_dies[:, :, None, None], axis=1)

# Suma la contribució de tots els dies
E = np.sum(E_dies, axis=0)

# Busquem el màxim
i, j = np.unravel_index(np.argmax(E), E.shape)

print(f"Alfa òptima = {alfa[i]/q:.2f} graus")
print(f"Eta òptima = {eta[j]/q:.2f} graus")
print(f"Energia acumulada = {E[i,j]:.5e}")
