
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
import pandas as pd

# ---- DEFINICIÓ DE CONSTANTS ----

q = np.pi/180
e = 23.44*q
mhu = 1.99*10**(-7)
theta = 7.2722*10**(-5)
beta = 41.50157*q
gamma = 2.1038*q

rt = 6387*10**3
rs = 109*rt

# Angles que volem estudiar
alfa = np.linspace(0, np.pi, 50)
eta = np.linspace(0, np.pi/4, 50)

# Nombre d'instants durant el dia
NP = 100

# ---- ESCOLLIR EL DIA ----

dades = pd.read_csv("hore_sol.csv")

k = 180  # Índex del dia (0 = primer dia)

data = dades["data"].iloc[k]
sortida_sol = dades["surt_el_sol"].iloc[k]
durada_dia = dades["durada_del_dia"].iloc[k]

min_sortida = pd.to_timedelta(sortida_sol).total_seconds()/60
min_durada = pd.to_timedelta(durada_dia + ":00").total_seconds()/60

# Instants des de la sortida fins a la posta
instants = min_sortida + np.linspace(0, 1, NP)*min_durada

# Temps en segons
t = instants*60

# ---- VECTOR CAP AL SOL ----

def r1(t, t0):
    return np.array([
        np.cos(e)*(np.cos(mhu*(t+t0))*np.cos(theta*t)
        - np.sin(mhu*t)*np.sin(theta*t)),

        np.sin(-theta*t)*np.cos(mhu*t)
        - np.sin(mhu*t)*np.sin(theta*t),

        np.sin(e)*(-np.cos(mhu*t)*np.cos(theta*t)
        - np.sin(mhu*t)*np.sin(theta*t))
    ])

r2 = np.array([
    np.cos(beta)*np.cos(gamma),
    np.cos(beta)*np.sin(gamma),
    np.sin(beta)
])

def n(x, y):
    return np.array([
        np.sin(x-beta)*np.cos(y-gamma),
        np.sin(x-beta)*np.sin(y-gamma),
        np.cos(x-beta)
    ])

# ---- DIRECCIÓ DEL SOL ----

R = r1(t, 0).T

v = rs*R - rt*r2
vnorm = v/np.linalg.norm(v, axis=1, keepdims=True)

# ---- NORMAL A CADA PUNT (ALFA, ETA) ----

F, I = np.meshgrid(alfa, eta, indexing='ij')
nvec = np.stack(n(F, I), axis=-1)

# ---- PRODUCTE ESCALAR ----

P = np.einsum('ijk,tk->tij', nvec, vnorm)

print("Producte escalar màxim:", np.max(P))
print("Producte escalar mínim:", np.min(P))

# ---- FIGURA I ANIMACIÓ ----

fig, ax = plt.subplots()

mapa = ax.imshow(
    P[0],
    origin='lower',
    extent=[
        eta[0]/q, eta[-1]/q,
        alfa[0]/q, alfa[-1]/q
    ],
    aspect='auto',
    cmap='inferno',
    vmin=P.min(),
    vmax=P.max()
)

fig.colorbar(mapa, ax=ax, label='Producte escalar')

ax.set_xlabel("Eta (graus)")
ax.set_ylabel("Alfa (graus)")

def actualitzar(moment):

    mapa.set_data(P[moment])

    minuts_dia = instants[moment]
    hora = int(minuts_dia//60)
    minuts = int(minuts_dia%60)

    ax.set_title(
        f"Dia {data}  Hora: {hora:02d}:{minuts:02d}"
    )

    return mapa,

animacio = FuncAnimation(
    fig,
    actualitzar,
    frames=range(NP),
    interval=100,
    blit=False
)

plt.tight_layout()
plt.show()
