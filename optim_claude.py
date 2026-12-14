"""
Angle òptim d'una placa solar fixa (inclinació i orientació) que maximitza
l'energia rebuda al llarg d'un any.

La simulació comença al SOLSTICI D'ESTIU (21 de juny), a les 00:00 de Greenwich
(el Sol és a la longitud 180°). Amb aquest origen el vector cap al Sol no necessita
cap fase: és exactament l'eq. (6) dels apunts amb th = −mhu·t i Omega = theta·t.

      r' = R_z(-Omega) · R_y(e) · r ,    r = ( -cos th , sin th , 0 )
  th    = angle orbital (th = 0 al solstici d'estiu)
  Omega = angle de rotació de la Terra (Omega = 0 a t = 0)
  e     = obliqüitat

Angles de sortida:
  alfa = inclinació de la placa respecte al terra (0° = plana, 90° = vertical)
  eta  = azimut de la normal des del nord cap a l'est (180° = sud)
"""
import numpy as np
from scipy.optimize import minimize

# ---------------- paràmetres ----------------
q = np.pi / 180
eps = 23.44 * q            # obliqüitat de l'eix terrestre
beta = 0
#41.50157 * q        # latitud
gamma = 0
#2.1038 * q         # longitud (est positiva)
mhu = 2 * np.pi / (365.25 * 86400)    # velocitat angular orbital (rad/s)
theta = 2 * np.pi / 86164.0905        # velocitat angular de rotació SIDERAL (rad/s)
                                      # (= 2π/86400 + mhu: dia solar + deriva orbital)
beta = 41.50157 * q                   # latitud
gamma = 2.1038 * q                    # longitud (est positiva)

DIES = 365
DT = 300                              # pas de temps (s) -> 5 min


# ---------------- vector cap al Sol (eq. 6 dels apunts) ----------------
def r1(t):
    """Vector unitari cap al Sol en el sistema que rota amb la Terra.
    t en s des del solstici d'estiu a les 00:00 de Greenwich.
    Retorna un array de forma (3, N), com al codi original."""
    t = np.asarray(t, dtype=float)
    th = -mhu * t        # angle orbital: decreix perquè el Sol avanci cap a l'est entre les estrelles
    Om = theta * t       # angle de rotació de la Terra
    return np.array([
        -np.cos(th) * np.cos(e) * np.cos(Om) + np.sin(th) * np.sin(Om),
        np.cos(th) * np.cos(e) * np.sin(Om) + np.sin(th) * np.cos(Om),
        np.cos(th) * np.sin(e)
    ])


# ---------------- base local (amunt, est, nord) ----------------
up = np.array([np.cos(beta) * np.cos(gamma), np.cos(beta) * np.sin(gamma), np.sin(beta)])
est = np.array([-np.sin(gamma), np.cos(gamma), 0.0])
nord = np.array([-np.sin(beta) * np.cos(gamma), -np.sin(beta) * np.sin(gamma), np.cos(beta)])


def normal(alfa, eta):
    """Normal unitària de la placa (accepta escalars o arrays)."""
    alfa, eta = np.asarray(alfa), np.asarray(eta)
    return ((np.sin(alfa) * np.cos(eta))[..., None] * nord
            + (np.sin(alfa) * np.sin(eta))[..., None] * est
            + np.cos(alfa)[..., None] * up)


# ---------------- mapa d'energia anual (graella gruixuda) ----------------
alfa = np.linspace(0, np.pi / 2, 91)                    # 1° de pas
eta = np.linspace(0, 2 * np.pi, 360, endpoint=False)    # 1° de pas
F, I = np.meshgrid(alfa, eta, indexing="ij")
nvec = normal(F, I)                                     # (91, 360, 3)

E = np.zeros(F.shape)
S_sobre_horitzo = []                                    # per al refinament posterior
for d in range(DIES):
    t = d * 86400 + np.arange(0, 86400, DT)
    s = r1(t).T                                         # (N, 3)
    s = s[s @ up > 0]                                   # només Sol sobre l'horitzó
    S_sobre_horitzo.append(s)
    E += np.maximum(np.einsum("ijk,tk->tij", nvec, s), 0).sum(axis=0) * DT
S = np.vstack(S_sobre_horitzo)

i, j = np.unravel_index(np.argmax(E), E.shape)
print(f"Graella:   alfa = {alfa[i]/q:.1f}°, eta = {eta[j]/q:.1f}°")


# ---------------- refinament continu ----------------
def menys_energia(x):
    return -np.maximum(S @ normal(x[0], x[1]), 0).sum() * DT


res = minimize(menys_energia, x0=[alfa[i], eta[j]], method="Nelder-Mead",
               options={"xatol": 1e-6, "fatol": 1e-3})
a_opt, e_opt = res.x[0] / q, res.x[1] / q % 360
E_opt = -res.fun

E_horit = np.maximum(S @ up, 0).sum() * DT

print(f"Refinat:   alfa òptima = {a_opt:.2f}° respecte al terra (inclinació)")
print(f"           eta  òptima = {e_opt:.2f}° des del nord (180° = sud)")
print(f"Energia (unitats de cos·s) = {E_opt:.5e}")
print(f"Guany respecte a placa horitzontal: {100 * (E_opt / E_horit - 1):.1f} %")

# ---------------- gràfic opcional ----------------
if __name__ == "__main__":
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots()
    m = ax.imshow(E / E.max(), origin="lower", aspect="auto", cmap="inferno",
                  extent=[0, 360, 0, 90])
    ax.plot(e_opt, a_opt, "c+", ms=14)
    ax.set_xlabel("eta: azimut des del nord (°)")
    ax.set_ylabel("alfa: inclinació (°)")
    ax.set_title("Energia anual relativa segons l'orientació de la placa")
    fig.colorbar(m, label="E / E màx")
    fig.savefig("mapa_energia_solstici_r1.png", dpi=150, bbox_inches="tight")
    print("Mapa guardat a mapa_energia_solstici_r1.png")
