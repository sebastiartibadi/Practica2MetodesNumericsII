
import matplotlib.pyplot as plt
import numpy as np
import ast
from datetime import datetime
from scipy.interpolate import CubicSpline

# Font dels gràfics (Times New Roman)
plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman"]
plt.rcParams["mathtext.fontset"] = "stix"

# Mida de text pel LaTeX
plt.rcParams.update({
    "figure.subplot.left": 0.087,
    "figure.subplot.bottom": 0.086,
    "figure.subplot.right": 0.988,
    "figure.subplot.top": 0.940,
    "figure.subplot.wspace": 0.2,
    "figure.subplot.hspace": 0.2,

    "font.size": 16,
    "axes.labelsize": 24,
    "axes.titlesize": 24,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 18,
})

colors = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9", "#F0E442", "#332288", "#88CCEE", "#44AA99", "#AA4499", "#999933"]
colors2 = ["#245B7A", "#A87925", "#176B50", "#963F2B", "#895477", "#347B9E", "#A69A32", "#28245F", "#527F91", "#286F63", "#79456F", "#74732F"]

mesos = ["Gener", "Febrer", "Març", "Abril", "Maig", "Juny", "Juliol", "Agost", "Setembre", "Octubre", "Novembre", "Desembre"]

file = open("r_RK-4_001.txt", "r")
r = np.array(ast.literal_eval(str(file.read()))) * 152.100 * 10**9
file.close()

file = open("theta_RK-4_001.txt", "r")
th = np.array(ast.literal_eval(str(file.read())))
file.close()

N = len(r)
T = 365.256 * 24 * 3600

epsilon = np.radians(23.43578)

omega = 2*np.pi / (23.9344696*60*60)
omega_0 = 0.0

t = np.linspace(0, T, N)
Omega = omega * t + omega_0

# Vector posició Sol
sx = r*(-np.cos(th)*np.cos(epsilon)*np.cos(Omega)-np.sin(th)*np.sin(Omega))
sy = r*(np.cos(th)*np.cos(epsilon)*np.sin(Omega)-np.sin(th)*np.cos(Omega))
sz = r*np.cos(th)*np.sin(epsilon)

s = np.column_stack((sx, sy, sz))

# Coordenades Facultat de Física
lat = np.radians(41.501096)
lon = np.radians(2.109157)

# Vectors locals
e_E = np.array([-np.sin(lon), np.cos(lon), 0])
e_N = np.array([-np.sin(lat)*np.cos(lon), -np.sin(lat)*np.sin(lon), np.cos(lat)])
e_Z = np.array([np.cos(lat)*np.cos(lon), np.cos(lat)*np.sin(lon), np.sin(lat)])

# Projecció
s_E = np.dot(s, e_E)
s_N = np.dot(s, e_N)
s_Z = np.dot(s, e_Z)

# Altura
h = np.degrees(np.arctan2(s_Z, np.sqrt(s_E**2 + s_N**2)))

# Azimut
A = np.degrees(np.arctan2(s_E, s_N)) % 360

# Dates
dates = [
    datetime(2026, 7, 5), datetime(2026, 8, 5),
    datetime(2026, 9, 5), datetime(2026, 10, 5),
    datetime(2026, 11, 5), datetime(2026, 12, 5),
    datetime(2027, 1, 5), datetime(2027, 2, 5),
    datetime(2027, 3, 5), datetime(2027, 4, 5),
    datetime(2027, 5, 5), datetime(2027, 6, 5)
]

# Gràfic
fig, ax = plt.subplots(figsize=(14, 7))

for i in range(12):

    t_0 = (dates[i] - dates[0]).total_seconds()
    t_f = t_0 + 24*60*60

    # Guardar punts entre t_0 i t_f només de dia
    A0, h0 = [], []

    for j in range(N):
        if t_0 <= t[j] <= t_f and h[j] >= 0:
            A0.append(A[j])
            h0.append(h[j])

    A0 = np.array(A0)
    h0 = np.array(h0)

    # Ordenar els punts segons l'azimut
    ordre = np.argsort(A0)

    A0 = A0[ordre]
    h0 = h0[ordre]

    # Eliminar possibles azimuts repetits
    A0, index = np.unique(A0, return_index=True)
    h0 = h0[index]

    # Interpolació cúbica
    A_interp = np.linspace(A0[0], A0[-1], 500)

    cs = CubicSpline(A0, h0)

    h_interp = cs(A_interp)

    # Representar corba interpolada
    ax.plot(A_interp, h_interp, color=colors[i], linewidth=2.5,
            label=mesos[dates[i].month - 1])

# Format
ax.set_xlabel("Azimut (°)")
ax.set_ylabel("Elevació (°)")
ax.set_xlim(0, 360)
ax.set_ylim(0, 80)
ax.set_xticks(np.arange(0, 361, 45))
ax.tick_params(direction="in", top=True, right=True)
ax.grid(True, alpha=0.3)

# Llegenda
ax.legend(title="Mes", loc="center left",
          bbox_to_anchor=(1.005, 0.5),
          frameon=True, borderpad=0.8, labelspacing=0.6)

# Marges
fig.subplots_adjust(left=0.10, right=0.83, bottom=0.12, top=0.90)
plt.savefig("posicio_sol_smooth.png")
plt.show()
