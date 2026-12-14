import matplotlib.pyplot as plt
import numpy as np
import ast
from matplotlib.ticker import FuncFormatter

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
    "legend.fontsize": 22,
})


# Constants 
G = 6.67430*10**(-11)
M = 1.989*10**30
ri = 152.100 * 10**9
t0 = (ri**3/(G*M))**(1/2) 

# RK-2 dt = 0,001
file = open("r_RK-2_001.txt","r")
r_rk2001 = np.array(ast.literal_eval(str(file.read())))*ri
file.close()
file = open("theta_RK-2_001.txt","r")
th_rk2001 = np.array(ast.literal_eval(str(file.read())))
file.close()

# RK-2 dt = 0,0001
file = open("r_RK-2_0001.txt","r")
r_rk20001 = np.array(ast.literal_eval(str(file.read())))*ri
file.close()
file = open("theta_RK-2_0001.txt","r")
th_rk20001 = np.array(ast.literal_eval(str(file.read())))
file.close()

# RK-4 dt = 0,001
file = open("r_RK-4_001.txt","r")
r_rk4001 = np.array(ast.literal_eval(str(file.read())))*ri
file.close()
file = open("theta_RK-4_001.txt","r")
th_rk4001 = np.array(ast.literal_eval(str(file.read())))
file.close()

# RK-4 dt = 0,0001
file = open("r_RK-4_0001.txt","r")
r_rk40001 = np.array(ast.literal_eval(str(file.read())))*ri
file.close()
file = open("theta_RK-4_0001.txt","r")
th_rk40001 = np.array(ast.literal_eval(str(file.read())))
file.close()

# Analítica dt = 0,001
file = open("r_analitica_001.txt","r")
r_a001 = np.array(ast.literal_eval(str(file.read())))*ri
file.close()
file = open("theta_analitica_001.txt","r")
th_a001 = np.array(ast.literal_eval(str(file.read())))
file.close()

# Analítica dt = 0,0001
file = open("r_analitica_0001.txt","r")
r_a0001 = np.array(ast.literal_eval(str(file.read())))*ri
file.close()
file = open("theta_analitica_0001.txt","r")
th_a0001 = np.array(ast.literal_eval(str(file.read())))
file.close()


# Eix x (temps) desnormalitzar el temps a dies
dies001 = np.arange(len(r_rk2001))*0.001*t0/(24*60*60)
dies0001 = np.arange(len(r_rk20001))*0.0001*t0/(24*60*60)

# Coordenades cartesianes
x2001 = np.array(r_rk2001)*np.cos(th_rk2001)
y2001 = np.array(r_rk2001)*np.sin(th_rk2001)

x4001 = np.array(r_rk4001)*np.cos(th_rk4001)
y4001 = np.array(r_rk4001)*np.sin(th_rk4001)

x20001 = np.array(r_rk20001)*np.cos(th_rk20001)
y20001 = np.array(r_rk20001)*np.sin(th_rk20001)

x40001 = np.array(r_rk40001)*np.cos(th_rk40001)
y40001 = np.array(r_rk40001)*np.sin(th_rk40001)

xa = np.array(r_a001)*np.cos(th_a001)
ya = np.array(r_a001)*np.sin(th_a001)

# Gràfica
# Òrbita
plt.figure(figsize=(10,8))

plt.plot(x2001,y2001,linestyle="-",lw=6, color="#D55E00",label=r"RK-2, $\Delta t = 0.001$")
plt.plot(x20001,y20001,linestyle="-",lw=5, color="#E69F00",label=r"RK-2, $\Delta t = 0.0001$")
plt.plot(x4001,y4001,linestyle="-",lw=4, color="#0072B2",label=r"RK-4, $\Delta t = 0.001$")
plt.plot(x40001,y40001,linestyle="-",lw=3, color="#009E73",label=r"RK-4, $\Delta t = 0.0001$")
plt.plot(xa,ya,linestyle="--", color="#373737",label="Funció analítica")
plt.scatter(0,0,color="orange",s=180,zorder=3)

plt.gca().xaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y*1e-11:.1f}'))
plt.xlabel(r"x ($\times 10^{11}$ m)")
plt.gca().yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y*1e-11:.1f}'))
plt.ylabel(r"y ($\times 10^{11}$ m)")
plt.axis("equal")
plt.grid(True,linestyle="--",alpha=0.5)
plt.legend(loc="center",bbox_to_anchor=(0.5, 0.28), fontsize=18)
plt.tick_params(direction='in', top=True, right=True)
plt.savefig("orbita.png", dpi=300)
plt.show()


# r
fig, ax = plt.subplots(figsize=(13, 8))

plt.plot(dies001, r_rk2001, linestyle="-", color="#CC4337",linewidth=1.5, zorder=3, label=r"RK-2 $\Delta t = $0,001")
plt.plot(dies0001, r_rk20001, linestyle="-", color="#F5DA2C",linewidth=1.5, zorder=3, label=r"RK-2 $\Delta t = $0,0001")
plt.plot(dies001, r_rk4001, linestyle="-", color="#419F42",linewidth=1.5, zorder=3, label=r"RK-4 $\Delta t = $0,001")
plt.plot(dies0001, r_rk40001, linestyle="-", color="#55A3BD",linewidth=1.5, zorder=3, label=r"RK-4 $\Delta t = $0,0001")
plt.plot(dies0001, r_a0001, linestyle="--", color="#373737",linewidth=1.5, zorder=3, label=r"Funció analítica")

plt.grid(True, linestyle="--", color="gray", alpha=0.25, linewidth=0.3)
plt.xlabel("Temps (dies)")
plt.ylabel("r (m)")
plt.legend(loc="center")
plt.show()

# th
fig, ax = plt.subplots(figsize=(13, 8))

plt.plot(dies001, th_rk2001, linestyle="-", color="#D55E00",linewidth=1.5, zorder=3, label=r"RK-2 $\Delta t = $0,001")
plt.plot(dies0001, th_rk20001, linestyle="-", color="#E69F00",linewidth=1.5, zorder=3, label=r"RK-2 $\Delta t = $0,0001")
plt.plot(dies001, th_rk4001, linestyle="-", color="#0072B2",linewidth=1.5, zorder=3, label=r"RK-4 $\Delta t = $0,001")
plt.plot(dies0001, th_rk40001, linestyle="-", color="#009E73",linewidth=1.5, zorder=3, label=r"RK-4 $\Delta t = $0,0001")
plt.plot(dies0001, th_a0001, linestyle="--", color="#373737",linewidth=1.5, zorder=3, label=r"Funció analítica")

plt.grid(True, linestyle="--", color="gray", alpha=0.25, linewidth=0.3)
plt.xlabel("Temps (dies)")
plt.ylabel(r"\theta (rad)")
plt.legend(loc="lower right")
plt.show()
