import matplotlib.pyplot as plt
import numpy as np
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
    "font.size": 24,
    "axes.labelsize": 36,
    "axes.titlesize": 36,
    "xtick.labelsize": 26,
    "ytick.labelsize": 26,
    "legend.fontsize": 28,
})

# Paleta de colors:
colors = ["#173F5F", "#20639B", "#3CAEA3",
          "#F6D55C", "#ED553B", "#8E5572"]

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


# Errors absoluts en r
err_r_rk2001 = np.abs(r_rk2001 - r_a001)
err_r_rk4001 = np.abs(r_rk4001 - r_a001)
err_r_rk20001 = np.abs(r_rk20001 - r_a0001)
err_r_rk40001 = np.abs(r_rk40001 - r_a0001)

# Errors absoluts en theta
err_th_rk2001 = np.abs(th_rk2001 - th_a001)
err_th_rk4001 = np.abs(th_rk4001 - th_a001)
err_th_rk20001 = np.abs(th_rk20001 - th_a0001)
err_th_rk40001 = np.abs(th_rk40001 - th_a0001)


# Eix x (temps) desnormalitzar el temps a dies
dies001 = np.arange(len(r_rk2001))*0.001*t0/(24*60*60)
dies0001 = np.arange(len(r_rk20001))*0.0001*t0/(24*60*60)


# Gràfic
# r
fig, ax = plt.subplots(figsize=(13, 8))

plt.plot(dies001, err_r_rk2001, linestyle="-", color="#D55E00",linewidth=2.5, zorder=3, label=r"RK-2 $\Delta t = $0.001")
plt.plot(dies0001, err_r_rk20001, linestyle="-", color="#E69F00",linewidth=2.5, zorder=3, label=r"RK-2 $\Delta t = $0.0001")
plt.plot(dies001, err_r_rk4001, linestyle="-", color="#0072B2",linewidth=2.5, zorder=3, label=r"RK-4 $\Delta t = $0.001")
plt.plot(dies0001, err_r_rk40001, linestyle="-", color="#009E73",linewidth=2.5, zorder=3, label=r"RK-4 $\Delta t = $0.0001")

plt.grid(True, linestyle="--", color="gray", alpha=0.25, linewidth=0.3)
plt.xlabel("Temps (dies)")
plt.ylabel(r"|$\Delta$r| (m)")
plt.legend(loc="center",bbox_to_anchor=(0.3, 0.43))
ax.set_yscale('log')
ax.tick_params(which='both', direction='in', top=True, right=True)
plt.savefig("er_r.png", dpi=300)
plt.show()

# theta
fig, ax = plt.subplots(figsize=(13, 8))

plt.plot(dies001, err_th_rk2001, linestyle="-", color="#D55E00", linewidth=2.5, zorder=3, label=r"RK-2 $\Delta t = $0.001")
plt.plot(dies0001, err_th_rk20001, linestyle="-", color="#E69F00", linewidth=2.5, zorder=3, label=r"RK-2 $\Delta t = $0.0001")
plt.plot(dies001, err_th_rk4001, linestyle="-", color="#0072B2", linewidth=2.5, zorder=3, label=r"RK-4 $\Delta t = $0.001")
plt.plot(dies0001, err_th_rk40001, linestyle="-", color="#009E73", linewidth=2.5, zorder=3, label=r"RK-4 $\Delta t = $0.0001")

plt.grid(True, linestyle="--", color="gray", alpha=0.25, linewidth=0.3)
plt.xlabel("Temps (dies)")
plt.ylabel(r"|$\Delta \theta$| (rad)")
plt.legend(loc="center",bbox_to_anchor=(0.7, 0.2))
ax.set_yscale('log')
ax.tick_params(which='both', direction='in', top=True, right=True)
plt.savefig("er_th.png", dpi=300)
plt.show()