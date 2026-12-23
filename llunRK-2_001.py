import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import json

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


# Constants inicials
G = 6.67430*10**(-11) # m3/(kg*s2)
M = 1.989*10**30 # kg
ri = 152.100 * 10**9 # m
vi = 29.29*10**3 # m/s tangencial
thetai = 0 # rad
MT = 5.972*10**24 
ML=7.342*10**22
muT, muL = MT/M, ML/M


# Variables normalitzades
r0 = 1 # r/ri
v0 = 0 # En el punt de r màxim, la velocitat radial és 0
theta0 = 0 # comencem a theta 0
w0 = (ri/(G*M))**(1/2)*vi # (r0/GM)**1/2 * vi
d_ap = 405500*10**3    # m, distància a l'apogeu (NASA)
v_ap = 970       # m/s, velocitat a l'apogeu (NASA)
# Temps
dt = 0.001

a = 1/(2/ri - vi**2/(G*M))
T = 2*np.pi*(a/ri)**(3/2)

tmax = int(T/dt)

d = d_ap/ri #normalitzo la distancia terra-lluna
vrel = (ri/(G*M))**0.5 * v_ap #normalitzar la velocitat relativa
fL = ML/(MT + ML) #posició CM

#Llista de condicions inicials, on anirem posant els valors

rT = np.array([[1 - fL*d, 0.0]])
vT = np.array([[0.0, w0 - fL*vrel]])
rL = np.array([[1 + (1 - fL)*d, 0.0]])
vL = np.array([[0.0, w0 + (1 - fL)*vrel]])


def f(rT, vT, rL, vL, muL=muL, muT=muT):
    dif = rL - rT
    aT=-rT/np.linalg.norm(rT)**3+muL*dif/np.linalg.norm(dif)**3
    aL=-rL/np.linalg.norm(rL)**3-muT*dif/np.linalg.norm(dif)**3
    return[vT, aT,vL,aL]


# RK-2
for t in range(tmax):
    K1 = dt*np.array(f(rT[t],vT[t],rL[t],vL[t]))
    K2 = dt*np.array(f(rT[t]+K1[0]/2,vT[t]+K1[1]/2,rL[t]+K1[2]/2,vL[t]+K1[3]/2))
    rT = np.append(rT, [rT[t]+K2[0]], axis=0)
    vT = np.append(vT, [vT[t]+K2[1]], axis=0)

    rL = np.append(rL, [rL[t]+K2[2]], axis=0)
    vL = np.append(vL, [vL[t]+K2[3]], axis=0)

#Separem els valors en les dues components de cada vector

xT = rT[:, 0] #posició x terra
yT = rT[:, 1]#posició y terra

xL = rL[:, 0] #posició x lluna
yL = rL[:, 1] #posició y lluna

xT, yT = rT[:,0]*ri, rT[:,1]*ri #dimensionalitzar terra


# Llegir les dades sense Lluna
with open("r_RK-2_001.txt") as fitxer:
    r = np.array(json.load(fitxer))
with open("theta_RK-2_001.txt") as fitxer:
    theta = np.array(json.load(fitxer))

xs = r*np.cos(theta)
ys = r*np.sin(theta)


# Distància entre la Terra amb Lluna i sense, en km
dif = np.hypot(rT[:,0] - xs, rT[:,1] - ys)*ri/1e3
dif_rel = np.hypot((rT[:,0] - xs), (rT[:,1] - ys))/r
dies = np.arange(len(dif))*dt*np.sqrt(ri**3/(G*M))/86400

plt.figure(figsize=(10, 6))
plt.plot(dies, dif_rel*100)
plt.xlabel("Temps (dies)")
plt.ylabel("Diferència (km)")
plt.show()

exit()



xr, yr = (rL[:,0]-rT[:,0])*ri, (rL[:,1]-rT[:,1])*ri   # Lluna respecte de la Terra

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(16, 7))

# Sol - Terra
ax1.plot(xT, yT, "--", color="#333333", label="Òrbita de la Terra")
ax1.scatter(0, 0, color="orange", s=180, label="Sol", zorder=3)
ax1.scatter(xT[0], yT[0], color="#41D1DC", s=35, label="Posició inicial", zorder=3)
ax1.set_title("Sistema Sol-Terra")
ax1.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v*1e-11:.1f}"))
ax1.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v*1e-11:.1f}"))
ax1.set_xlabel(r"x ($\times 10^{11}$ m)")
ax1.set_ylabel(r"y ($\times 10^{11}$ m)")
ax1.set_aspect("equal", adjustable="datalim")
ax1.grid(True, linestyle="--", alpha=0.5)
ax1.legend(loc="center", bbox_to_anchor=(0.5, 0.3), fontsize=16)

# Lluna - Terra
ax2.plot(xr, yr, color="gray", linewidth=0.8, label="Òrbita de la Lluna")
ax2.scatter(0, 0, color="#41D1DC", s=180, label="Terra", zorder=3)
ax2.scatter(xr[0], yr[0], color="black", s=35, label="Posició inicial", zorder=3)
ax2.set_title("Sistema Terra-Lluna")
ax2.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v*1e-8:.1f}"))
ax2.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v*1e-8:.1f}"))
ax2.set_xlabel(r"x ($\times 10^{8}$ m)")
ax2.set_ylabel(r"y ($\times 10^{8}$ m)")
ax2.set_aspect("equal", adjustable="datalim")
ax2.grid(True, linestyle="--", alpha=0.5)
ax2.legend(loc="upper right", fontsize=16)

plt.tight_layout()
plt.show()
