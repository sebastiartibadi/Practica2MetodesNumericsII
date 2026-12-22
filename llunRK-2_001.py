import numpy as np
import matplotlib.pyplot as plt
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


# Constants inicials
G = 6.67430*10**(-11) # m3/(kg*s2)
M = 1.989*10**30 # kg
ri = 152.100 * 10**9 # m
vi = 29.29*10**3 # m/s tangencial
thetai = 0 # rad
MT, ML = 5.972e24, 7.342e22
muT, muL = MT/M, ML/M


# Variables normalitzades
r0 = 1 # r/ri
v0 = 0 # En el punt de r màxim, la velocitat radial és 0
theta0 = 0 # comencem a theta 0
w0 = (ri/(G*M))**(1/2)*vi # (r0/GM)**1/2 * vi
d0 = 384.4e6 
# Temps
dt = 0.001

a = 1/(2/ri - vi**2/(G*M))
T = 2*np.pi*(a/ri)**(3/2)

tmax = int(T/dt)

d = d0/ri
vrel = np.sqrt((muT + muL)/d)
fL = ML/(MT + ML)

rT = np.array([[1 - fL*d, 0.0]])
vT = np.array([[0.0, w0 - fL*vrel]])
rL = np.array([[1 + (1 - fL)*d, 0.0]])
vL = np.array([[0.0, w0 + (1 - fL)*vrel]])

y1 = [r0] # r
y2 = [v0] # r'
y3 = [theta0] # theta
y4 = [w0] # theta'

def f(rT, vT, rL, vL, muL=muL, muT=muT):
    dif = rL - rT
    aT=-rT/np.linalg.norm(rT)**3+muL*dif/np.linalg.norm(dif)**3
    aL=-rL/np.linalg.norm(rL)**3-muT*dif/np.linalg.norm(dif)**3
    return[vT, aT,vL,aL]


# f(t,y(t))
def h(y1,y2,y3,y4): return [y2,y1*y4**2-1/(y1**2),y4,-2*y2*y4/y1]

# RK-2
for t in range(tmax):
    K1 = dt*np.array(f(rT[t],vT[t],rL[t],vL[t]))
    K2 = dt*np.array(f(rT[t]+K1[0]/2,vT[t]+K1[1]/2,rL[t]+K1[2]/2,vL[t]+K1[3]/2))
    rT = np.append(rT, [rT[t]+K2[0]], axis=0)
    vT = np.append(vT, [vT[t]+K2[1]], axis=0)

    rL = np.append(rL, [rL[t]+K2[2]], axis=0)
    vL = np.append(vL, [vL[t]+K2[3]], axis=0)

rT = np.array(rT)
rL = np.array(rL)

xT = rT[:, 0]
yT = rT[:, 1]

xL = rL[:, 0]
yL = rL[:, 1]

xT, yT = rT[:,0]*ri, rT[:,1]*ri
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


'''
# Guardar r en 1a volta
with open("rlluna_RK-2_001.txt", "w") as output:
    output.write(str(y1))

# Guardar theta en 1a volta
with open("rlluna-2_001.txt", "w") as output:
    output.write(str(y3))

# Coordenades cartesianes desnormalitzat
x = np.array(y1)*np.cos(y3)*ri
y = np.array(y1)*np.sin(y3)*ri

# Gràfica
plt.figure(figsize=(10,8))

plt.plot(x,y,linestyle="--", color="#333333",label="Òrbita de la Terra")
plt.scatter(0,0,color="orange",s=180,label="Sol",zorder=3)
plt.scatter(x[0],y[0],color="#41D1DC",s=35,label="Posició inicial",zorder=3)

plt.gca().xaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y*1e-11:.1f}'))
plt.xlabel(r"x ($\times 10^{11}$ m)")
plt.gca().yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y*1e-11:.1f}'))
plt.ylabel(r"y ($\times 10^{11}$ m)")
plt.axis("equal")
plt.grid(True,linestyle="--",alpha=0.5)
plt.legend(loc="center",bbox_to_anchor=(0.5, 0.3))
plt.show()
'''