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


# Variables normalitzades
r0 = 1 # r/ri
v0 = 0 # En el punt de r màxim, la velocitat radial és 0
theta0 = 0 # comencem a theta 0
w0 = (ri/(G*M))**(1/2)*vi # (r0/GM)**1/2 * vi


# Temps
dt = 0.0001

a = 1/(2/ri - vi**2/(G*M))
T = 2*np.pi*(a/ri)**(3/2)

tmax = int(T/dt)

y1 = [r0] # r
y2 = [v0] # r'
y3 = [theta0] # theta
y4 = [w0] # theta'


# f(t,y(t))
def f(y1,y2,y3,y4): return [y2,y1*y4**2-1/(y1**2),y4,-2*y2*y4/y1]

# RK-2
for t in range(tmax):
    K1 = np.array(f(y1[t],y2[t],y3[t],y4[t]))
    K2 = np.array(f(y1[t]+K1[0]*dt/2,y2[t]+K1[1]*dt/2,y3[t]+K1[2]*dt/2,y4[t]+K1[3]*dt/2))
    K3 = np.array(f(y1[t]+K2[0]*dt/2,y2[t]+K2[1]*dt/2,y3[t]+K2[2]*dt/2,y4[t]+K2[3]*dt/2))
    K4 = np.array(f(y1[t]+K3[0]*dt,y2[t]+K3[1]*dt,y3[t]+K3[2]*dt,y4[t]+K3[3]*dt))
    y1.append(float(y1[t]+(dt/6)*(K1[0]+2*K2[0]+2*K3[0]+K4[0])))
    y2.append(float(y2[t]+(dt/6)*(K1[1]+2*K2[1]+2*K3[1]+K4[1])))
    y3.append(float(y3[t]+(dt/6)*(K1[2]+2*K2[2]+2*K3[2]+K4[2])))
    y4.append(float(y4[t]+(dt/6)*(K1[3]+2*K2[3]+2*K3[3]+K4[3])))


# Guardar r en 1a volta
with open("r_RK-4_0001.txt", "w") as output:
    output.write(str(y1))

# Guardar theta en 1a volta
with open("theta_RK-4_0001.txt", "w") as output:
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




