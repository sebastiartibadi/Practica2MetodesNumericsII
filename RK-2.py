import numpy as np
import matplotlib.pyplot as plt

# Constants
dt = 0.001
tmax = int(2*np.pi/dt) # una volta completa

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

y1 = [r0] # r
y2 = [v0] # r'
y3 = [theta0] # theta
y4 = [w0] # theta'


# f(t,y(t))
def f(y1,y2,y3,y4): return [y2,y1*y4**2-1/(y1**2),y4,-y2*y4/y1]

# RK-2
for t in range(tmax):
    K1 = dt*np.array(f(y1[t],y2[t],y3[t],y4[t]))
    K2 = dt*np.array(f(y1[t]+K1[0]/2,y2[t]+K1[1]/2,y3[t]+K1[2]/2,y4[t]+K1[3]/2))
    y1.append(y1[t]+K2[0])
    y2.append(y2[t]+K2[1])
    y3.append(y3[t]+K2[2])
    y4.append(y4[t]+K2[3])


# Coordenades cartesianes (UA)
x = np.array(y1)*np.cos(y3)*ri/1.496e11
y = np.array(y1)*np.sin(y3)*ri/1.496e11

# Representació de l'òrbita
plt.figure(figsize=(8,8))

plt.plot(x,y,label="Òrbita de la Terra")
plt.scatter(0,0,color="orange",s=180,label="Sol",zorder=3)
plt.scatter(x[0],y[0],color="red",s=35,label="Posició inicial",zorder=3)

plt.xlabel("x (UA)")
plt.ylabel("y (UA)")
plt.title("Òrbita de la Terra al voltant del Sol")

plt.axis("equal")
plt.grid(True,linestyle="--",alpha=0.5)
plt.legend()
plt.show()
