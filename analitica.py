
import numpy as np
import matplotlib.pyplot as plt

N = 1000

# Dades de la Terra
a = 152.100 * 10**9 # Semieix major (m)
e = 0.0167 # Excentricitat
T = 365.256*24*3600 # Període orbital (s)
n = 2*np.pi/T # Moviment angular mitjà (rad/s)

# Temps
dt = 3600 # Pas 
t = np.linspace(0, T, N)


# Equacio de Kepler: E - e*sin(E) = n*t
E = np.pi + n*t # Comencem amb pi pq a theta(0) = 0 correspongui a r(0) maxim

# Newton-Rapson
for i in range(100):
    E = E - (E - e*np.sin(E) - (np.pi+  n*t))/(1 - e*np.cos(E))


# r(t) = a(1-e*cos(E(t)))
r = a*(1 - e*np.cos(E))

# theta = theta_0 + 2*arctan(√((1+e)/(1-e))tan(E(t)/2))
theta = 2*np.arctan(np.sqrt((1+e)/(1-e))*np.tan(E/2))

# IMPROTANT EXPLICAR: Canviem el quadrant perquè arctan va entre -pi/2 i pi/2, i necessitem que vagi de 0 a 2pi
theta += np.pi
theta[0] = 0 # theta(0) = 0 (no se pq es dispara a theta(0))


# Normalitzar r
r = r/(a*(1+e))

# Guardar r en 1a volta
with open("r_analitica.txt", "w") as output:
    output.write(str(r.tolist()))

# Guardar theta en 1a volta
with open("theta_analitixa.txt", "w") as output:
    output.write(str(theta.tolist()))

'''
fig, ax = plt.subplots(2, 1, figsize=(9, 7))

ax[0].plot(t/86400, r)
ax[0].set_ylabel("r(t) (adim)")
ax[0].set_xlabel("Temps (dies)")
ax[0].grid()

ax[1].plot(t/86400, theta)
ax[1].set_ylabel(r"$\theta(t)$ (rad)")
ax[1].set_xlabel("Temps (dies)")
ax[1].grid()

plt.tight_layout()
plt.show()'''