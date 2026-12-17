import numpy as np

# Constants (les mateixes que als RK)
G = 6.67430*10**(-11) # m3/(kg*s2)
M = 1.989*10**30 # kg
ri = 152.100 * 10**9 # m
vi = 29.29*10**3 # m/s tangencial
w0 = (ri/(G*M))**(1/2)*vi
e = 1 - w0**2 # e + w0^2 = 1
a = 1/(1+e) # Semieix major adimensional a = ri/(1+e)
n = a**(-3/2) # Moviment mitjà adimensional

# Temps
dt = 0.0001

ai = 1/(2/ri - vi**2/(G*M))
Ti = 2*np.pi*(ai/ri)**(3/2)

tmax = int(Ti/dt)

# Punts per als RK amb dt = 0,0001
tau = np.arange(tmax+1)*dt 


# E + e*sin(E) = n*tau 
E = n*tau # Comencem amb pi + n*tau per començar a l'afeli

# Newton-Raphson
for i in range(100):
    E = E - (E + e*np.sin(E) - n*tau)/(1 + e*np.cos(E))

# r(t) = a(1 + e*cos(E(t)))
r = a*(1 + e*np.cos(E))

# theta = 2*arctan(sqrt((1-e)/(1+e))*tan(Ep/2))
theta = 2*np.arctan(np.sqrt((1-e)/(1+e))*np.tan(E/2))
theta = theta + 2*np.pi*np.floor((E + np.pi)/(2*np.pi)) # L'arctan va entre -pi/2 i pi/2, així que theta va entre -pi i pi

# Guardar r en 1a volta
with open("r_analitica_0001.txt", "w") as output:
    output.write(str(r.tolist()))

# Guardar theta en 1a volta
with open("theta_analitica_0001.txt", "w") as output:
    output.write(str(theta.tolist()))