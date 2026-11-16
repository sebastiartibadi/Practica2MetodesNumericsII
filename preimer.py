import numpy as np
import matplotlib.pyplot as plt

# Paràmetres
M_sol = 1.989e30  # Massa del Sol en kg
G = 6.67430e-11  # Constant de gravitació universal en m³/(kg·s²)
m = 5.972e24  # Massa de la Terra en kg
r0 = 1
v0 = 1
th0 = 1
w0 = 1
t = 0
dt=0.1
tmax =1000

def F(r):
    return -G * M_sol * m / r**2



r = [r0]
w=[w0] 
v = [v0]
for t in range(tmax):
    t = t +dt
    #primer el de v'
    #K1v=dt*(1/m)*(F(r[t])+m*r[t]*w[t]**2) = ksv
    v.append(v[t]+dt*(1/m)*(F(r[t])+m*r[t]*w[t]**2))

    #ara fem les oimegas
    K1w=dt*(-2*v[t]*(w[t]))/r[t]
    k2w=dt*(-2*v[t]*(w[t]+K1w/2))/r[t]
    w.append(w[t]+k2w)

    




def RK_2(f, y0, dt, tmax):

    
    for t in range(tmax):
        t = t + dt

t=0































def runge_kutta_2(f, r0, v0, dt, t_max):
    n_steps = int(t_max / dt)
    r = np.zeros((n_steps, 2))
    v = np.zeros((n_steps, 2))
    r[0] = r0
    v[0] = v0

    for i in range(n_steps - 1):
        k1_v = f(np.linalg.norm(r[i])) * (r[i] / np.linalg.norm(r[i]))
        k1_r = v[i]

        k2_v = f(np.linalg.norm(r[i] + k1_r * dt)) * ((r[i] + k1_r * dt) / np.linalg.norm(r[i] + k1_r * dt))
        k2_r = v[i] + k1_v * dt

        r[i + 1] = r[i] + (k1_r + k2_r) * dt / 2
        v[i + 1] = v[i] + (k1_v + k2_v) * dt / 2

    return r, v