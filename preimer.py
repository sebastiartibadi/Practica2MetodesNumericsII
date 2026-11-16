import numpy as np
import matplotlib.pyplot as plt

# Paràmetres
M_sol = 1.989e30  # Massa del Sol en kg
G = 6.67430e-11  # Constant de gravitació universal en m³/(kg·s²)
m = 5.972e24  # Massa de la Terra en kg
r0 = 1
v0 = 1
theta0 = 1
omega0 = 1
t = 0


def F(r):
    return -G * M_sol * m / r**2




for i in range(passos_t):
    t = t +dt
    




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