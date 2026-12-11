import numpy as np
import matplotlib.pyplot as plt
from RK4_00001 import y1, y3


# Constants
EPSILON = np.radians(23.44)      # obliquitat de l'eix de la Terra [rad]
R_TERRA = 6371.0                 # radi de la Terra [km]
UA = 1.495978707e8               # unitat astronòmica [km]
OMEGA_SIDERAL = 2*np.pi/86164.1  # velocitat angular de rotació [rad/s]

t_real = np.linspace(0,24*3600*365,628319)

t=np.linspace(0,24*3600,1000)
angle = np.linspace(0,np.pi,1000)

def sol_horitzo(theta, Omega, alpha, beta, r, epsilon=EPSILON,
                R_terra=R_TERRA):
    """
    Vector direcció cap al Sol en el SR de l'horitzó del punt de la superfície,
    en l'ordre (Amunt, Est, Nord), dividit per r (adimensional).

    Entrades
    --------
    theta   : angle orbital theta(t) [rad]       (escalar o array)
    Omega   : angle de rotació de la Terra [rad] (escalar o array, Omega = Omega_0 + omega*t)
    alpha   : latitud del punt [rad]
    beta    : longitud del punt [rad]
    r       : distància Terra-Sol r(t) [km]      (escalar o array)
    epsilon : obliquitat [rad]
    R_terra : radi de la Terra [km]
    parallaxi : si és False, ometem el terme rho (translació del centre a la superfície)

    Sortida
    -------
    Array de forma (3, ...) amb les components (Amunt, Est, Nord).
    """
    Phi = Omega + beta                      # Omega i beta només apareixen com a suma
    rho = R_terra / UA

    A = np.cos(theta)*np.cos(epsilon)*np.cos(Phi) + np.sin(theta)*np.sin(Phi)

    amunt = -np.cos(alpha)*A + np.sin(alpha)*np.cos(theta)*np.sin(epsilon) - rho
    est   = np.cos(theta)*np.cos(epsilon)*np.sin(Phi) - np.sin(theta)*np.cos(Phi)
    nord  = np.sin(alpha)*A + np.cos(alpha)*np.cos(theta)*np.sin(epsilon)

    return np.array([amunt, est, nord])


def altura_azimut(v):
    """Altura h i azimut A (des del nord cap a l'est) a partir de (Amunt, Est, Nord)."""
    amunt, est, nord = v
    modul = np.sqrt(amunt**2 + est**2 + nord**2)
    h = np.degrees(np.arcsin(amunt/modul))
    A = np.degrees(np.arctan2(est, nord))-180
    for i in range(len(A)):
        if A[i] < -180:
            A[i] = A[i] + 360
    
    return h, A

s_total = sol_horitzo(y3, OMEGA_SIDERAL*t_real, np.radians(41.5),np.radians(2.1), r=y1)

s_hivern = sol_horitzo(np.pi+1.99*10**(-7)*t,OMEGA_SIDERAL*t,np.radians(41.5),np.radians(2.1),r=1.47*10**8)
s_estiu = sol_horitzo(1.99*10**(-7)*t,OMEGA_SIDERAL*t,np.radians(41.5),np.radians(2.1),r=1.52*10**8)



h_hivern, angle_hivern = altura_azimut(s_hivern)
h_estiu, angle_estiu = altura_azimut(s_estiu)

h, a = altura_azimut(s_total)
plt.plot(a,h)
plt.ylim(0,80)
plt.show()
exit()
plt.plot(angle_hivern, h_hivern, label ='hivern')
plt.plot(angle_estiu,h_estiu, label='estiu')
plt.ylim(0,90)
plt.legend()
plt.show()

