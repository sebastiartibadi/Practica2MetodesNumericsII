import matplotlib.pyplot as plt
import numpy as np
import ast

# Constants
G = 6.67430*10**(-11)
M = 1.989*10**30
ri = 152.100*10**9
q = np.pi/180

# Temps
dt = 0.0001
t0 = (ri**3/(G*M))**(1/2)
pas = dt*t0
T = 365*24*60*60
N = int(T/pas)
resta = T - N*pas

# Constants del Sol
sigma = 5.670400*10**(-8)
Rsol = 695700*10**3
Tsol = 5772

# Constants de la placa solar
area = 2
rendiment = 0.20

# Angles
e = 23.44*q
beta = 41.501096*q
gamma = 2.109157*q

alfa = np.linspace(0,np.pi/2,46)
eta = np.linspace(0,2*np.pi,73)

# RK-4 dt = 0,0001
file = open("r_RK-4_0001.txt","r")
radi = np.array(ast.literal_eval(str(file.read())))*ri
file.close()

file = open("theta_RK-4_0001.txt","r")
theta = np.array(ast.literal_eval(str(file.read())))
file.close()

# Temps en segons
t = np.arange(len(radi))*dt*t0

# Rotació de la Terra sobre si mateixa
u = theta + 14.67*q
omega = 2*np.pi/86164.09

Omega0 = np.arctan2(np.sin(u[0]),np.cos(u[0])*np.cos(e))-gamma
Omega = Omega0 + omega*t

# Vector unitari Terra-Sol
sx = -np.cos(u)*np.cos(e)*np.cos(Omega)-np.sin(u)*np.sin(Omega)

sy = np.cos(u)*np.cos(e)*np.sin(Omega)-np.sin(u)*np.cos(Omega)

sz = np.cos(u)*np.sin(e)

# Components locals del vector Terra-Sol
sE = -sx*np.sin(gamma)+sy*np.cos(gamma)

sN = (-sx*np.sin(beta)*np.cos(gamma)
      -sy*np.sin(beta)*np.sin(gamma)
      +sz*np.cos(beta))

sZ = (sx*np.cos(beta)*np.cos(gamma)
      +sy*np.cos(beta)*np.sin(gamma)
      +sz*np.sin(beta))

sol = [sE,sN,sZ]

# Vector normal a la placa solar
def n(x,y):
    return([np.sin(x)*np.sin(y),
            np.sin(x)*np.cos(y),
            np.cos(x)])

# Producte escalar
def r(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

# Irradiància solar
I = sigma*Tsol**4*(Rsol/radi)**2

# Energia anual generada per la placa solar
def energia(a,i):

    cos_phi = r(n(a,i),sol)

    # Potència generada
    potencia = rendiment*area*I*cos_phi

    # Radiació incident per la cara posterior
    potencia[cos_phi < 0] = 0

    # Durant la nit
    potencia[sZ <= 0] = 0

    # Mètode dels trapezis
    E = pas*(potencia[0]/2 + np.sum(potencia[1:N]) + potencia[N]/2)

    # Últim interval
    Pfinal = potencia[N] + (potencia[N+1]-potencia[N])*resta/pas

    E = E + resta*(potencia[N]+Pfinal)/2

    # Conversió de J a kWh
    return E/(3.6*10**6)


# Energia anual per a cada combinació d'angles
energia_vector = []

Emax = 0

for a in alfa:

    fila = []

    for i in eta:

        E = energia(a,i)

        fila.append(E)

        if E > Emax:
            Emax = E
            alfa_opt = a
            eta_opt = i

    energia_vector.append(fila)

energia_vector = np.array(energia_vector)


# Refinament dels angles òptims
alfa_fina = np.linspace(alfa_opt-2*q,alfa_opt+2*q,41)
eta_fina = np.linspace(eta_opt-5*q,eta_opt+5*q,21)

for a in alfa_fina:
    for i in eta_fina:

        E = energia(a,i)

        if E > Emax:
            Emax = E
            alfa_opt = a
            eta_opt = i


# Resultats
print("Inclinació òptima (graus)",round(alfa_opt/q,1))
print("Azimut òptim (graus)",round(eta_opt/q,1))
print("Energia anual màxima (kWh)",round(Emax,2))
print("Energia anual en horitzontal (kWh)",round(energia(0,0),2))


# Gràfic energia anual
fig,ax = plt.subplots(figsize=(10,6))

mapa = ax.imshow(energia_vector,origin='lower',
                 extent=[-2.5,362.5,-1,91],
                 aspect='auto',cmap='inferno')

fig.colorbar(mapa,ax=ax,label='Energia anual per placa (kWh)')

ax.scatter(eta_opt/q,alfa_opt/q,color='cyan',
           edgecolor='black',s=80,label='Màxim')

ax.set_xlabel("Azimut de la placa (°)")
ax.set_ylabel("Inclinació de la placa (°)")
ax.set_xticks([0,90,180,270,360])

ax.set_title("Energia anual generada per una placa solar a la UAB")

ax.legend()

plt.show()