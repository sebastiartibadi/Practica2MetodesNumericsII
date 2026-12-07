import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
import pandas as pd
import os
#definiexio els vecotrs unitaris
q=np.pi/180 #factor per passar de graus a radiants
e=23.44*q #angle que està rotada la terra
mhu=1.99*10**(-7) #velocitat terra respecta el sol s
theta=7.2722*10**(-5) #velocitat angular que es mou la terra respecte ella mateixa s
beta=41.50157*q #angle de latitiud
alfa=np.linspace(0,np.pi/4,50)
eta=np.linspace(0,np.pi/4,50)
gamma=2.1038*q #angle de longitud
temps= np.linspace(0,3600*24,24*60)
rt=6387*10**(3)
rs= 109*rt
#tema de treure la nit
import pandas as pd

dades = pd.read_csv("hore_sol.csv")
data = dades["data"]
dia_solstici = dades["dia_des_del_solstici"].to_numpy()
dia_any = dades["dia_de_l_any_natural"].to_numpy()
sortida_sol = dades["surt_el_sol"]
posta_sol = dades["es_pon_el_sol"]
durada_dia = dades["durada_del_dia"]

dia = np.arange(len(dades)) 

#intentare crear una llista amb els minuts que es la hora de sol
min_dia_sortida = pd.to_timedelta(sortida_sol).dt.total_seconds().to_numpy() / 60
min_dia_posta   = pd.to_timedelta(posta_sol).dt.total_seconds().to_numpy() / 60
min_duradadia = pd.to_timedelta(durada_dia + ":00").dt.total_seconds().to_numpy() / 60

# minuts des de les 00:00 del solstici
minutsol = min_dia_sortida + dia*24*60       # surt el sol
minutposta = min_dia_posta + dia*24*60       # es pon el sol



htemps = []

#Poso en una llista de llistes el minut de sortida en el dia i quants minuts dura
for i in range(len(data)):
    htemps.append([min_dia_sortida[i],min_duradadia[i]])
print(htemps)


#vector

def r1(t,t0):
    return([np.cos(e)*(np.cos(mhu*(t+t0))*np.cos(theta*t)-np.sin(mhu*t)*np.sin(theta*t)),
    np.sin(theta*-t)*np.cos(mhu*t)-np.sin(mhu*t)*np.sin(theta*t),
    np.sin(e)*(-np.cos(mhu*t)*np.cos(theta*t)-np.sin(mhu*t)*np.sin(theta*t))])

r2=[np.cos(beta)*np.cos(gamma),np.cos(beta)*np.sin(gamma), np.sin(beta)]
def n(x, y):
    return([np.sin(x-beta)*np.cos(y-gamma),np.sin(x-beta)*np.sin(y-gamma),np.cos(x-beta)])

potencia_vector=[]
def r (x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

instants=[]

for k in dia:
    temps_llum=minutsol[k]+np.linspace(0,min_duradadia[k],20)
    for t in temps_llum:
        instants.append(t)  
        for f in alfa:
            for i in eta:
                v=rs*np.array(r1(t*60,0))-rt*np.array(r2) #mòdul per nomrlitzar despres el r
                vnorm=v/np.linalg.norm(v)
                res=r(n(f,i),vnorm)
                point =[f,i, res]
                potencia_vector.append(point)
        
            

potencia_vector = np.array(potencia_vector)
print(np.max(potencia_vector[:, 2]))
print(np.min(potencia_vector[:, 2]))

P = potencia_vector[:, 2].reshape(len(instants), len(alfa), len(eta))

fig3, ax3 = plt.subplots()
mapa = ax3.imshow(P[0], origin='lower', extent=[eta[0], eta[-1], alfa[0], alfa[-1]],
                  aspect='auto', cmap='inferno', vmin=P.min(), vmax=P.max())
fig3.colorbar(mapa, ax=ax3, label='Producte escalar')

ax3.set_xlabel("eta (rad)")
ax3.set_ylabel("alfa (rad)")

#funcio d'animació
def actualitzar(moment):
    mapa.set_data(P[moment])
    minuts_dia = instants[moment] % (24*60)            # hora del dia en minuts
    ax3.set_title(f"Dia {int(instants[moment] // (24*60)) + 1}  Hora: {int(minuts_dia//60):02d}:{int(minuts_dia%60):02d}")
    return mapa,

animacio = FuncAnimation(fig3, actualitzar, frames=len(instants), interval=50, blit=False)
plt.show()