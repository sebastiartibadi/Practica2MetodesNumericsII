import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation
#definiexio els vecotrs unitaris
q=np.pi/180 #factor per passar de graus a radiants
e=23.44*q
mhu=222*q
theta=44*q
beta=41.50157*q
alfa=np.linspace(0,np.pi/4,50)
eta=np.linspace(0,np.pi/4,50)
gamma=2.1038*q
temps= 365

#vector

def r1(t):
    return([np.cos(mhu*t)*np.cos(theta*t)-np.sin(mhu*t)*np.cos(e)*np.sin(theta*t),
    np.sin(theta*t)*np.sin(mhu*t)+np.cos(mhu*t)*np.cos(e)*np.sin(theta*t),
    np.sin(e)*np.cos(theta*t)])


r2=[np.cos(beta)*np.cos(gamma),np.cos(beta)*np.sin(gamma), np.sin(beta)]
def n(x, y):
    return([np.sin(x)*np.cos(y),np.sin(x)*np.sin(y),np.cos(x)])

potencia_vector=[]
def r (x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]

for j in range(temps):
    for t in alfa:
        for i in eta:
            res=r(n(t,i),np.array(r1(j))-np.array(r2))
            
            point =[t,i, res]
            potencia_vector.append(point)

potencia_vector = np.array(potencia_vector)

print("hola")
print(np.shape(potencia_vector))
print(np.shape(potencia_vector[0]))

P=potencia_vector[:,2].reshape(temps,len(alfa),len(eta))

fig3,ax3=plt.subplots()
mapa=ax3.imshow(P[0], origin='lower', extent=[eta[0],eta[-1],alfa[0],alfa[-1]],
                aspect='auto', cmap='inferno', vmin=P.min(), vmax=P.max())
fig3.colorbar(mapa, ax=ax3, label='Producte escalar')

ax3.set_xlabel("eta (rad)")
ax3.set_ylabel("alfa (rad)")
#funcio d'animació
def actualitzar(moment):
    mapa.set_data(P[moment])
    percentatge = 100 * moment / (temps - 1)
    ax3.set_title(f"Progrés: {percentatge:.1f}%")
    return mapa,

animacio= FuncAnimation(fig3, actualitzar, frames=temps, interval=10, blit=False)
plt.title("Grafic Animació")
plt.show()