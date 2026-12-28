import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "STIXGeneral"],
    "mathtext.fontset": "stix",
    "font.size": 22,
    "axes.labelsize": 28,
    "xtick.labelsize": 18,
    "ytick.labelsize": 18,
    "legend.fontsize": 24,
})


# Constants inicials
G = 6.67430*10**(-11) # m3/(kg*s2)
M = 1.989*10**30 # kg (massa del sol)
ri = 152.100 * 10**9 # m
MT = 5.972*10**24 # kg (massa terra)
ML=7.342*10**22 # kg (massa lluna)
muT= MT/M #relacions de masa
muL = ML/M
d_ap = 405500*10**3    # m, distància a l'apogeu (NASA)
v_ap = 970       # m/s, velocitat a l'apogeu (NASA)
inc = np.radians(5.145) #desplaçament de la lluna respcte el pla terra sol
vi = 29.29*10**3 # m/s tangencial
thetai = 0 # rad
t0 = (ri**3/(G*M))**(1/2)

# Variables normalitzades
r0 = 1 # r/ri
v0 = 0 # En el punt de r màxim, la velocitat radial és 0
theta0 = 0 # comencem a theta 0
w0 = (ri/(G*M))**(1/2)*vi # (r0/GM)**1/2 * vi
d = d_ap/ri # distancia terra-lluna
vrel = (ri/(G*M))**0.5 * v_ap #normalitzar la velocitat relativa
fL = ML/(MT + ML) #posició CM

# Variables òrbita
e = 1 - w0**2 # e + w0^2 = 1
a = 1/(1+e) # Semieix major adimensional a = ri/(1+e)
n = a**(-3/2) # Moviment mitjà adimensional



def RK2(dt):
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
      K1 = dt*np.array(f(y1[t],y2[t],y3[t],y4[t]))
      K2 = dt*np.array(f(y1[t]+K1[0]/2,y2[t]+K1[1]/2,y3[t]+K1[2]/2,y4[t]+K1[3]/2))
      y1.append(float(y1[t]+K2[0]))
      y2.append(float(y2[t]+K2[1]))
      y3.append(float(y3[t]+K2[2]))
      y4.append(float(y4[t]+K2[3]))

  return y1, y3

def RK4(dt):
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

  return y1, y3

def RK2l(dt,r,theta):

  a = 1/(2/ri - vi**2/(G*M))
  T = 2*np.pi*(a/ri)**(3/2)

  tmax = int(T/dt)

  #Llista de condicions inicials, on anirem posant els valors

  rT = np.array([[1 - fL*d, 0.0,0]])
  vT = np.array([[0.0, w0 - fL*vrel*np.cos(inc), -fL*vrel*np.sin(inc)]])
  rL = np.array([[1 + (1 - fL)*d, 0.0, 0.0]])
  vL = np.array([[0.0,w0 + (1 - fL)*vrel*np.cos(inc),(1 - fL)*vrel*np.sin(inc)]])


  def f(rT, vT, rL, vL, muL=muL, muT=muT):
      dif = rL - rT
      aT=-rT/np.linalg.norm(rT)**3+muL*dif/np.linalg.norm(dif)**3
      aL=-rL/np.linalg.norm(rL)**3-muT*dif/np.linalg.norm(dif)**3
      return[vT, aT,vL,aL]


  # RK-2
  for t in range(tmax):
      K1 = dt*np.array(f(rT[t],vT[t],rL[t],vL[t]))
      K2 = dt*np.array(f(rT[t]+K1[0]/2,vT[t]+K1[1]/2,rL[t]+K1[2]/2,vL[t]+K1[3]/2))
      rT = np.append(rT, [rT[t]+K2[0]], axis=0)
      vT = np.append(vT, [vT[t]+K2[1]], axis=0)

      rL = np.append(rL, [rL[t]+K2[2]], axis=0)
      vL = np.append(vL, [vL[t]+K2[3]], axis=0)

  #Separem els valors en les dues components de cada vector

  xT = rT[:, 0] #posició x terra
  yT = rT[:, 1]#posició y terra
  zT= rT[:,2]

  xL = rL[:, 0] #posició x lluna
  yL = rL[:, 1] #posició y lluna
  zT= rL[:,2]

  xT, yT,zT = rT[:,0]*ri, rT[:,1]*ri,rT[:,2]*ri  #dimensionalitzar terra



  xs = r*np.cos(theta)
  ys = r*np.sin(theta)


  # Distància entre la Terra amb Lluna i sense, en km

  modul = np.sqrt((rT[:,0] - xs)**2 + (rT[:,1] - ys)**2 + rT[:,2]**2)
  dif_rel = modul/r #no cal dimensionar-ho ja que es un factor
  dies = np.arange(tmax+1)*dt*t0/86400
  return dif_rel, dies


def RK4l(dt,r,theta):
  a = 1/(2/ri - vi**2/(G*M))
  T = 2*np.pi*(a/ri)**(3/2)

  tmax = int(T/dt)

  #Llista de condicions inicials, on anirem posant els valors
  rT = np.array([[1 - fL*d, 0.0,0]])
  vT = np.array([[0.0, w0 - fL*vrel*np.cos(inc), -fL*vrel*np.sin(inc)]])
  rL = np.array([[1 + (1 - fL)*d, 0.0, 0.0]])
  vL = np.array([[0.0,w0 + (1 - fL)*vrel*np.cos(inc),(1 - fL)*vrel*np.sin(inc)]])

  # f(t,y(t))
  def f(rT, vT, rL, vL, muL=muL, muT=muT):
      dif = rL - rT
      aT=-rT/np.linalg.norm(rT)**3+muL*dif/np.linalg.norm(dif)**3
      aL=-rL/np.linalg.norm(rL)**3-muT*dif/np.linalg.norm(dif)**3
      return[vT, aT,vL,aL]

  # RK-4
  for t in range(tmax):
      K1 = np.array(f(rT[t],vT[t],rL[t],vL[t]))
      K2 = np.array(f(rT[t]+K1[0]*dt/2,vT[t]+K1[1]*dt/2,rL[t]+K1[2]*dt/2,vL[t]+K1[3]*dt/2))
      K3 = np.array(f(rT[t]+K2[0]*dt/2,vT[t]+K2[1]*dt/2,rL[t]+K2[2]*dt/2,vL[t]+K2[3]*dt/2))
      K4 = np.array(f(rT[t]+K3[0]*dt,vT[t]+K3[1]*dt,rL[t]+K3[2]*dt,vL[t]+K3[3]*dt))
      rT = np.append(rT, [rT[t] + (dt/6)*(K1[0]+2*K2[0]+2*K3[0]+K4[0])], axis=0)
      vT = np.append(vT, [vT[t] + (dt/6)*(K1[1]+2*K2[1]+2*K3[1]+K4[1])], axis=0)
      rL = np.append(rL, [rL[t] + (dt/6)*(K1[2]+2*K2[2]+2*K3[2]+K4[2])], axis=0)
      vL = np.append(vL, [vL[t] + (dt/6)*(K1[3]+2*K2[3]+2*K3[3]+K4[3])], axis=0)
  #Separem els valors en les dues components de cada vector

  xT = rT[:, 0] #posició x terra
  yT = rT[:, 1]#posició y terra
  zT= rT[:,2]

  xL = rL[:, 0] #posició x lluna
  yL = rL[:, 1] #posició y lluna
  zT= rL[:,2]

  xT, yT,zT = rT[:,0]*ri, rT[:,1]*ri,rT[:,2]*ri  #dimensionalitzar terra



  xs = r*np.cos(theta)
  ys = r*np.sin(theta)


  # Distància entre la Terra amb Lluna i sense, en km

  modul = np.sqrt((rT[:,0] - xs)**2 + (rT[:,1] - ys)**2 + rT[:,2]**2)
  dif_rel = modul/r #no cal dimensionar-ho ja que es un factor
  dies = np.arange(tmax+1)*dt*t0/86400
  return dif_rel, dies



yr_rk2001, yth_rk2001 = RK2(0.001)
yr_rk4001, yth_rk4001 = RK4(0.001)
yr_rk20001, yth_rk20001 = RK2(0.0001)
yr_rk40001, yth_rk40001 = RK4(0.0001)

# RK-2 ∆t = 0.001
dif_rk2001, dies0_0012 = RK2l(0.001,yr_rk2001,yth_rk2001)

# RK-4 ∆t = 0.001
dif_rk4001, dies0_0014 = RK4l(0.001,yr_rk4001,yth_rk4001)

# RK-2 ∆t = 0.0001
dif_rk20001, dies0_00012 = RK2l(0.0001,yr_rk20001, yth_rk20001)

# RK-4 ∆t = 0.0001
dif_rk40001, dies0_00014 = RK4l(0.0001,yr_rk40001, yth_rk40001)

plt.figure(figsize=(12,8))

plt.plot(dies0_0012, dif_rk2001, linestyle="-", lw=3.5, color="#D55E00", label=r"RK-2, $\Delta t = 0.001$")
plt.plot(dies0_00012, dif_rk20001, linestyle="-", lw=5, color="#0072B2", label=r"RK-2, $\Delta t = 0.0001$")
plt.plot(dies0_0014, dif_rk4001, linestyle="-", lw=3, color="#E69F00", label=r"RK-4, $\Delta t = 0.001$")
plt.plot(dies0_00014, dif_rk40001, linestyle="-", lw=1  , color="#009E73", label=r"RK-4, $\Delta t = 0.0001$")

plt.gca().yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y*1e5:.1f}'))
plt.xlabel("Temps (dies)")
plt.ylabel(r"Diferència relativa ($\times 10^{-5}$)")
plt.grid(True, linestyle="--", alpha=0.5)
plt.legend(loc="best", fontsize=16)
plt.tick_params(direction='in', top=True, right=True)
plt.tight_layout()
plt.savefig("error_lluna.png", dpi=300, bbox_inches="tight")
plt.show()