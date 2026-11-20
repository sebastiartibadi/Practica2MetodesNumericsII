import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter
import numpy as np
import ast

#Latex
plt.rcParams.update({
    # Marges
    "figure.subplot.left": 0.087,
    "figure.subplot.bottom": 0.086,
    "figure.subplot.right": 0.988,
    "figure.subplot.top": 0.940,
    "figure.subplot.wspace": 0.2,
    "figure.subplot.hspace": 0.2,

    # Mida de les fonts
    "font.size": 16,
    "axes.labelsize": 24,
    "axes.titlesize": 24,
    "xtick.labelsize": 13,
    "ytick.labelsize": 13,
    "legend.fontsize": 22,
})

# Paleta de colors:
colors = ["#173F5F", "#20639B", "#3CAEA3",
          "#F6D55C", "#ED553B", "#8E5572"]

# Font dels gràfics (Times New Roman)
plt.rcParams["font.family"] = "serif"
plt.rcParams["font.serif"] = ["Times New Roman"]
plt.rcParams["mathtext.fontset"] = "stix"

# RK-2 dt = 0,001
file = open("r_RK-2_001.txt","r") 
rk2001 = ast.literal_eval(str(file.read()))
file.close()

# RK-2 dt = 0,0001
file = open("r_RK-2_0001.txt","r") 
rk20001 = ast.literal_eval(str(file.read()))
file.close()

# RK-4 dt = 0,001
file = open("r_RK-4_001.txt","r") 
rk4001 = ast.literal_eval(str(file.read()))
file.close()

# RK-4 dt = 0,0001
file = open("r_RK-4_0001.txt","r") 
rk40001 = ast.literal_eval(str(file.read()))
file.close()

# Analitica
file = open("r_analitica.txt","r") 
a = ast.literal_eval(str(file.read()))
file.close()


print(len(rk20001))
print(len(rk2001))
print(len(a))

'''
# Desnormalitzar
Tnee49 = np.array(tempee49)
T_Cee49 = Tnee49 * T_0 -273.15              # °C
Tnee25 = np.array(tempee25)
T_Cee25 = Tnee25 * T_0 -273.15              # °C
Tnei1 = np.array(tempei1)
T_Cei1 = Tnei1 * T_0 -273.15              # °C
Tnei05 = np.array(tempei05)
T_Cei05 = Tnei05 * T_0 -273.15              # °C
Tncn1 = np.array(tempcn1)
T_Ccn1 = Tncn1 * T_0 -273.15              # °C
Tncn05 = np.array(tempcn05)
T_Ccn05 = Tncn05 * T_0 -273.15              # °C
Tna = np.array(tempa)
T_Ca = Tna * T_0 -273.15              # °C


dif_ee25=[]
dif_ee49=[]
dif_ei1=[]
dif_ei05=[]
dif_cn1=[]
dif_cn05=[]

for i in range(101):
    dif_ee25.append(abs(T_Cee25[i]-T_Ca[i]))
    dif_ee49.append(abs(T_Cee49[i]-T_Ca[i]))
    dif_ei1.append(abs(T_Cei1[i]-T_Ca[i]))
    dif_ei05.append(abs(T_Cei05[i]-T_Ca[i]))
    dif_cn1.append(abs(T_Ccn1[i]-T_Ca[i]))
    dif_cn05.append(abs(T_Ccn05[i]-T_Ca[i]))


# Gràfic
eix_x = np.linspace(0,2,101).tolist()


fig, ax = plt.subplots(figsize=(13, 8))

plt.subplots_adjust(right=0.65) # espai per a la llegenda

# Euler explícit 0,49
plt.plot(eix_x, dif_ee49, linestyle="--", color=colors[0],linewidth=1, zorder=3)
plt.scatter(eix_x, dif_ee49, s=15, color=colors[0], zorder=2,label=r"$Euler\ explícit,\ \Delta t=0{,}49\Delta x^2$")

# Euler explícit 0,25
plt.plot(eix_x, dif_ee25, linestyle="--", color=colors[1],linewidth=1, zorder=3)
plt.scatter(eix_x, dif_ee25, s=15, color=colors[1], zorder=2,label=r"$Euler\ explícit,\ \Delta t=0{,}25\Delta x^2$")

# Euler implícit 1
plt.plot(eix_x, dif_ei1, linestyle="--", color=colors[2],linewidth=1, zorder=3)
plt.scatter(eix_x, dif_ei1, s=15, color=colors[2], zorder=2,label=r"$Euler\ implícit,\ \Delta t=\Delta x^2$")

# Euler implícit 0,5
plt.plot(eix_x, dif_ei05, linestyle="--", color=colors[3],linewidth=1, zorder=3)
plt.scatter(eix_x, dif_ei05, s=15, color=colors[3], zorder=2,label=r"$Euler\ implícit,\ \Delta t=0{,}5\Delta x^2$")

# Crank-Nicolson 1
plt.plot(eix_x, dif_cn1, linestyle="--", color=colors[5],linewidth=1, zorder=3)
plt.scatter(eix_x, dif_cn1, s=15, color=colors[5], zorder=2,label=r"$Crank\text{-}Nicolson,\ \Delta t=\Delta x^2$")

# Crank-Nicolson 0,5
plt.plot(eix_x, dif_cn05, linestyle="--", color=colors[4],linewidth=1, zorder=3)
plt.scatter(eix_x, dif_cn05, s=15, color=colors[4], zorder=2,label=r"$Crank\text{-}Nicolson,\ \Delta t=0{,}5\Delta x^2$")


plt.grid(True, linestyle="--", color="gray", alpha=0.25, linewidth=0.3)
plt.title("Error absolut respecte funció analítica", pad=12)
plt.xlabel("Posició (cm)")
plt.ylabel(r"|Error absolut| ($\times 10^{-3}$ ºC)")
plt.gca().yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y*1e3:.1f}'))
plt.legend(loc="center left",bbox_to_anchor=(1.02, 0.5),frameon=True,edgecolor="black",fontsize=20)
plt.show()'''