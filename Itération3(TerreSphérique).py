# -*- coding: utf-8 -*-
"""
Created on Thu May 15 18:26:27 2025

@author: akram
"""

import numpy as np
import matplotlib.pyplot as plt
import math
import os


# Constantes 
# Pour plus de réalisme, j'ai pris la liberté d'étoffer mon modèle de gravitation
# en prenant cette fois non pas le poids de la capsule mais la force d'attraction
# gravitationnelle

G = 6.67430e-11 # Constante de gravitation
M = 5.972e24 # masse de la Terre
R_terre = 6371000 # Rayon de la Terre
S = 12.5 # Surface du bouclier thermique
m = 6500 # Masse de la capsule 
Cd = 1.42 # Coefficient de traînée moyen d'une capsule spatiale
Cl = 0 # Coefficient de portance moyen d'une capsule
C_q = 1.705*10**(-4) # Constante de flux thermique associée à une capsule Apollo
omega = 7.3*10**(-5) # Vecteur rotation de la Terre

# Conditions initiales
h0 = 120000 # Altitude initiale
v0 = 10500 # Vitesse initiale
gamma0 = np.radians(-6.4) # Angle d’entrée initial (rad)

r0 = R_terre + h0
vr0 = v0 * np.sin(gamma0)
vphi0 = v0 * np.cos(gamma0)
phi0 = 0.0 # Angle initial en coordonnées sphériques


dt = 0.1 # Pas temporel
t_max = 700  # Durée d'intégration
iter = int(t_max / dt) # Nombre d'itérations

r = [None]*iter
vr = [None]*iter
phi = [None]*iter
vphi = [None]*iter
gamma = [None]*iter
t = [None]*iter
h = [None] * iter
x = [None] * iter
vabs = [None] * iter
q = [None] * iter
Temp = [None] * iter
z = [None] * iter

r[0] = r0
vr[0] = vr0
phi[0] = phi0
vphi[0] = vphi0
gamma[0] = gamma0
h[0] = r0-R_terre
t[0] = 0
x[0] = r[0]*np.sin(phi[0])
vabs[0] = np.sqrt(vr[0]**2 + vphi[0]**2)
q[0] = 0
Temp[0] = 0 # Température initiale en Kelvins (vide) 
z[0] = r0

# Ici nous avons rajouté les contributions liées au fait que le référentiel géocentriquen n'est pas galiléen 
# On rajoute donc les forces de Coriolis et centrifuge qui permettent de tenir compte de la 
# rotation de la Terre

def équar(r, vr, vphi, alpha):
    
    v = np.sqrt(vr**2 + vphi**2)
    h = r - R_terre
    
    if h > 80000:
        rho = 1.85e-5 * np.exp(-(h - 80000) / 7000)
    if h <= 80000 and h > 25000:
        rho = 0.030*(((-131.21+0.00299*h+273.1)/216.16))**(-11.388)
    if h <= 25000 and h > 11000:
        rho = 0.2737*np.exp(-(h - 11000) / 6340)   
    if h <= 11000:
        rho = 1.225*((1-(0.0065*h/288.15)))**(5.255)   
        
   

    D = 0.5 * rho * Cd * S * v
    L = 0.5 * rho * Cl * S * v**2
    
    
    Lr = L * np.sin(alpha)
    
    return r * (vphi / r)**2 - G * M / r**2 - D * vr / m + Lr / m + 2*omega*vphi + (omega**2)*r

def équaphi(r, vr, vphi, alpha):
    v = np.sqrt(vr**2 + vphi**2)
    h = r - R_terre 
    
    if h > 80000:
        rho = 1.85e-5 * np.exp(-(h - 80000) / 7000)
    if h <= 80000 and h > 25000:
        rho = 0.030*(((-131.21+0.00299*h+273.1)/216.16))**(-11.388)
    if h <= 25000 and h>11000:
        rho = 0.2737*np.exp(-(h - 11000) / 6340)
    if h <= 11000:
        rho = 1.225*((1-(0.0065*h/288.15)))**(5.255)
        
     
        
    D = 0.5 * rho * Cd * S * v
    L = 0.5 * rho * Cl * S * v**2
    
   
    
    Lphi = L * np.cos(alpha)
    
    return -2 * vr * vphi / r - D * vphi / m + Lphi / m - 2*omega*vr

def flux(r, vabs):
    
    h = r - R_terre
    if h > 80000:
        rho = 1.85e-5 * np.exp(-(h - 80000) / 7000)
    if h <= 80000 and h > 25000:
        rho = 0.030*(((-131.21+0.00299*h+273.1)/216.16))**(-11.388)
    if h <= 25000 and h>11000:
        rho = 0.2737*np.exp(-(h - 11000) / 6340)
    if h <= 11000:
        rho = 1.225*((1-(0.0065*h/288.15)))**(5.255)
    return C_q*(vabs**3)*np.sqrt(rho)


# Après réflexion je ne comprenais pas pourquoi je n'arrivais pas à modéliser 
# une trajectoire de skip, c'est ainsi que j'ai décidé que la capsule modifierait
# elle-même son angle d'attaque et donc la direction de sa portance
# ce qui est le cas dans la réalité !


def Cl_altitude(h): # On conditionne la valeur du coefficient de portance à l'altitude
    
    if h > 80000:
        return 0.05
    elif h > 50000:
        return 0.35
    elif h > 30000:
        return 0.3
    else:
        return 0.3
    
for i in range(iter-1):
    
    alpha = np.arctan(vr[i]/vphi[i])
    
    if h[i] < 80000 and h[i] > 20000:
        alpha = np.arctan(vr[i]/vphi[i])+np.radians(35)*np.sin(t[i]/150)
    
    Cl = Cl_altitude(h[i])
    # Intégration selon r 
    
    k1 = dt*(vr[i]) 
    l1 = dt*équar(r[i], vr[i], vphi[i], alpha)
    
    k2 = dt*(vr[i]+0.5*l1)
    l2 = dt*équar(r[i] + 0.5 * k1, vr[i]+0.5*l1, vphi[i], alpha)
    
    k3 = dt*(vr[i]+0.5*l2)
    l3 = dt*équar(r[i] + 0.5 * k2, vr[i]+0.5*l2, vphi[i], alpha)
    
    k4 = dt*(vr[i]+l3)
    l4 = dt*équar(r[i]+k3, vr[i]+l3, vphi[i], alpha)
    
    r[i+1] = r[i] + (1/6)*(k1+2*k2+2*k3+k4)
    vr[i+1] = vr[i] + (1/6)*(l1+2*l2+2*l3+l4)
    
    
    # Intégration selon phi
    
    k1 = dt*(vphi[i])/r[i]
    l1 = dt*équaphi(r[i], vr[i], vphi[i], alpha)
    
    k2 = dt*(vphi[i]+0.5*l1)/r[i]
    l2 = dt*équaphi(r[i], vr[i], vphi[i]+0.5*l1, alpha)
    
    k3 = dt*(vphi[i]+0.5*l2)/r[i]
    l3 = dt*équaphi(r[i], vr[i], vphi[i]+0.5*l2, alpha)
    
    k4 = dt*(vphi[i]+l3)/r[i]
    l4 = dt*équaphi(r[i]+k3, vr[i]+l3, vphi[i], alpha)
    
    phi[i+1] = phi[i] + (1/6)*(k1+2*k2+2*k3+k4)
    vphi[i+1] = vphi[i] + (1/6)*(l1+2*l2+2*l3+l4)
    
    
    #Incrémentation du temps
    
    t[i+1] = t[i] + dt
    
    # Remplissage des tableaux annexes
    
    x[i+1] = r[i+1]*np.sin(phi[i+1]) # Position sur repère cartésien
    z[i+1] = r[i+1]*np.cos(phi[i+1]) # Idem
    h[i+1] = r[i+1]-R_terre # Altitude par rapport au sol
    vabs[i+1] = np.sqrt(vr[i+1]**2 + vphi[i+1]**2) # Norme de la vitesse
    q[i+1] = flux(r[i+1], vabs[i+1]) # Flux thermique sur le véhicule
    
    if vabs[i+1] < 80 and S < 700: # Déploiement progressif des parachutes
        S = S + 5

for i in range(iter):
    
    # Calcul de la température (on a pris un modèle très très simple)
    
    Temp[i] = (q[i]/(0.9*5.67*10**(-8)))**(1/4) 
    

fig, ax = plt.subplots(figsize=(20, 20))
x_km = np.array(x) / 1000
z_km = np.array(z) / 1000
R_terre_km = R_terre / 1000

ax.plot(x_km, z_km, 'k', label='Trajectoire')

terre = plt.Circle((0, 0), R_terre_km, color='blue', alpha=0.3, label='Terre')
ax.add_patch(terre)


epaisseur_atmosphere_km = 120
atmosphere = plt.Circle((0, 0), R_terre_km + epaisseur_atmosphere_km, 
                        color='darkblue', alpha=0.1, label='Atmosphère')
ax.add_patch(atmosphere)

ax.set_aspect('equal', adjustable='box')
ax.set_xlim(-200, max(x_km)+200)
ax.set_ylim(R_terre_km-700, R_terre_km+200)

ax.set_xlabel('Distance horizontale (km)')
ax.set_ylabel('Altitude (km)')
ax.set_title('Trajectoire de la rentrée atmosphérique (vue réaliste)')
ax.grid()
ax.legend()
plt.show()



plt.figure(figsize=(18, 5))
plt.subplot(1, 3, 1)
x_km = np.array(x) / 1000
h_km = np.array(h) / 1000
plt.plot(x_km, h_km, 'k')
plt.xlim(0, max(x_km))
plt.ylim(0, max(h_km))
plt.xlabel('Distance (km)')
plt.ylabel('Altitude (km)')
plt.grid()
plt.title('Trajectoire de la rentrée atmosphérique')

# Annexe :

# Calcul de l'accélération

acceleration_totale_g = [None] * iter # Calcul de l'accélération

for i in range(1, iter):
    
    # Accélération en m/s²
    
    acceleration_magnitude = (vabs[i] - vabs[i-1]) / dt
    
    # Accélération en G
    
    acceleration_totale_g[i] = abs(acceleration_magnitude) / 9.81


plt.subplot(1, 3, 2)
plt.plot(t, acceleration_totale_g, label="Accélération en g", color="red")
plt.xlabel("Temps (s)")
plt.ylabel("Accélération (g)")
plt.title("Accélération totale de la capsule pendant la rentrée atmosphérique (en g)")
plt.grid()
plt.legend()

plt.subplot(1, 3, 3)
plt.plot(t, vabs, label="Vitesse en m/s", color="red")
plt.xlabel("Temps (s)")
plt.ylabel("Vitesse (m/s)")
plt.title("Vitesse en fonction du temps")
plt.grid()
plt.legend()
plt.show()

# Résumé textuel du vol

print("\n Vous avez parcouru une distance totale de", int(max(x))/1000, "km")
print("\n Votre vitesse à l'atterrissage est de", int(min(vabs))*3.6, "km/h")
    
print("\n Le flux thermique est monté jusqu'à :", int(max(q)), "W/m²")
print("\n La température a atteint la valeur maximale de :", int(max(Temp))-273.15, "degrés pendant la rentrée atmosphérique")


for i in range(iter):
    if h[i] < 0:
        print("\n Le vol a duré", int(t[i]), "secondes")
        break
    elif h[i] > h0+5000:
        print("\n ! Vous avez raté votre rentrée atmosphérique et dérivez désormais dans l'espace !")
        break


if min(vabs) > 14:
    print("\n ! Vos astronautes sont morts !")
if min(vabs) < 14:
    print("\n Bon retour sur Terre \o/")
    
    
# Note post-code : On observe que cette simulation est assez réaliste
# dans le fait qu'elle simule aussi un phénomène de rentrée atmosphérique ratée
# si l'angle de rentrée se fait en dehors des limites imposées aux capsules Apollo
# < 5.5 degrés
# on rate la rentrée atmosphérique et on finit par dériver en orbite instable
# autour de la Terre

# Pour observer ce phénomène il suffit juste de modifier la condition initiale 
# d'angle


