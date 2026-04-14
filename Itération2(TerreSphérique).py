# -*- coding: utf-8 -*-
"""
Created on Fri May  9 12:12:37 2025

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
Cd = 1.4 # Coefficient de traînée moyen d'une capsule spatiale
Cl = 0.42 # Coefficient de portance moyen d'une capsule
C_q = 1.705*10**(-4) # Constante de flux thermique associée à une capsule Apollo


# Conditions initiales
h0 = 122000 # Altitude initiale
v0 = 11000 # Vitesse initiale
gamma0 = np.radians(-6.45) # Angle d’entrée initial (rad)

r0 = R_terre + h0
vr0 = v0 * np.sin(gamma0)
vphi0 = v0 * np.cos(gamma0)
phi0 = 0.0 # Angle initial en coordonnées sphériques


dt = 0.1 # Pas temporel
t_max = 560  # Durée d'intégration
iter = int(t_max / dt)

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

def équar(r, vr, vphi):
    
    v = np.sqrt(vr**2 + vphi**2)
    h = r - R_terre
    
    if h > 80000:
        rho = 1.85e-5 * np.exp(-(h - 80000) / 7000)
    if h <= 80000 and h > 40000:
        rho = 0.0611*(((-131.21+0.00299*h+273.1)/216.16))**(-11.388)
    if h <= 40000 and h > 11000:
        rho = 0.36391*np.exp(-(h - 11000) / 6340)   
    if h <= 11000:
        rho = 1.225*((1-(0.0065*h/288.15)))**(5.255)   
    D = 0.5 * rho * Cd * S * v
    L = 0.5 * rho * Cl * S * v
    return r * (vphi / r)**2 - G * M / r**2 - D * vr / m - L * vphi / m

def équaphi(r, vr, vphi):
    v = np.sqrt(vr**2 + vphi**2)
    h = r - R_terre 
    
    if h > 80000:
        rho = 1.85e-5 * np.exp(-(h - 80000) / 7000)
    if h <= 80000 and h > 40000:
        rho = 0.0611*(((-131.21+0.00299*h+273.1)/216.16))**(-11.388)
    if h <= 40000 and h>11000:
        rho = 0.36391*np.exp(-(h - 11000) / 6340)
    if h <= 11000:
        rho = 1.225*((1-(0.0065*h/288.15)))**(5.255)
    D = 0.5 * rho * Cd * S * v
    L = 0.5 * rho * Cl * S * v
    return -2 * vr * vphi / r - D * vphi / m + L * vr / m

def flux(r, vabs):
    
    h = r - R_terre
    if h > 80000:
        rho = 1.85e-5 * np.exp(-(h - 80000) / 7000)
    if h <= 80000 and h > 25000:
        rho = 0.0611*(((-131.21+0.00299*h+273.1)/216.16))**(-11.388)
    if h <= 25000 and h>11000:
        rho = 0.36391*np.exp(-(h - 11000) / 6340)
    if h <= 11000:
        rho = 1.225*((1-(0.0065*h/288.15)))**(5.255)
    return C_q*(vabs**3)*np.sqrt(rho)


for i in range(iter-1):
    
    # Intégration selon r 
    
    k1 = dt*(vr[i]) 
    l1 = dt*équar(r[i], vr[i], vphi[i])
    
    k2 = dt*(vr[i]+0.5*l1)
    l2 = dt*équar(r[i] + 0.5 * k1, vr[i]+0.5*l1, vphi[i])
    
    k3 = dt*(vr[i]+0.5*l2)
    l3 = dt*équar(r[i] + 0.5 * k2, vr[i]+0.5*l2, vphi[i])
    
    k4 = dt*(vr[i]+l3)
    l4 = dt*équar(r[i]+k3, vr[i]+l3, vphi[i])
    
    r[i+1] = r[i] + (1/6)*(k1+2*k2+2*k3+k4)
    vr[i+1] = vr[i] + (1/6)*(l1+2*l2+2*l3+l4)
    
    
    # Intégration selon phi
    
    k1 = dt*(vphi[i])/r[i]
    l1 = dt*équaphi(r[i], vr[i], vphi[i])
    
    k2 = dt*(vphi[i]+0.5*l1)/r[i]
    l2 = dt*équaphi(r[i], vr[i], vphi[i]+0.5*l1)
    
    k3 = dt*(vphi[i]+0.5*l2)/r[i]
    l3 = dt*équaphi(r[i], vr[i], vphi[i]+0.5*l2)
    
    k4 = dt*(vphi[i]+l3)/r[i]
    l4 = dt*équaphi(r[i]+k3, vr[i]+l3, vphi[i])
    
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
    
    if vabs[i+1] < 80:
        S = 950 # Déploiement du parachute, on a supposé un déploiement instantané par simplicité, à de telles vitesses ça ne serait pas mortel pour les astronautes en terme de décélération
        

for i in range(iter):
    
    # Calcul de la température (on a pris un modèle très très simple)
    
    Temp[i] = (q[i]/(0.9*5.67*10**(-8)))**(1/4) 
    


# Affichage du graphique de la trajectoire
fig, ax = plt.subplots(figsize=(20, 20))
ax.plot(x, z, 'k', label='Trajectoire')

# Cercle représentant la Terre (vue en coupe réelle)

terre = plt.Circle((0, 0), R_terre, color='blue', alpha=0.3, label='Terre')
ax.add_patch(terre)


ax.set_aspect('equal', adjustable='box')


ax.set_xlim(-20000, max(x)+20000)
ax.set_ylim(R_terre-400000, R_terre+200000)

ax.set_xlabel('Distance horizontale (m)')
ax.set_ylabel('Altitude (m)')
ax.set_title('Trajectoire de la rentrée atmosphérique (vue réaliste)')
ax.grid()
ax.legend()
plt.show()

plt.figure(figsize=(18, 8))
plt.subplot(1, 3, 1)
x_km = np.array(x) / 1000
h_km = np.array(h) / 1000
plt.plot(x_km, h_km, color="red")
plt.xlim(0, max(x_km))
plt.ylim(0, max(h_km))
plt.xlabel('Distance (km)')
plt.ylabel('Altitude (km)')
plt.grid()
plt.title('Trajectoire de la rentrée atmosphérique')


plt.subplot(1, 3, 2)
plt.plot(t, Temp, color="red")
plt.xlim(0, max(t))
plt.ylim(0, max(Temp)+200)
plt.xlabel('Temps (s)')
plt.ylabel('Température (Kelvins)')
plt.grid()
plt.title('Évolution de la température au cours du temps')

plt.subplot(1, 3, 3)
plt.plot(t, vabs, color="red")
plt.xlim(0, max(t))
plt.ylim(0, max(vabs))
plt.xlabel('Temps (s)')
plt.ylabel('Température (Kelvins)')
plt.grid()
plt.title('Vitesse absolue en fonction du temps')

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