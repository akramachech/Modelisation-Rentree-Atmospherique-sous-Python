#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Tue Apr 29 14:27:58 2025

@author: CHK4863A
"""
import numpy as np
import matplotlib.pyplot as plt
import math
import os

# Maintenant que tout marche, on va rajouter une force de portance (comme dans la réalité)
# et faire des ajustements aux modèles d'atmosphère 
# Note importante !!! : On a changé la condition pour la stratosphère car sinon la rentrée serait trop violente pour les occupants de la capsule

# Constantes 

m = 5200 # Masse en kg (Capsule Apollo) 
g = 9.81 # Accélération de la pesanteur
S = 16  # Surface frontale d'une capsule Apollo (m**2)
C_d = 1.15
C_l = 0.435

S_para = 90 
# Conditions initiales 

theta = -0.10472 # angle de rentrée atmosphérique (pour capsule Apollo) ~-6degrés
x_0 = 0 # Distance initiale
z_0 = 120000 # Altitude initiale 
v_0 = 11000 # Vitesse initiale de rentrée atmosphérique
v_z0 = v_0*np.sin(theta) # Vitesse initiale selon z
v_x0 = v_0*np.cos(theta) # Vitesse initiale selon x
C_q = 1.705*10**(-4) # Constante de flux thermique associée à une capsule Apollo

# Pas d'intégration 

tmax = 900 # t final
tmin = 0  # t initial
h = 0.1 # Pas d'intégration
iter = int((tmax-tmin)/h)

vx = [None] * iter # Vitesse horizontale 
vz = [None] * iter # Vitesse verticale
x = [None] * iter # Distance en m 
z = [None] * iter # Altitude en m 
t = [None] * iter # Tableau de temps
q = [None] * iter # Flux thermique sur le véhicule
Temp = [None] * iter

vabs = [None] * iter # Norme de la vitesse
vxabs = [None] * iter # Valeur absolue de vx
vzabs = [None] * iter # Valeur absolue de vz
r = [None] * iter # Coordonnée R sphérique
phi = [None] * iter # Coordonnée phi sphérique

t[0] = 0 # On pose t initial
vx[0] = v_x0 # Vitesse horizontale initiale 
vz[0] = v_z0 # Vitesse verticale initiale
z[0] = z_0 # Altitude initiale en m
x[0] = x_0 # Distance initiale en m
q[0] = 0 # Flux thermique nul car pas d'atmosphère
Temp[0] = 300
vxabs[0] = abs(v_x0)
vzabs[0] = abs(v_z0)
vabs[0] = v_0


# On applique Runge-Kunta à  l'équation différentielle qui 
# définit notre problème 
# Or, on est à l'ordre 2, on doit donc réduire ce problème à 
# l'ordre 1 (avec 2 équations)

# On donne le vecteur perpendiculaire à la vitesse en 2D : 
# (vx, vz) --> (-vz, vx)
# On peut donc obtenir des vecteurs unitaires en divisant la norme de vx par v
# et la norme de vz par v    
# Cela nous permettra de modéliser la portance (perpendiculaire à v)

# Modèles d'atmosphère empruntés à la NASA - Atmosphère Standard
    
# Ici on étudie l'axe vertical z 

def équadiffvitvert(vz, vx, z):
    v = np.sqrt(vx**2 + vz**2)
    ux = vx/v
    uz = vz/v
    if z > 80000:
        rho = 0 
    if z <= 80000 and z > 25000:
        rho = 0.0611*(((-131.21+0.00299*z+273.1)/216.16))**(-11.388)
    if z <= 25000 and z > 11000:
        rho = 0.36391*np.exp(-(z - 11000) / 6340)   
    if z <= 11000:
        rho = 1.225*((1-(0.0065*z/288.15)))**(5.255)   
    return -g - 0.5*rho*(v**2)*uz* C_d * S/m + 0.5*rho*C_l*(v**2)*ux * S/m

# Ici on étudie l'axe horizontal x

def équadiffvithoriz(vz, vx, x, z):
    v= np.sqrt(vx**2 + vz**2)
    uz = vz/v
    ux = vx/v 
    if z > 80000:
        rho = 0
    if z <= 80000 and z > 25000:
        rho = 0.0611*(((-131.21+0.00299*z+273.1)/216.16))**(-11.388)
    if z <= 25000 and z>11000:
        rho = 0.36391*np.exp(-(z - 11000) / 6340)
    if z <= 11000:
        rho = 1.225*((1-(0.0065*z/288.15)))**(5.255)
    return -0.5*rho*C_d*(v**2)*ux* S/m + 0.5*rho*C_l*(v**2)*(-uz) * S/m

# On étudie le flux thermique appliqué au véhicule

def flux(z, v):
    if z > 80000:
        rho = 0
    if z <= 80000 and z > 25000:
        rho = 0.0611*(((-131.21+0.00299*z+273.1)/216.16))**(-11.388)
    if z <= 25000 and z>11000:
        rho = 0.36391*np.exp(-(z - 11000) / 6340)
    if z <= 11000:
        rho = 1.225*((1-(0.0065*z/288.15)))**(5.255)
    return C_q*(v**3)*np.sqrt(rho)


        
for i in range(iter-1):
    

    # Modèle simple de Coefficients C_d et C_l (donnés par le professeur)
    # Modèle appliqué à une navette spatiale que l'on applique sur un 
    # vaisseau Apollo
    # if vabs[i] > 3000:
        #C_l = 0.55 
        #C_d = 0.585
    # if vabs[i] >= 3000 and vabs[i] <1000:
       # C_d = 0.075+1.7*10**(-4)*vabs[i] 
        #C_l = 0.1732+1.256*10**(-4)*vabs[i]
    # if vabs[i] < 1000:
        #C_d = 0.245
        #C_l = 0.1732+1.256*10**(-4)*vabs[i]
        
    # Intégration selon z 
    
    k_1 = h*vz[i] 
    j_1 = h*équadiffvitvert(vz[i], vx[i], z[i])
    
    k_2 = h*(vz[i]+0.5*j_1)
    j_2 = h*équadiffvitvert(vz[i]+0.5*j_1, vx[i], z[i] + 0.5 * k_1)
    
    k_3 = h*(vz[i]+0.5*j_2)
    j_3 = h*équadiffvitvert(vz[i]+0.5*j_2, vx[i], z[i] + 0.5 * k_2)
    
    k_4 = h*(vz[i]+j_3) 
    j_4 = h*équadiffvitvert(vz[i]+j_3, vx[i], z[i] + k_3)
    
    z[i+1] = z[i] + (1/6)*(k_1+2*k_2+2*k_3+k_4)
    vz[i+1] = vz[i] + (1/6)*(j_1+2*j_2+2*j_3+j_4)
    
    # Intégration selon x 
    
    l_1 = h*(vx[i]) 
    m_1 = h*équadiffvithoriz(vz[i], vx[i], x[i], z[i])
    
    l_2 = h*(vx[i]+0.5*m_1)
    m_2 = h*équadiffvithoriz(vz[i], vx[i]+0.5*m_1, x[i] + 0.5 * l_1,z[i])
    
    l_3 = h*(vx[i]+0.5*m_2)
    m_3 = h*équadiffvithoriz(vz[i], vx[i]+0.5*m_2, x[i] + 0.5 * l_2,z[i])
    
    l_4 = h*(vx[i]+m_3) 
    m_4 = h*équadiffvithoriz(vz[i], vx[i]+m_3, x[i] + l_3, z[i])
    
    x[i+1] = x[i] + (1/6)*(l_1+2*l_2+2*l_3+l_4)
    vx[i+1] = vx[i] + (1/6)*(m_1+2*m_2+2*m_3+m_4)
    
    vabs[i+1] = np.sqrt(vz[i+1]**2 + vx[i+1]**2)
    vxabs[i+1] = abs(vx[i+1])
    vzabs[i+1] = abs(vz[i+1])
    
    if vabs[i+1] < 50:
        S = 950 # Déploiement du parachute, on a supposé un déploiement instantané par simplicité, à de telles vitesses ça ne serait pas mortel pour les astronautes en terme de décélération
        
    # Flux thermique 
    
    q[i+1] = flux(z[i+1], vabs[i+1])
    
    t[i+1] = t[i]+h # Incrémentation du temps
    
for i in range(iter):
    Temp[i] = (q[i]/(0.9*5.67*10**(-8)))**(1/4)
    
# Affichage des graphiques 

plt.figure(figsize=(18, 8))
plt.subplot(1, 3, 1)
plt.plot(x, z, 'k')
plt.xlim(0, max(x))
plt.ylim(0, max(z))
plt.xlabel('Distance (m)')
plt.ylabel('Altitude (m)')
plt.grid()
plt.title('Trajectoire de la rentrée atmosphérique')


plt.subplot(1, 3, 2)
plt.plot(t, vabs, 'red')
plt.xlabel('Temps (s)')
plt.grid()
plt.xlim(0, max(t))
plt.ylim(0, max(vabs))
plt.ylabel('Vitesse (m/s')
plt.title('Vitesse absolue en fonction du temps')


plt.subplot(1, 3, 3)
plt.plot(vabs, z, 'green')
plt.xlabel('Vitesse (m/s)')
plt.xlim(0, max(vabs))
plt.ylim(0, max(z))
plt.ylabel('Altitude (m)')
plt.grid()
plt.title('Altitude en fonction de la vitesse')



plt.show()

for i in range(iter):
    if z[i] < 0:
        print("\n Le vol a duré", int(t[i]), "secondes")
        break


print("\n Vous avez parcouru une distance totale de", int(max(x))/1000, "km")
print("\n Votre vitesse à l'atterrissage est de", int(min(vabs))*3.6, "km/h")
    
print("\n Le flux thermique est monté jusqu'à :", int(max(q)), "W/m²")
print("\n La température a atteint la valeur maximale de :", int(max(Temp))-273.15, "degrés pendant la rentrée atmosphérique")

if min(vabs) > 14:
    print("\n Vos astronautes sont morts")
if min(vabs) < 14:
    print("\n Bon retour sur Terre \o/")

# On rappelle que tout ça s'est fait avec un modèle de Terre plate ! 
# Certains résultats peuvent différer avec un vrai modèle de Terre ronde (surtout la distance parcourue)
