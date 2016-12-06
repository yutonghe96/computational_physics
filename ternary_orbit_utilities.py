from __future__ import division
import numpy as np
from math import *
import matplotlib.pyplot as plt
from pylab import *
import scipy.optimize
from scipy import integrate
from mpl_toolkits.mplot3d import Axes3D


stef_boltz = 5.6703*10**-8 #J /s*m^2*K^4

r_planet = (6.37*10**6)        # meters for an earth sized planet
a_planet = (np.pi*r_planet**2) # m^2, side facing the stars

L = 3.84 * 10**26 # J/s, Luminosity for a sun like star
d = 1.49*10**11   # m, 1 AU in meters
d *= 4            # testing constant to move planet further

G = 1    # Gravitational constant, 1 for simplicity
a = 0.15 # reflectivity for a mars type planet

atm_transmission = 0.48 # fraction of energy allowed by the atmosphere
spec_heat = 840         # Spec_heat of basalt rock, like mars
emmisivity = 0.72       # for Basalt rock
rho = 3000              # kg/m^3 for basalt rock

mass = rho * (4/3) * np.pi * (r_planet**2 - (r_planet-10)**2) # kg, mass of basalt to be heated
flux = L / (4*np.pi*d**2)
energy_absorbed_planet_s = flux*a_planet*atm_transmission
del_temp_s = energy_absorbed_planet_s / (mass * spec_heat)


# Functions 
def energy_emitted_planet_s(elapsed_time):
    return(emmisivity*stef_boltz*a_planet*((del_temp_s * elapsed_time))*atm_transmission)

def orbit_odes(parameter,t):
    G = 1
    [x1,x2,x3 , y1,y2,y3 , vx1,vx2,vx3 , vy1,vy2,vy3 , x4,y4,vx4,vy4]=parameter

    alpha=(np.sqrt(((x2-x1)**2+(y2-y1)**2)))**(3.0)
    beta=(np.sqrt((x3-x1)**2+(y3-y1)**2))**(3.0)
    gamma=(np.sqrt(((x3-x2)**2+(y3-y2)**2)))**(3.0)

    dx1dt=vx1
    dx2dt=vx2
    dx3dt=vx3

    dy1dt=vy1
    dy2dt=vy2
    dy3dt=vy3

    dvx1dt=G*M2*(x2-x1)/alpha+G*M3*(x3-x1)/beta
    dvx2dt=G*M1*(x1-x2)/alpha+G*M3*(x3-x2)/gamma
    dvx3dt=G*M1*(x1-x3)/beta+G*M2*(x2-x3)/gamma

    dvy1dt=G*M2*(y2-y1)/alpha+G*M3*(y3-y1)/beta
    dvy2dt=G*M1*(y1-y2)/alpha+G*M3*(y3-y2)/gamma
    dvy3dt=G*M1*(y1-y3)/beta+G*M2*(y2-y3)/gamma

    dx4dt=vx4
    dy4dt=vy4
    dvx4dt=-G*(M1+M2+M3)*x4/(np.sqrt(x4**2+y4**2)**3)
    dvy4dt=-G*(M1+M2+M3)*y4/(np.sqrt(x4**2+y4**2)**3)

    return np.array([dx1dt,dx2dt,dx3dt , dy1dt,dy2dt,dy3dt , dvx1dt,dvx2dt,dvx3dt , dvy1dt,dvy2dt,dvy3dt , \
                     dx4dt,dy4dt,dvx4dt,dvy4dt])

def t_eq(d):
    return (L*(1-a)/(16*stef_boltz*np.pi*d**2))**(.25)

def plot_orbits(planet_initial_distance=8, planet_initial_vx=0.6):
	"""
	Plots the orbit of a planet around a given ternary star system.

	Inputs
	------
	planet_initial_distance, int (default 8). The distance from the center of mass to the planet in AU
	planet_initial_vx,       int (default 0.6). The initial x component of the planets velocity.

	Returns
	-------
	A 2D plot of the planets orbit around a ternary system
	"""

    t_final = 10**4

    period=np.array([55.501762])

    p1=np.array([0.559064])

    p2=np.array([0.349192])

    name=["Yarn"]

    x01,x02,x03=-1,1,0
    y01,y02,y03=0,0,0
    cmx0,cmy0=x03,y03
    x04,y04=0,planet_initial_distance

    for i in range (1):
        vx01,vx02,vx03=p1[i],p1[i],-2*p1[i]
        vy01,vy02,vy03=p2[i],p2[i],-2*p2[i]
        t=np.linspace(0.0,7*period[i],t_final)

        vx04,vy04=planet_initial_vx,0

        initial=np.array([x01,x02,x03, y01,y02,y03, vx01,vx02,vx03, vy01,vy02,vy03, x04,y04,vx04,vy04])

        orbit=integrate.odeint(orbit_odes,initial,t)
        x1,y1=orbit[:,0],orbit[:,3] # (x1,y1)
        x2,y2=orbit[:,1],orbit[:,4] # (x2,y2)
        x3,y3=orbit[:,2],orbit[:,5] # (x3,y3)

        x4,y4=orbit[:,12],orbit[:,13]
        cmx,cmy=(orbit[:,0]+orbit[:,1]+orbit[:,2])/3,(orbit[:,3]+orbit[:,4]+orbit[:,5])/3
    
        # 2D plot of orbits
        plt.plot(x1,y1,"b",label="Orbit 1")
        plt.plot(x2,y2,"g",label="Orbit 2")
        plt.plot(x3,y3,"r",label="Orbit 3")

        # Orbit of Planet
        plt.plot(x4,y4,"m",label="Orbit 4")
        plt.plot(cmx,cmy,"k",label="Orbit CM")

        # Plot Initial Positions of stars
        plt.plot(x01,y01,"bo",label="Mass 1")
        plt.plot(x02,y02,"go",label="Mass 2")
        plt.plot(x03,y03,"ro",label="Mass 3")

        # Plot Initial Position of Planet
        plt.plot(x04,y04,"mo",label="Mass 4")

        plt.title(name[i])
        plt.xlabel("X")
        plt.ylabel("Y")
        plt.grid(True)
        plt.axis("equal")
        plt.legend(bbox_to_anchor=(1.3,1),numpoints=1)
        plt.show()

def return_orbital_distances(planet_initial_distance=8, planet_initial_vx=0.6):
    t_final = 10**4

    period=np.array([55.501762])

    p1=np.array([0.559064])

    p2=np.array([0.349192])

    name=["Yarn"]

    x01,x02,x03=-1,1,0
    y01,y02,y03=0,0,0
    cmx0,cmy0=x03,y03
    x04,y04=0,planet_initial_distance

    for k in range (1):
        vx01,vx02,vx03=p1[k],p1[k],-2*p1[k]
        vy01,vy02,vy03=p2[k],p2[k],-2*p2[k]
        t=np.linspace(0.0,7*period[k],t_final)

        vx04,vy04 = planet_initial_vx, 0

        initial=np.array([x01,x02,x03, y01,y02,y03, vx01,vx02,vx03, vy01,vy02,vy03, x04,y04,vx04,vy04])

        orbit=integrate.odeint(orbit_odes,initial,t)
        x1,y1=orbit[:,0],orbit[:,3] # (x1,y1)
        x2,y2=orbit[:,1],orbit[:,4] # (x2,y2)
        x3,y3=orbit[:,2],orbit[:,5] # (x3,y3)

        x4,y4=orbit[:,12],orbit[:,13]
        cmx,cmy=(orbit[:,0]+orbit[:,1]+orbit[:,2])/3,(orbit[:,3]+orbit[:,4]+orbit[:,5])/3



        # Distance from each star to planet with arbitrary orbit
        for j in t:
            dist_1=np.sqrt((x4-x1)**2+(y4-y1)**2)*1.49E11
            dist_2=np.sqrt((x4-x2)**2+(y4-y2)**2)*1.49E11
            dist_3=np.sqrt((x4-x3)**2+(y4-y3)**2)*1.49E11
        
        return(dist_1, dist_2, dist_3)


def plot_planet_temp(dist_1,dist_2,dist_3):
    t=np.linspace(0.0,3*period[0],len(dist_1))

    low_temp = np.ones_like(t)*274 # 1c or 34f
    high_temp = np.ones_like(t)*303 # 40c or 86F


    plt.plot(t, t_eq(dist_1), label = "contribution from star 1")
    plt.plot(t, t_eq(dist_2), label = "contribution from star 2")
    plt.plot(t, t_eq(dist_3), label = "contribution from star 3")

    t_total = (t_eq(dist_1)+t_eq(dist_2)+t_eq(dist_3))

    plt.plot(t, low_temp, 'b--', label="coldest habitable zone 274 K")
    plt.plot(t, high_temp, 'r--', label="hottest habitable zone 303 K")

    plt.plot(t, t_total, lw=2, label = "planet surface temp")

    plt.xlabel("Time [y]")
    plt.ylabel("Planet's Surface Temp [K]")
    plt.title("Identifying the Habitable Zone")

    plt.grid(True)
    plt.legend(bbox_to_anchor=(1.7,1.02))

def max_min_temp(dist_1,dist_2,dist_3):
    max_temp = max((t_eq(dist_1)+t_eq(dist_2)+t_eq(dist_3)))
    min_temp = min((t_eq(dist_1)+t_eq(dist_2)+t_eq(dist_3)))
    return(max_temp,min_temp)



