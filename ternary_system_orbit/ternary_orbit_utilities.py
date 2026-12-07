import numpy as np
from math import *
import matplotlib.pyplot as plt
from pylab import *
import scipy.optimize
from scipy import integrate


stef_boltz = 5.6703*10**-8     #J/s*m^2*K^4

r_planet = (6.37*10**6)        # meters for an earth sized planet
a_planet = (np.pi*r_planet**2) # m^2, side facing the stars

L = 3.84 * 10**26 # J/s, Luminosity for a sun like star
d = 1.49*10**11   # m, 1 AU in meters
d *= 1            # testing constant to move planet further

G = 1
M1 = M2 = M3 = 1
a = 0.30          # reflectivity for a mars type planet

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
    '''
    This is our orbital function containing all ODEs that need to be
    integrated to solve for the orbital paths of all objects. 

    Inputs
    -------
    parameter : a np.array containing 16 elements, initial x,y postion 
                and x,y velocities for each object in question.

    t         : an np.array contianing the initial and final times, and the time
                step to be used. We recommend using np.linspace(0, n*period, 10000),
                where n is the number of periods for the stellar evolution that you
                want to have data for.

    Returns
    -------
    A 16 element np.array ready to be passed in to scipy's ODEint function
    '''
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
    '''
    A function to return the surface equilibrium temperature
    of a planet as a function of its distance to the source
    star.

    Inputs
    -------
    d : an int, float, list, or np.array, the distance from the planet
    to the source star.

    Returns:
    --------
    t_eq : an int, float, list, or np.array, depending on the data type
    of the input, d. This is the equlibrium temperature.
    '''
    return (L*(1-a)/(16*stef_boltz*np.pi*d**2))**(.25)

def plot_orbits(planet_initial_distance=8, planet_initial_vx=0.6, orbit_style=0):
    '''
    This will plot the stars' orbits in 2D, with the planet's orbit
    around it. It contains information neccessary to simulate any 
    of the 16 orbits we found, using the orbit_style parameter.

    Inputs:
    --------
    planet_initial_distance: default 8. An int or float referring to planet's initial
    distance in AU from the center of mass of the system in the y direction.

    planet_initial_vx: default 0.6. An int or float referring to the planet's
    initial velocity in AU/s in the positive x direction. 

    orbit_style: default 0. An int referring to the index of the orbit type you
    wish to simulate. the orbital type reference can be found in the README file


    Returns:
    --------
    A plot of the star's orbital trajectories, titled with the orbital style.

    '''
    period=np.array([6.324449,6.235641,7.003907,63.534541,21.270975,21.270975,\
                     21.270975,28.670278,25.840618,13.865763,\
                     55.501762,17.328370,10.962563,55.789829,54.207599])

    p1=np.array([0.347111,0.306893,0.392955,0.184279,0.080584,0.083300,\
                 0.464445,0.439166,0.383444,0.405916,\
                 0.559064,0.513938,0.282699,0.416822,0.417343])

    p2=np.array([0.532728,0.125507,0.097579,0.587188,0.588836,0.127889,\
                 0.396060,0.452968,0.377364,0.230163,\
                 0.349192,0.304736,0.327209,0.330333,0.313100])

    name=["Figure 8","Butterfly I","Butterfly II","Bumblebee","Dragonfly","Goggles",\
          "Moth I","Moth II","Moth III","Butterfly III",\
         "Yarn","Yin-Yang 1a","Yin-Yang 1b","Yin-Yang 2a","Yin-Yang 2b"]

    x01,x02,x03=-1,1,0
    y01,y02,y03=0,0,0
    cmx0,cmy0=x03,y03
    x04,y04=0,planet_initial_distance

    vx01,vx02,vx03=p1[orbit_style],p1[orbit_style],-2*p1[orbit_style]
    vy01,vy02,vy03=p2[orbit_style],p2[orbit_style],-2*p2[orbit_style]
    t=np.linspace(0.0,14*period[orbit_style],10**4)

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

    plt.title(name[orbit_style])
    plt.xlabel("X")
    plt.ylabel("Y")
    plt.grid(True)
    plt.axis("equal")
    plt.legend(bbox_to_anchor=(1.35,1),numpoints=1)
    plt.show()

def return_orbital_distances(planet_initial_distance=8, planet_initial_vx=0.6, orbit_style=0):
    '''
    A function to determine the distance to a planet, numerically, at every time step
    from each individual star in a ternary orbit.

    Inputs:
    --------
    planet_initial_distance: default 8. An int or float referring to planet's initial
    distance in AU from the center of mass of the system in the y direction.

    planet_initial_vx: default 0.6. An int or float referring to the planet's
    initial velocity in AU/s in the positive x direction. 

    orbit_style: default 0. An int referring to the index of the orbit type you
    wish to simulate. the orbital type reference can be found in the README file

    Returns:
    --------
    dist_1: a list of distances corresponding to different time steps
    '''
    period=np.array([6.324449,6.235641,7.003907,63.534541,21.270975,21.270975,\
                     21.270975,28.670278,25.840618,13.865763,\
                     55.501762,17.328370,10.962563,55.789829,54.207599])
    
    p1=np.array([0.347111,0.306893,0.392955,0.184279,0.080584,0.083300,\
                 0.464445,0.439166,0.383444,0.405916,\
                 0.559064,0.513938,0.282699,0.416822,0.417343])

    p2=np.array([0.532728,0.125507,0.097579,0.587188,0.588836,0.127889,\
                 0.396060,0.452968,0.377364,0.230163,\
                 0.349192,0.304736,0.327209,0.330333,0.313100])

    name=["Figure 8","Butterfly I","Butterfly II","Bumblebee","Dragonfly","Goggles",\
          "Moth I","Moth II","Moth III","Butterfly III",\
         "Yarn","Yin-Yang 1a","Yin-Yang 1b","Yin-Yang 2a","Yin-Yang 2b"]

    x01,x02,x03=-1,1,0
    y01,y02,y03=0,0,0
    cmx0,cmy0=x03,y03
    x04,y04=0,planet_initial_distance

    vx01,vx02,vx03=p1[orbit_style],p1[orbit_style],-2*p1[orbit_style]
    vy01,vy02,vy03=p2[orbit_style],p2[orbit_style],-2*p2[orbit_style]
    
    t=np.linspace(0.0,14*period[orbit_style],10**4)

    vx04,vy04 = planet_initial_vx, 0

    initial=np.array([x01,x02,x03, y01,y02,y03, vx01,vx02,vx03, vy01,vy02,vy03, x04,y04,vx04,vy04])

    orbit=integrate.odeint(orbit_odes,initial,t)
    x1,y1=orbit[:,0],orbit[:,3] # (x1,y1)
    x2,y2=orbit[:,1],orbit[:,4] # (x2,y2)
    x3,y3=orbit[:,2],orbit[:,5] # (x3,y3)

    x4,y4=orbit[:,12],orbit[:,13]
    cmx,cmy=(orbit[:,0]+orbit[:,1]+orbit[:,2])/3,(orbit[:,3]+orbit[:,4]+orbit[:,5])/3

    # Distance from each star to planet with arbitrary orbit
    for step in t:
        dist_1=np.sqrt((x4-x1)**2+(y4-y1)**2)*1.49E11
        dist_2=np.sqrt((x4-x2)**2+(y4-y2)**2)*1.49E11
        dist_3=np.sqrt((x4-x3)**2+(y4-y3)**2)*1.49E11

    return(dist_1, dist_2, dist_3, period)


def plot_planet_temp(dist_1,dist_2,dist_3, orbit_style=0):
    period=np.array([6.324449,6.235641,7.003907,63.534541,21.270975,21.270975,\
                     21.270975,28.670278,25.840618,13.865763,\
                     55.501762,17.328370,10.962563,55.789829,54.207599])

    
    t = np.linspace(0, 14*period[orbit_style],10**4)
    low_temp = np.ones_like(t)*274  # 1c or 34f
    high_temp = np.ones_like(t)*303 # 40c or 86F


    plt.plot(t, t_eq(dist_1), label = "contribution from star 1")
    plt.plot(t, t_eq(dist_2), label = "contribution from star 2")
    plt.plot(t, t_eq(dist_3), label = "contribution from star 3")

    t_total = (t_eq(dist_1)+t_eq(dist_2)+t_eq(dist_3))

    plt.plot(t, low_temp, 'b--', label="coldest habitable zone 274 K")
    plt.plot(t, high_temp, 'r--', label="hottest habitable zone 303 K")

    plt.plot(t, t_total, lw=2, label = "planet surface temp")

    plt.xlabel("Time [s]")
    plt.ylabel("Planet's Surface Temp [K]")
    plt.title("Identifying the Habitable Zone")

    plt.grid(True)
    plt.legend(bbox_to_anchor=(1.7,1.02))


def max_min_temp(dist_1,dist_2,dist_3):
    max_temp = max((t_eq(dist_1)+t_eq(dist_2)+t_eq(dist_3)))
    min_temp = min((t_eq(dist_1)+t_eq(dist_2)+t_eq(dist_3)))
    return(max_temp,min_temp)





    