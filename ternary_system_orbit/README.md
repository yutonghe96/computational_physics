### Project Name and link to the repository

Ternary System Orbit, https://github.com/pitt1321/Ternary-System-Orbit : Tyler Duddy, Yutong He

---
# Ternary-System-Orbit
PHYS 1321 Final Project
Tyler Duddy and Yutong He

----
## File Explanations:

* Ternary Orbit Final Code.ipynb
   * Contains code to execute all of our plots, drawing only on functions imported from ternary_orbit_utilities.py
* Working Final Project Code.ipynb
   * Exactly the same as Ternary Orbit Final Code.ipynb, but has all of the functions explicitly in the notebook.
* Tyler_Duddy_Final_Proj_Code.ipynb and Yutong He Final Project Code.ipynb
   * Contain some functions and markdown cells where you can see the thought processes evolve, but not really useful for seeing what we've accomplished.
* ternary_orbit_utilities.py
   * Contains all of the imports and functions needed to plot orbits, find distances, and plot surface temperatures.
   
----
## Update as of 12/5

* We've gotten code to reliably plot the surface temperature of the planet as a function of distance
* We still need to run some test cases to show it being realisitc

---

1. We hope to design and simulate two types of Ternary Star Systems
    * One with a figure 8 orbit as seen in Homework 8.
    * One that is more like a binary system where one of the stars itself is a binary system.
2. We want to find out what different stable (or unstable) planetary orbits will look like in these two systems.
    * We will try to solve for the Lagrange Points to figure these out.
    * We will use either `RK4`, `ODEint` or the `Velocity Verlet` method to integrate the differential equations
3. Our current guess is that most orbits inside the system will be unstable, but a planet far outside the system could have a stable orbit around the center of mass in a large circle.
   * by inside the system, we mean any planet that is closer to the center of mass than the furthest star
4. We may try to establish a co-rotating frame dentered around either one of the stars, or the center of mass for the system in order to simplify the calculations and the visualizations.
5. We will also try to find out if that planet is habitable using simplified versions of equations on habitable planets.
6. If we are able to get the system to work cleanly, we should be able to implement a 3D component fairly simply using `vpython`.

---

### Timeline

1. November 18th:
   * Test Cases
      * We will write test cases for the orbits, meaning various inital conditions for the planet in the system
      
2. December 9th
   * Calculations
      * We will hopefully have the final code for both the orbits and the habitability of the planets
     
---

### Things to Learn

* Co-Rotating frames
   * Maybe even the solutions to Problem 6 from homework 8 would be helpful
   * UPDATE (11/18): I don't think we'll be using Co-Rotating Frames
* Consider the Velocity Verlet method or RK4
   * or we could stick with the ODEint method
   * but it seems like people online use velcoity verlet
   * UPDATE (11/18): it looks like we'll use ODEint

#### Update on "Things to Learn":
   Turns out we didn't end up using any of these things
