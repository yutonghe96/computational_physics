### Project Name and link to the repository

Ternary System Orbit, https://github.com/pitt1321/Ternary-System-Orbit : Tyler Duddy, Yutong He

---
# Ternary-System-Orbit
PHYS 1321 Final Project
Tyler Duddy and Yutong He

----
## Current Project Progress: (as of 11/18/2016)
We don't have any "test cases" per se, but we still made a lot of progress today/this week

We've realized the difficulty in finding the orbit of a planet anywhere inside the radius of the outermost star in a ternary system orbit, so we've pivoted a little in terms of path.

We now plan to simulate the orbit of a planet outside the system, orbiting the same center of mass, and to that end find the habitable zone for a planet by finding the habitable zone from all 3 stars individually and then finding the overlap.

So far we've managed to:
* Simulate a variety of Ternary Orbits
* Simulate a planet orbiting that central center of mass

## Update as of 11/21

In order to plot the habitable zone of three stars, we'll want to find the places where the flux on an earth sized planet would allow that planet to stay at a habitable temperature. 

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

