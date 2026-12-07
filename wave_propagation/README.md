# Wave propagation on a 2D lattice

Cardiff University, PXT112 Computational Physics, final group project (December 2019).
Team **HeisenBugs**: Yutong He, Marc Powell, Melanie Cadiou.

Solves the driven 2D wave equation

$$u_{tt} = c^2\nabla^2 u + f(t,x,y)$$

on a square lattice with fixed (zero) boundaries, using second-order finite differences in
space and explicit time stepping, and animates the result.

| File | Contents |
|---|---|
| `wave_propagation.ipynb` | Discretisation, solvers and animations |
| `movie.gif` | Wave driven by a sinusoidal Gaussian source |
| `movie_pulse.gif` | Propagation of an initial pulse |

![Driven wave](movie.gif)
