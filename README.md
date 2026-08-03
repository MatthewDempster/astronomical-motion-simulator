# Solar System Simulation Using Runge-Kutta Integration

This project simulates planetary motion by numerically solving the equations of motion for a simplified solar system model.

Newton's law of universal gravitation is used to calculate the acceleration of each body due to gravitational interactions. The resulting differential equations are solved using a fourth-order Runge-Kutta (RK4) numerical integration method.

The simulation models the orbital motion of the planets around the Sun and analyses orbital properties such as orbital periods and kinetic energy evolution.

## Numerical Method

The equations of motion are solved using the fourth-order Runge-Kutta method:

- Positions are updated from velocity:
  - dx/dt = vx
  - dy/dt = vy

- Velocities are updated from gravitational acceleration:
  - dv/dt = acceleration

The gravitational acceleration is calculated from Newton's law:

F = Gm₁m₂/r²

and converted into acceleration for each body.

## Features

- Numerical N-body gravitational simulation.
- RK4 integration for solving coupled differential equations.
- Realistic planetary masses and orbital distances.
- Animated orbital trajectories.
- Collision detection between simulated bodies.
- Orbital period estimation from simulated trajectories.
- Kinetic energy analysis over time.

## Results

The simulation produces:

- Planetary orbital trajectories.
- Estimated orbital periods from numerical data.
- Comparison between simulated behaviour and expected orbital motion.
- Evolution of kinetic energy during the simulation.

## Libraries Used

- Python
- NumPy
- Matplotlib


