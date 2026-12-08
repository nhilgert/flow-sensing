# flow-sensing

Code for studying how cells can sense the direction of a flow by secreting
molecules and recapturing them. The flow pushes molecules downstream, so more are
recaptured on one side of the cell. How precisely can a cell read
the flow direction this way?

Particle simulations and numerical PDE solutions were used to check analytical
results in:

- Phys. Rev. Lett. 124, 168101 (2020): https://doi.org/10.1103/PhysRevLett.124.168101

Follow-up study building on this work:

- Phys. Rev. E 106, 024413 (2022): https://doi.org/10.1103/PhysRevE.106.024413

## Repository layout

```
simulation/<Pe>flow/      particle simulations, one folder per Péclet number
                          (0.1, 1, 10, 30, 50, 100)
  particlesim.cpp         the simulation (C++)
  mersenne_twister.hpp    random number generator
  automate2.config        compiles the code and submits a batch of seeds
  autsim.sh               PBS job script for a single seed
pde/                      Mathematica notebooks: numerical solutions of the
                          advection-diffusion PDE
plotting/                 MATLAB scripts and data for the figures
  simplots.m              simulation statistics (mean vs. variance, histograms)
  pdeerr.m                error of the analytical approximation vs. numerics
  patches/                anisotropy and receptor-patch figures
```

In the simulation, molecules are released at the surface of a spherical cell,
diffuse and drift with the flow, and are either absorbed near the surface or lost
at an outer boundary. Captures are counted by angle. The `simulation/` folders
differ only in the Péclet number, set at the top of `particlesim.cpp` along with
the other parameters.

## Running a simulation

```bash
cd simulation/1flow
g++ -O2 particlesim.cpp -o partsim
./partsim <seed> <T>     # e.g. ./partsim 1 200
```

Each run writes `captured<seed>t<T>.txt` with capture counts per angular bin.
For the paper, 1000 seeds per Péclet number were run on a cluster using
`automate2.config`.
