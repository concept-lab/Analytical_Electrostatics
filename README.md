# Analytical Electrostatics
---------------------------
Copyright (C) 2024-2025 Sergii V. Siryk

Copyright (C) 2024-2025 Vincenzo Di Florio

This software is distributed under the terms of the GNU/GPL licence v3

# Overview
----------

This repository contains a MATLAB script to compute the analytical solution of the Linearized Poisson-Boltzmann equation (LPBE):

$$
-\mathrm{div} \left( \varepsilon_0 \varepsilon_r(\mathbf r) \nabla \varphi \right) + \kappa(\mathbf r)^2 \varphi = \rho^f
$$

for solutes modeled as $N_s$ non-overlapping dielectric spheres $\Omega_{m,i}$ ($i=1,\ldots,N_s$) with the same relative dielectric constant $\varepsilon_{r,m}$. Each sphere, centered at $\mathbf r_i\in\mathbb R^3$, has a radius $R_i$ and contains a fixed centrally-located point charge $q_i$.  The goal is to determine the total self-consistent potential  $\phi(\mathbf r)$  at a given point $\mathbf r\in\mathbb R^3$ in the form described in [1,2,3].

The subfolder **`script / energy+force_ver1`** contains the scripts implementing some analytical results from [5,6] for calculating the energy and forces in a system of $N$ interacting, non-overlapping spherical dielectric particles (each particle $\Omega_i$ is centered at $\mathbf x_i\in\mathbb R^3$ and characterized by its dielectric constant $\varepsilon_i$ and radius $a_i$). The particles are immersed in an unbounded surrounding medium (an electrolyte solution) characterized by a dielectric constant $\varepsilon_\text{sol}$ and a Debye screening length $\kappa^{-1}>0$. The potential inside $\Omega_i$ satisfies the Poisson equation, $\Delta\varphi(\mathbf r)= - \rho_i^f(\mathbf r)/(\varepsilon_i \varepsilon_0)$, whereas in the solvent domain it satisfies the LPBE, $\Delta\varphi(\mathbf r) - \kappa^2 \varphi(\mathbf r) = 0$; at the boundaries of the dielectric media, the potential is subject to the standard transmission-type boundary conditions.

# Description of the scripts
---------------------------

- **`analytical_pb.m`** :   Main script (wrapper) [for [3]].
- **`multi_spheres_cg5.m`** :   Computes the expansion coefficients of the potentials, used for further calculations, and the total energy [OLD].
- **`calc_energy_components0.m`** :   Performs energy partitioning as described in [4].
- **`calculate_potentials1.m`** :   Computes the potential at specified points [OLD].
- **`array_cg15.mat`** :   Pre-computed Clebsch-Gordan coefficients for calculations with n_max<=15 [OLD].
- **`array_cgX_cr.mat`** :   Pre-computed Clebsch-Gordan-based coefficients for calculations with n_max <= X (used in [5,6]); files for higher values of X are available at https://doi.org/10.5281/zenodo.25660350
- **`multi_spheres_cg5_multiple_charges0_sc_all_symm_cr1_L.m`** :   Computes the expansion coefficients of the potentials (which can be used for further calculations) and the total and $\mathcal E^{(0)}$ energies as described in [5].
- **`calculate_forces_via_L_0_scL_.m`** :   Computes the forces acting on particles (using the formulation based on the internal potential coefficients) as described in [6].

# Bibliography
--------------

[1] Siryk, S. V., Bendandi, A., Diaspro, A., & Rocchia, W. (2021). Charged dielectric spheres interacting in electrolytic solution: A linearized Poisson–Boltzmann equation model. The Journal of Chemical Physics, 155 (11), 114114.

[2] Siryk, S. V., & Rocchia, W. (2022). Arbitrary-Shape Dielectric Particles Interacting in the Linearized Poisson–Boltzmann Framework: An Analytical Treatment. The Journal of Physical Chemistry B, 126 (49), 10400-10426.

[3] Di Florio, V., Ansalone, P., Siryk, S. V., Decherchi, S., De Falco, C., & Rocchia, W. (2025). NextGenPB: An analytically-enabled super resolution tool for solving the Poisson-Boltzmann Equation featuring local (de) refinement. Computer Physics Communications, 317, 109816.

[4] Rocchia, W., Alexov, E., & Honig, B. (2001). Extending the applicability of the nonlinear Poisson−Boltzmann equation: multiple dielectric constants and multivalent ions. The Journal of Physical Chemistry B, 105(28), 6507-6514.

[5] Siryk, S. V., & Rocchia, W. (2025). Many interacting particles in solution. I. Screening-ranged expansions of electrostatic potential and energy. arXiv:2512.08407

[6] Siryk, S. V., & Rocchia, W. (2025). Many interacting particles in solution. II. Screening-ranged expansion of electrostatic forces. arXiv:2512.08682

[7] Siryk, S. V., & Rocchia, W. (2025). Many interacting particles in solution. III. Spectral analysis of the associated Neumann--Poincare-type operators. arXiv:2512.08684
