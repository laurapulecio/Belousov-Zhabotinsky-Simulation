# Numerical reconstruction (2026)

The 2023 academic project *Modelado de la reacción de Beloúsov-Zhabotinski* (30 November 2023) was a group report; Laura Pulecio developed the recovered source code and reports having written most of the text. The original notebooks and script remain unchanged in `archive/2023`. This reconstruction is a new, independently documented numerical implementation. The report and third-party PDF are not redistributed.

## Models

The reduced Oregonator is implemented exactly as the differential equations in the archived script:

```math
\partial_t u = \epsilon\nabla^2u + \frac{u-u^2-fv(u-q)/(u+q)}{\epsilon},
\qquad \partial_t v = \epsilon\nabla^2 v + u-v.
```

Its default parameters are epsilon = 0.05, q = 0.1, f = 3, calculated directly from the script's constants. These defaults are not a fit to experiments. The script also calculates epsilon2 = 0.1, so the assumed hierarchy epsilon2 much smaller than epsilon is not satisfied numerically; the reduced model is run as specified, not claimed to be a quantitatively valid reduction of the full chemical mechanism. The full three-variable implementation has not been recovered.

The cubic activator–inhibitor system in the separate notebooks is

```math
\partial_t u = a\nabla^2u + u-u^3-v+\kappa,
\qquad \tau\partial_t v = b\nabla^2 v + u-v.
```

Its historical parameters are a = 0.00028, b = 0.005, tau = 0.1, kappa = -0.005. Here u and v are nondimensional fields, not physical concentrations constrained to be positive. Its effective diffusion coefficients are a and b/tau = 0.05.

## Grid and time integration

The modern solver uses a rectangular cell-centred grid, with array shape (ny,nx), and a conservative five-point stencil. Replicated edge values in ghost cells implement a zero normal flux on every external face for both fields. This changes the placement of grid points relative to the original nodal arrays (50 rather than 51 points per unit length at h=0.02). It avoids the original error of imposing boundaries on only one field or on future empty time slices.

Time integration uses explicit Euler with the diffusion CFL condition

```math
\Delta t \leq \frac{1}{2\max(D_u,D_v)(\Delta x^{-2}+\Delta y^{-2})}.
```

This is a diffusion-only bound, not a full nonlinear stability guarantee. Finite checks stop divergent calculations; the last time step is shortened as needed. No clipping is used. Random initial conditions use NumPy's seeded Generator. Only current fields and explicitly requested snapshots are held, instead of allocating both full space–time arrays.

## Linear analysis

Assume an equilibrium U* and perturbations proportional to exp(lambda t) times a spatial Laplacian eigenfunction of eigenvalue -k². The growth rates are the eigenvalues of J - diag(Du,Dv) k². The cubic model has homogeneous equilibrium u*=v*=cbrt(kappa); the Oregonator uses the positive equilibrium root, not its zero equilibrium.

For a two-field system, a stationary diffusion-driven instability requires trace(J)<0, det(J)>0, B=Dv J11+Du J22>0 and B²>4 Du Dv det(J). Finite domains support discrete modes; the cell-centred no-flux eigenvalues are

```math
k_{mn}^2 = 4\sin^2(\pi m/(2N_x))/\Delta x^2
+4\sin^2(\pi n/(2N_y))/\Delta y^2.
```

With equal diffusion, every Oregonator eigenvalue is shifted by -epsilon k²; diffusion alone cannot destabilize its linearly stable positive equilibrium. Oscillations, excitable travelling waves, and stationary Turing patterns are distinct phenomena.

## Validation scope

The initial seven local unittest tests cover constant-field Laplacians, conservation of diffusion, cosine-mode second-order spatial consistency, equilibrium residuals, analytic Jacobians against finite differences, reproducibility, CFL rejection, linear stability, and first-order temporal convergence in a short-time experiment. This is not yet a full nonlinear convergence or experimental validation study.

## Source context

- Original coauthored 2023 report (not redistributed), with references including Field and Noyes' Oregonator framework, Annette F. Taylor's review of the oscillating reaction and J. P. Keener and J. J. Tyson's *Spiral waves in the Belousov-Zhabotinskii reaction* (1986).
- A.J. Tomeu, A.G. Salguero and M.I. Capel, *A Parallel Model for the Belousov-Zhabotinsky Oscillating Reaction with Python and Java* (supplied as background; not redistributed).
