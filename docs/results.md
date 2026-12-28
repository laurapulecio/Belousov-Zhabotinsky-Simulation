# Numerical evidence and limits

## Historical cases

The seed-42 perturbation of the cubic model (50×50 cells on the unit square, dt=0.001) grew from spatial standard deviation 0.005806 at t=0 to 0.62729 at t=20; see [pattern metrics](../results/pattern_metrics.csv) and [snapshots](../results/turing_perturbation.png). Its homogeneous equilibrium is (-0.170998,-0.170998); trace -9.08772, determinant 0.877205. The continuous stationary instability band is 20.63 < k² < 3037.51. The strongest finite-grid mode (7,4), or symmetry-equivalent mode, has growth 0.497779. The direct small-amplitude test gives growth 0.497717 vs explicit Euler prediction 0.497717. The nonlinear field's dominant DCT mode (8,2) is near the most unstable band, but not necessarily identical to the linear maximizer, as random initial amplitudes and nonlinear interaction matter. The pattern looks persistent over this time span, not proven stationary for all times.

The historical reduced Oregonator uses epsilon=0.05, q=0.1, f=3, equal diffusion 0.05, stable positive equilibrium (0.175765,0.175765). Maximum homogeneous eigenvalue -2.32503. A small perturbation's spatial standard deviation decreased from 0.005779 to 5.59e-10 at t=5. This is a different phenomenon than Turing instability. See [baseline.csv](../results/baseline.csv), [dispersion](../results/dispersion.png) and [mode growth](../results/mode_growth.csv).

## Numerical convergence

The short-time smooth-field refinement uses dt=0.0000625 as temporal reference at fixed 24×24 resolution and a 96×96 spatial reference with fixed small dt. Halving dt approximately halves the RMS discrepancy; halving dx approximately quarters the discrepancy until finite reference resolution matters. This is consistent with first-order Euler and second-order interior spatial discretization. It does not establish convergence of every long-time nonlinear attractor.

![Convergence](../results/convergence.svg)

See [convergence.csv](../results/convergence.csv).

## Three-variable reconstruction

The historical epsilon'/epsilon is 2. Starting on the fast stationary relation, full vs reduced trajectory RMS over 0≤t≤5 is 0.007395 for epsilon'=0.1; at epsilon'=0.0001 it is 0.00002690. The comparison validates the limiting trend for this initial state, not the original experimental chemistry or a universal reduction error bound.

![Reduction comparison](../results/reduction.svg)

See [reduction.csv](../results/reduction.csv).

## New parameter explorations

The inhibitor diffusion scan records maximum finite-grid growth rate and dominant mode for 100 values of b with other cubic-model parameters held fixed.

![Turing scan](../results/turing_scan.svg)

In the reduced Oregonator, with **new** q=0.02 and epsilon=0.05, trace crossings occur at f≈0.600481 and f≈2.114668 with positive determinants. These are candidate Hopf points from local linear criteria; transversality and first Lyapunov coefficients have not been fully established. Late-time u oscillation amplitude (max−min, t≥80) is approximately 0.61061 at f=1.4 and near machine zero in the tested f=0.5 and f=2.5 trajectories. This indicates persistent oscillations over the sampled interval but does not prove uniqueness or global attraction of the cycle.

![Oregonator local stability scan](../results/oregonator_scan.svg)

See [parameter scan](../results/oregonator_scan.csv), [crossings](../results/trace_crossings.csv), [ODE examples](../results/ode_cases.csv) and [Turing scan](../results/turing_scan.csv).

## Finite-amplitude excitation

At **new** q=0.002, f=2.5, epsilon=0.05, the positive homogeneous equilibrium is stable, but a localized pulse (u=0.8 in a radius-0.18 disk) generates a propagating annulus. The outer radius defined by u>0.3 increases from 0.1772 to 1.3571 by t=1; the 3.2×3.2 domain and 160×160 mesh ensure the threshold front remains inside the domain at sampled times. This is a numerical demonstration of excitability with an explicit threshold, not a calibrated physical front speed or a spiral-wave reproduction.

![Pulse](../results/wave.png)

See [wave.csv](../results/wave.csv).

## Scope

The original three-field spatial code is missing. The report and external article are retained outside Git; this repository preserves the supplied original code and notebooks. The numerical models are nondimensional qualitative models; no experimental records or fitted diffusion coefficients are available. The MIT license and contribution statement are included. A CI workflow is configured; its remote run must be checked separately from local tests. Independently compare with experimental data before making quantitative chemical claims. Twelve tests passed locally.
