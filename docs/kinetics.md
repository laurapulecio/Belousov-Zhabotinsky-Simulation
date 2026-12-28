# From chemical kinetics to the reduced Oregonator

The original report used a five-step Oregonator mechanism. Write A and B as constant reservoirs, X as the autocatalytic intermediate, Y as inhibitor, Z as oxidized catalyst. The lumped mass-action rates are k1*A*Y, k2*X*Y, k3*A*X, k4*X², and k5*B*Z. The net stoichiometry adopted in the report gives

```math
\dot X=k_1AY-k_2XY+k_3AX-2k_4X^2,
\quad
\dot Y=-k_1AY-k_2XY+\tfrac{f}{2} k_5BZ,
\quad
\dot Z=2k_3AX-k_5BZ .
```

These describe a reduced reaction mechanism, not a detailed elementary mechanism or a laboratory procedure. The units of the effective rates are assumed compatible with the mass-action equations.

Define nondimensional state and time

```math
u=\frac{2k_4X}{k_3A},\quad
v=\frac{k_4k_5BZ}{(k_3A)^2},\quad
w=\frac{k_2Y}{k_3A},\quad t=k_5B\,t_{phys}.
```

Substitution gives

```math
\epsilon\dot u=qw-uw+u-u^2,\qquad
\dot v=u-v,\qquad
\epsilon'\dot w=-(q+u)w+fv,
```

where epsilon = k5 B/(k3 A), epsilon' = 2 k4 k5 B/(k2 k3 A), q = 2 k1 k4/(k2 k3). If w adjusts much faster than u and v, the stationary fast relation is w = fv/(q+u). Substitution yields the two-variable reaction term in the recovered code. The approximation assumes q+u stays away from zero and a separated fast time scale.

With the archived script's constants, epsilon=0.05, epsilon'=0.1, q=0.1; epsilon'/epsilon=2. The assumed small-parameter hierarchy is not satisfied. The comparison uses a stiff Radau integrator, starts on the stationary fast relation and shows decreasing discrepancies as epsilon' decreases. These sensitivity tests hold other parameters fixed; they are not measured parameter values.

The three-field implementation is reconstructed only for homogeneous kinetics. The PDE experiments use the reduced system with the diffusion coefficients in the original script; the original full spatial implementation and physical diffusion coefficients are unavailable. No claim is made to reproduce the original report's figures exactly.
