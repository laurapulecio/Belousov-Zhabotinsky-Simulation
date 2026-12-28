"""Cell-centred finite-volume diffusion with explicit Euler time stepping."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Grid:
    nx: int
    ny: int
    lx: float = 1.
    ly: float = 1.

    def __post_init__(self):
        if not all(isinstance(n, (int, np.integer)) and n >= 2 for n in (self.nx, self.ny)):
            raise ValueError("nx and ny must be integers >= 2")
        if not all(np.isfinite([self.lx, self.ly])) or min(self.lx, self.ly) <= 0:
            raise ValueError("domain lengths must be finite and positive")

    @property
    def dx(self):
        return self.lx/self.nx

    @property
    def dy(self):
        return self.ly/self.ny

    @property
    def shape(self):
        return self.ny, self.nx


def laplacian(z, grid):
    """Conservative five-point operator with zero flux through exterior faces."""
    if z.shape != grid.shape:
        raise ValueError("field shape must match grid")
    p = np.pad(z, 1, mode="edge")
    return ((p[1:-1, 2:] + p[1:-1, :-2] - 2*z)/grid.dx**2 +
            (p[2:, 1:-1] + p[:-2, 1:-1] - 2*z)/grid.dy**2)


def diffusion_dt_limit(grid, model):
    return 1/(2*max(model.diffusion)*(1/grid.dx**2 + 1/grid.dy**2))


def initial_fields(model, grid, seed=42, mode="equilibrium", amplitude=0.01):
    """Seeded perturbations about equilibrium or historical uniform [0,1)."""
    rng = np.random.default_rng(seed)
    if mode == "uniform":
        return rng.random((2, *grid.shape))
    if mode != "equilibrium" or not np.isfinite(amplitude) or amplitude < 0:
        raise ValueError("invalid initial conditions")
    return model.equilibrium()[:, None, None] + amplitude*rng.uniform(-1, 1, (2, *grid.shape))


def solve(model, grid, fields, dt, duration, sample_every=1):
    """Yield (time, copied fields), retaining only current state.

    The diffusion CFL bound is necessary for this explicit scheme; nonlinear
    reaction accuracy/stability still requires a time-step refinement check.
    The final step may be shortened to hit the requested duration exactly.
    """
    if not all(np.isfinite([dt, duration])) or dt <= 0 or duration < 0:
        raise ValueError("dt must be positive and duration nonnegative")
    if dt > diffusion_dt_limit(grid, model)*(1+1e-12):
        raise ValueError("dt exceeds the explicit diffusion CFL limit")
    if not isinstance(sample_every, (int, np.integer)) or sample_every < 1:
        raise ValueError("sample_every must be a positive integer")
    z = np.array(fields, dtype=float, copy=True)
    if z.shape != (2, *grid.shape) or not np.all(np.isfinite(z)):
        raise ValueError("expected two finite fields matching grid")
    yield 0., z.copy()
    nsteps = max(1, int(np.ceil(duration/dt-1e-12))) if duration > 0 else 0
    for n in range(1, nsteps+1):
        t = duration if n == nsteps else n*dt
        step = t-(n-1)*dt
        u, v = z
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            ru, rv = model.reaction(u, v)
            du, dv = model.diffusion
            z = z + step*np.array([du*laplacian(u, grid)+ru, dv*laplacian(v, grid)+rv])
        if not np.all(np.isfinite(z)):
            raise FloatingPointError(f"nonfinite state at t={t}")
        if n % sample_every == 0 or n == nsteps:
            yield t, z.copy()
