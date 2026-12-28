"""Spatially homogeneous three-field kinetics reconstructed from the report."""
from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_ivp
from .models import Oregonator


@dataclass(frozen=True)
class KineticConstants:
    """Values transcribed from the archived Python script, not experimental estimates."""
    k1: float = 2.
    k2: float = 1000.
    k3: float = 40.
    k4: float = 1000.
    k5: float = .4
    A: float = .18
    B: float = .9
    f: float = 3.

    def dimensionless(self):
        if not all(np.isfinite(tuple(vars(self).values()))) or min(vars(self).values()) <= 0:
            raise ValueError("constants must be finite and positive")
        eps = self.k5*self.B/(self.k3*self.A)
        eps2 = 2*self.k4*self.k5*self.B/(self.k2*self.k3*self.A)
        q = 2*self.k1*self.k4/(self.k2*self.k3)
        return Oregonator(eps, q, self.f), eps2


def slow_manifold(model, u, v):
    """Fast inhibitor stationary relation w = f*v/(u+q)."""
    return model.f*v/(u+model.q)


def full_rhs(model, eps2, state):
    u, v, w = state
    return np.array([(model.q*w-u*w+u-u*u)/model.epsilon,
                     u-v, (-(model.q+u)*w+model.f*v)/eps2])


def integrate(model, times, initial, eps2=None):
    """Radau integration of the ODE (full if eps2 specified, otherwise reduced)."""
    times = np.asarray(times, float)
    initial = np.asarray(initial, float)
    if times.ndim != 1 or times.size < 2 or not np.all(np.isfinite(times)) or np.any(np.diff(times)<=0):
        raise ValueError("times must be finite and increasing")
    if eps2 is not None and (not np.isfinite(eps2) or eps2 <= 0):
        raise ValueError("eps2 must be finite and positive")
    if initial.shape != ((2,) if eps2 is None else (3,)) or not np.all(np.isfinite(initial)):
        raise ValueError("invalid initial state")
    def rhs(t,z):
        return model.reaction(*z) if eps2 is None else full_rhs(model,eps2,z)
    sol=solve_ivp(rhs,(times[0],times[-1]),initial,t_eval=times,method="Radau",
                  rtol=1e-9,atol=1e-11)
    if not sol.success or not np.all(np.isfinite(sol.y)):
        raise RuntimeError(sol.message)
    return sol.y
