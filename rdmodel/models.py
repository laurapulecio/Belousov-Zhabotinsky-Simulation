"""Two distinct nondimensional systems recovered from the 2023 project."""
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Oregonator:
    """Reduced two-field Oregonator; defaults reproduce patrones.py."""
    epsilon: float = 0.05
    q: float = 0.1
    f: float = 3.0

    def __post_init__(self):
        if not all(np.isfinite([self.epsilon, self.q, self.f])) or min(self.epsilon, self.q, self.f) <= 0:
            raise ValueError("epsilon, q and f must be finite and positive")

    @property
    def diffusion(self):
        return self.epsilon, self.epsilon

    def reaction(self, u, v):
        with np.errstate(divide="raise", invalid="raise", over="raise"):
            return ((u - u*u - self.f*v*(u-self.q)/(u+self.q))/self.epsilon, u-v)

    def equilibrium(self):
        # Positive root of u^2 + (q+f-1)u - q(1+f) = 0.
        b = self.q + self.f - 1
        disc = np.hypot(b, 2*np.sqrt(self.q*(1+self.f)))
        root = 2*self.q*(1+self.f)/(disc+b) if b >= 0 else (disc-b)/2
        return np.array([root, root])

    def jacobian(self):
        u, v = self.equilibrium()
        return np.array([
            [(1-2*u-2*self.f*v*self.q/(u+self.q)**2)/self.epsilon,
             -self.f*(u-self.q)/((u+self.q)*self.epsilon)],
            [1., -1.]])


@dataclass(frozen=True)
class Turing:
    """Cubic activator–inhibitor system from PatronesTurignLAPB notebooks."""
    a: float = 0.00028
    b: float = 0.005
    tau: float = 0.1
    kappa: float = -0.005

    def __post_init__(self):
        if not all(np.isfinite([self.a, self.b, self.tau, self.kappa])) or min(self.a, self.b, self.tau) <= 0:
            raise ValueError("a, b and tau must be finite and positive; kappa finite")

    @property
    def diffusion(self):
        return self.a, self.b/self.tau

    def reaction(self, u, v):
        return u-u**3-v+self.kappa, (u-v)/self.tau

    def equilibrium(self):
        u = np.cbrt(self.kappa)
        return np.array([u, u])

    def jacobian(self):
        u, _ = self.equilibrium()
        return np.array([[1-3*u*u, -1.], [1/self.tau, -1/self.tau]])
