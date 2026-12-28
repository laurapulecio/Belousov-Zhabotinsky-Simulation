"""Linear stability around the spatially homogeneous equilibrium."""
import numpy as np


def dispersion(model, k_squared):
    """Eigenvalues of J - D*k² for continuous spatial modes."""
    ks = np.asarray(k_squared, dtype=float)
    if np.any(~np.isfinite(ks)) or np.any(ks < 0):
        raise ValueError("k_squared must be finite and nonnegative")
    return np.linalg.eigvals(model.jacobian() - ks[..., None, None]*np.diag(model.diffusion))


def discrete_modes(model, grid):
    """Exact eigenvalues of the cell-centred, zero-flux spatial operator."""
    mx = np.arange(grid.nx)
    my = np.arange(grid.ny)
    k2 = (4/grid.dx**2*np.sin(np.pi*mx/(2*grid.nx))**2 +
          4/grid.dy**2*np.sin(np.pi*my[:, None]/(2*grid.ny))**2)
    return k2, dispersion(model, k2).real.max(axis=-1)


def turing_conditions(model):
    """Continuous two-field diffusion-driven instability criteria."""
    j = model.jacobian()
    d1, d2 = model.diffusion
    trace, det = np.trace(j), np.linalg.det(j)
    b = d2*j[0, 0] + d1*j[1, 1]
    discriminant = b*b - 4*d1*d2*det
    stable = trace < 0 and det > 0
    unstable = bool(stable and b > 0 and discriminant > 0)
    band = None
    if unstable:
        band = ((b-np.sqrt(discriminant))/(2*d1*d2),
                (b+np.sqrt(discriminant))/(2*d1*d2))
    return {"trace": float(trace), "det": float(det),
            "homogeneous_stable": bool(stable), "turing_unstable": unstable,
            "unstable_k_squared_band": band}
