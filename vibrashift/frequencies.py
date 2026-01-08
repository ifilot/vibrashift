import numpy as np

from .constants import (
    EV_TO_J,
    ANGSTROM_TO_M,
    AMU_TO_KG,
    C_CM,
    TWO_PI,
)


def frequencies_from_hessian(H_eVA2, masses_dof_amu, sort=True):
    """
    Compute vibrational frequencies from an energy Hessian.

    Parameters
    ----------
    H_eVA2 : np.ndarray
        Energy Hessian (eV / Angstrom^2), shape (N,N)
    masses_dof_amu : np.ndarray
        Per-DOF masses in amu, length N
    sort : bool
        If True, sort by |frequency| descending

    Returns
    -------
    freqs_cm1 : np.ndarray
        Signed frequencies in cm^-1 (negative = imaginary)
    """

    N = H_eVA2.shape[0]

    if H_eVA2.shape != (N, N):
        raise ValueError("Hessian must be square")

    if len(masses_dof_amu) != N:
        raise ValueError("Mass array length does not match Hessian size")

    # Convert Hessian to SI units (J / m^2)
    H_si = H_eVA2 * EV_TO_J / (ANGSTROM_TO_M ** 2)

    # Mass-weighting
    masses_kg = masses_dof_amu * AMU_TO_KG
    inv_sqrt_m = 1.0 / np.sqrt(masses_kg)

    Mw = (inv_sqrt_m[:, None] * H_si) * inv_sqrt_m[None, :]

    # Diagonalize (eigenvalues = omega^2)
    eigvals, _ = np.linalg.eigh(Mw)

    freqs_cm1 = np.zeros_like(eigvals)

    for i, lam in enumerate(eigvals):
        if lam >= 0:
            omega = np.sqrt(lam)
            freqs_cm1[i] = omega / (TWO_PI * C_CM)
        else:
            omega = np.sqrt(-lam)
            freqs_cm1[i] = -omega / (TWO_PI * C_CM)

    if sort:
        order = np.argsort(np.abs(freqs_cm1))[::-1]
        freqs_cm1 = freqs_cm1[order]

    return freqs_cm1
