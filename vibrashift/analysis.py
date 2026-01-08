import numpy as np
import h5py

from .constants import ATOMIC_MASSES, H_PLANCK, C_CM, J_TO_EV
from .io import read_structure_h5
from .frequencies import frequencies_from_hessian

def parse_isotope_swaps(swaps):
    """
    Parse isotope swap strings like ["H:2", "C:13"].

    Returns
    -------
    isotope_map : dict
        e.g. {"H": 2.0, "C": 13.0}
    """

    isotope_map = {}

    for s in swaps:
        if ":" not in s:
            raise ValueError(f"Invalid isotope specifier: '{s}'")

        element, mass = s.split(":", 1)

        try:
            mass = float(mass)
        except ValueError:
            raise ValueError(f"Invalid isotope mass in '{s}'")

        isotope_map[element] = mass

    return isotope_map

def masses_from_atoms_and_labels(atoms, labels, isotope_map=None):
    """
    Generate per-DOF masses for a Hessian using atom list and Hessian labels.

    Parameters
    ----------
    atoms : list of dict
        atoms[i]["element"] gives element of atom (i+1)
    labels : list of str
        Hessian labels like ['1X','1Y','1Z','2X',...]
    isotope_map : dict or None
        Optional element → mass override, e.g. {"H": 2.0}

    Returns
    -------
    masses_dof : np.ndarray
        Per-degree-of-freedom masses (amu)
    """

    masses_dof = []

    for lbl in labels:
        atom_index = int(lbl[:-1])  # '5Z' → 5
        element = atoms[atom_index - 1]["element"]

        if isotope_map and element in isotope_map:
            mass = isotope_map[element]
        else:
            if element not in ATOMIC_MASSES:
                raise ValueError(
                    f"No atomic mass defined for element '{element}'"
                )
            mass = ATOMIC_MASSES[element]

        masses_dof.append(mass)

    return np.array(masses_dof, dtype=float)

def list_frequencies_h5(filename, isotope_map=None):
    """
    Compute vibrational frequencies from a Vibrashift .h5 file.
    """

    # ---- read structure (elements only needed) ----
    elements, lattice, positions_frac = read_structure_h5(filename)

    atoms = [
        {"index": i + 1, "element": el}
        for i, el in enumerate(elements)
    ]

    # ---- read Hessian ----
    with h5py.File(filename, "r") as f:
        labels = [x.decode() for x in f["hessian/labels"]]
        H = f["hessian/matrix"][:]  # full load

    # ---- build masses ----
    masses_dof = masses_from_atoms_and_labels(
        atoms,
        labels,
        isotope_map=isotope_map,
    )

    # ---- compute frequencies ----
    freqs = frequencies_from_hessian(H, masses_dof)

    return freqs

def frac_to_cart(positions_frac, lattice):
    """
    Convert fractional → Cartesian coordinates.

    r_cart = f_x * a + f_y * b + f_z * c
    """
    return positions_frac @ lattice

def zpe_h5(filename, isotope_map=None, cutoff_cm1=1.0):
    """
    Compute zero-point energy (ZPE) from a Vibrashift .h5 file.

    Parameters
    ----------
    filename : str
        Vibrashift .h5 file
    isotope_map : dict or None
        Optional isotope substitution, e.g. {"H": 2.0}
    cutoff_cm1 : float
        Frequencies with |nu| <= cutoff are ignored

    Returns
    -------
    zpe_ev : float
        Zero-point energy in eV
    """

    freqs = list_frequencies_h5(filename, isotope_map)

    # Keep only real, positive modes
    freqs_real = freqs[freqs > cutoff_cm1]

    zpe_ev = 0.5 * H_PLANCK * C_CM * J_TO_EV * np.sum(freqs_real)

    return zpe_ev

def harvest_frequencies_h5(
    outfile,
    is_files=None,
    ts_files=None,
    fs_files=None,
    isotope_map=None,
    cutoff_cm1=1.0,
):
    """
    Harvest and store vibrational frequencies for IS, TS, and FS.

    Frequencies from multiple input files are concatenated.

    Parameters
    ----------
    outfile : str
        Output .h5 file
    is_files, ts_files, fs_files : list[str] or None
        Input Vibrashift structure .h5 files
    isotope_map : dict or None
        Optional isotope substitution
    cutoff_cm1 : float
        Ignore modes with |nu| <= cutoff
    """

    def collect(files):
        if not files:
            return np.array([], dtype=float)

        freqs_all = []
        for f in files:
            freqs = list_frequencies_h5(f, isotope_map)
            freqs = freqs[freqs > cutoff_cm1]  # ignore imaginary/zero
            freqs_all.append(freqs)

        if freqs_all:
            return np.concatenate(freqs_all)
        return np.array([], dtype=float)

    freqs_is = collect(is_files)
    freqs_ts = collect(ts_files)
    freqs_fs = collect(fs_files)

    # ---- write output ----
    with h5py.File(outfile, "w") as h5:
        h5.attrs["format"] = "vibrashift-frequencies"
        h5.attrs["version"] = 1

        if freqs_is.size:
            g = h5.create_group("IS")
            g.create_dataset("frequencies", data=freqs_is)

        if freqs_ts.size:
            g = h5.create_group("TS")
            g.create_dataset("frequencies", data=freqs_ts)

        if freqs_fs.size:
            g = h5.create_group("FS")
            g.create_dataset("frequencies", data=freqs_fs)

def list_stored_frequencies_h5(filename):
    """
    List frequencies stored in a Vibrashift frequency bundle (.h5).

    Returns
    -------
    freqs : dict
        Mapping state -> numpy array of frequencies (cm^-1)
    """

    freqs = {}

    with h5py.File(filename, "r") as f:
        fmt = f.attrs.get("format")
        if fmt != "vibrashift-frequencies":
            raise ValueError("File does not contain stored frequencies")

        for state in ("IS", "TS", "FS"):
            if state in f:
                freqs[state] = f[f"{state}/frequencies"][:]

    return freqs