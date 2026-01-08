import numpy as np
import h5py
from collections import Counter
from pathlib import Path

from .outcar import (
    extract_elements,
    extract_cell_and_positions,
    read_hessian_with_labels,
)

def write_h5(filename, elements, lattice, positions_frac, labels, hessian):
    with h5py.File(filename, "w") as f:
        f.attrs["format"] = "vibrashift-h5"
        f.attrs["version"] = 1

        g_cell = f.create_group("cell")
        g_cell.create_dataset("lattice", data=lattice)

        g_atoms = f.create_group("atoms")
        g_atoms.create_dataset(
            "elements",
            data=np.array(elements, dtype="S2"),
        )
        g_atoms.create_dataset(
            "positions_frac",
            data=positions_frac,
        )

        g_hess = f.create_group("hessian")
        g_hess.create_dataset(
            "labels",
            data=np.array(labels, dtype="S4"),
        )
        g_hess.create_dataset(
            "matrix",
            data=hessian,
            compression="gzip",
            compression_opts=4,
        )

        g_units = f.create_group("units")
        g_units.attrs["lattice"] = "angstrom"
        g_units.attrs["positions"] = "fractional"
        g_units.attrs["hessian"] = "eV/angstrom^2"

def read_h5(filename):
    with h5py.File(filename, "r") as f:
        if f.attrs.get("format") != "vibrashift-h5":
            raise ValueError("Not a Vibrashift .h5 file")

        atoms = []
        for i, (el, pos) in enumerate(
            zip(f["atoms/elements"], f["atoms/positions"]),
            start=1,
        ):
            atoms.append({
                "index": i,
                "element": el.decode(),
                "position": pos[:],
            })

        labels = [x.decode() for x in f["hessian/labels"]]
        hessian = f["hessian/matrix"][:]

    return atoms, labels, hessian

def outcar_to_h5(outcar, outfile):
    # --- structure ---
    elements = extract_elements(outcar)
    lattice, positions_frac = extract_cell_and_positions(outcar)

    if len(elements) != len(positions_frac):
        raise ValueError(
            "Number of elements does not match number of positions"
        )

    # --- Hessian ---
    labels, H_raw = read_hessian_with_labels(outcar)

    # Convert force Hessian → energy Hessian
    H_energy = -H_raw
    H_energy = 0.5 * (H_energy + H_energy.T)

    # --- write file ---
    write_h5(
        outfile,
        elements=elements,
        lattice=lattice,
        positions_frac=positions_frac,
        labels=labels,
        hessian=H_energy,
    )

def _scan_structure_h5(f):
    elements = [el.decode() for el in f["atoms/elements"]]
    counts = Counter(elements)

    n_atoms = len(elements)
    n_dof = f["hessian/labels"].shape[0]

    return {
        "type": "structure",
        "elements": counts,
        "n_atoms": n_atoms,
        "n_dof": n_dof,
        "n_frequencies": n_dof,
    }

def _scan_frequency_bundle_h5(f):
    states = {}
    total = 0

    for state in ("IS", "TS", "FS"):
        if state in f:
            n = f[f"{state}/frequencies"].shape[0]
            states[state] = n
            total += n

    return {
        "type": "frequencies",
        "states": states,
        "total_frequencies": total,
    }

def scan_h5(filename):
    """
    Scan a Vibrashift .h5 file and report basic contents.

    Returns a dict describing the file contents.
    """

    with h5py.File(filename, "r") as f:
        fmt = f.attrs.get("format")

        if fmt == "vibrashift-h5":
            return _scan_structure_h5(f)

        if fmt == "vibrashift-frequencies":
            return _scan_frequency_bundle_h5(f)

        raise ValueError(f"Unknown Vibrashift file format: {fmt}")

def read_structure_h5(filename):
    """
    Read structure information from a Vibrashift .h5 file.

    Returns
    -------
    elements : list[str]
        Atomic symbols in order
    lattice : np.ndarray, shape (3,3)
        Lattice vectors in Å
    positions_frac : np.ndarray, shape (N,3)
        Fractional atomic positions
    """

    with h5py.File(filename, "r") as f:
        if f.attrs.get("format") != "vibrashift-h5":
            raise ValueError("Not a Vibrashift .h5 file")

        lattice = f["cell/lattice"][:]
        elements = [el.decode() for el in f["atoms/elements"]]
        positions_frac = f["atoms/positions_frac"][:]

    return elements, lattice, positions_frac

def harvest_frequencies_to_h5(is_files, ts_files, fs_files, output):
    """
    Harvest frequencies from multiple HDF5 files and store them
    in a single HDF5 file grouped by IS/TS/FS.
    """

    def collect(files):
        freqs = []
        for f in files:
            with h5py.File(f, "r") as h5:
                if "frequencies" not in h5:
                    raise KeyError(f"{f} does not contain '/frequencies'")
                freqs.append(h5["frequencies"][:])
        if freqs:
            return np.concatenate(freqs)
        return np.array([], dtype=float)

    is_freqs = collect(is_files)
    ts_freqs = collect(ts_files)
    fs_freqs = collect(fs_files)

    with h5py.File(output, "w") as h5:
        for name, data in [("IS", is_freqs), ("TS", ts_freqs), ("FS", fs_freqs)]:
            grp = h5.create_group(name)
            grp.create_dataset(
                "frequencies",
                data=data,
                dtype="f8",
                compression="gzip"
            )

        h5.attrs["units"] = "cm-1"

    return {
        "IS": len(is_freqs),
        "TS": len(ts_freqs),
        "FS": len(fs_freqs),
    }