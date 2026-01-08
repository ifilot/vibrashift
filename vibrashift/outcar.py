import re
import numpy as np

def extract_atoms_from_outcar(outcar="OUTCAR"):
    """
    Returns a list of atoms in order:
      atoms = [
        {"index": 1, "element": "C", "position": np.array([x,y,z])},
        ...
      ]
    Positions are in Angstrom (Cartesian).
    """

    # --- read species and counts ---
    species = []
    counts = []

    with open(outcar, "r") as f:
        lines = f.readlines()

    for line in lines:
        if "VRHFIN" in line:
            m = re.search(r"VRHFIN\s*=\s*([A-Za-z]{1,2})\s*:", line)
            if m:
                species.append(m.group(1))

        if "ions per type" in line:
            counts = [int(x) for x in re.findall(r"\d+", line)]

    if not species or not counts:
        raise ValueError("Could not determine species or atom counts from OUTCAR.")

    if len(species) != len(counts):
        raise ValueError("Mismatch between species and counts.")

    # Expand per-atom species list
    elements = []
    for sym, n in zip(species, counts):
        elements.extend([sym] * n)

    n_atoms = len(elements)

    # --- read last ionic positions (Cartesian) ---
    positions = []
    reading = False

    for i, line in enumerate(lines):
        if "position of ions in cartesian coordinates" in line.lower():
            reading = True
            positions = []
            continue

        if reading:
            if "-" in line and len(positions) == 0:
                continue  # separator line
            if len(positions) < n_atoms:
                parts = line.split()
                if len(parts) >= 3:
                    positions.append([float(parts[0]), float(parts[1]), float(parts[2])])
            if len(positions) == n_atoms:
                break

    if len(positions) != n_atoms:
        raise ValueError("Could not read all atomic positions from OUTCAR.")

    atoms = []
    for i, (el, pos) in enumerate(zip(elements, positions), start=1):
        atoms.append({
            "index": i,
            "element": el,
            "position": np.array(pos)
        })

    return atoms

def read_hessian_with_labels(outcar="OUTCAR"):
    """
    Reads the VASP Hessian block:
      'SECOND DERIVATIVES (NOT SYMMETRIZED)'

    Returns:
      labels : list of strings (length 3N), e.g. ['1X','1Y','1Z','2X',...]
      H      : numpy array shape (3N,3N) in eV/Ang^2 (as printed)
    """

    labels = []
    matrix = []

    with open(outcar, "r") as f:
        lines = f.readlines()

    reading = False
    header_read = False

    for i, line in enumerate(lines):
        if "SECOND DERIVATIVES (NOT SYMMETRIZED)" in line:
            reading = True
            continue

        if reading and not header_read:
            # skip dashed line
            if "-" in line:
                continue

            # column labels line
            labels = line.split()
            header_read = True
            continue

        if reading and header_read:
            if not line.strip():
                break  # end of Hessian block

            parts = line.split()
            row_label = parts[0]
            values = [float(x) for x in parts[1:]]

            matrix.append(values)

    if not labels or not matrix:
        raise ValueError("Failed to read Hessian block from OUTCAR.")

    H = np.array(matrix, dtype=float)

    if H.shape[0] != H.shape[1]:
        raise ValueError(f"Hessian is not square: {H.shape}")

    if len(labels) != H.shape[0]:
        raise ValueError(
            f"Label count ({len(labels)}) does not match Hessian size ({H.shape[0]})."
        )

    return labels, H

def extract_cell_and_positions(outcar="OUTCAR"):
    """
    Extract lattice vectors (Å) and fractional positions.
    """

    with open(outcar, "r") as f:
        lines = f.readlines()

    # --- lattice ---
    lattice = []
    for i, line in enumerate(lines):
        if "direct lattice vectors" in line.lower():
            for j in range(3):
                parts = lines[i + 1 + j].split()
                lattice.append([float(x) for x in parts[:3]])
            break

    if len(lattice) != 3:
        raise ValueError("Failed to read lattice vectors from OUTCAR")

    lattice = np.array(lattice, dtype=float)

    # --- fractional positions ---
    positions_frac = []
    reading = False

    for line in lines:
        if "position of ions in fractional coordinates" in line.lower():
            reading = True
            continue

        if reading:
            if "-" in line:
                continue
            parts = line.split()
            if len(parts) >= 3:
                positions_frac.append([float(x) for x in parts[:3]])
            else:
                break

    if not positions_frac:
        raise ValueError("Failed to read fractional positions from OUTCAR")

    return lattice, np.array(positions_frac, dtype=float)

def extract_elements(outcar="OUTCAR"):
    """
    Return per-atom element list in order.
    """

    import re

    species = []
    counts = []

    with open(outcar, "r") as f:
        lines = f.readlines()

    for line in lines:
        if "VRHFIN" in line:
            m = re.search(r"VRHFIN\s*=\s*([A-Za-z]{1,2})\s*:", line)
            if m:
                species.append(m.group(1))

        if "ions per type" in line:
            counts = [int(x) for x in re.findall(r"\d+", line)]

    if not species or not counts or len(species) != len(counts):
        raise ValueError("Failed to determine species/counts from OUTCAR")

    elements = []
    for sym, n in zip(species, counts):
        elements.extend([sym] * n)

    return elements