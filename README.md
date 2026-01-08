# VibraShift

VibraShift is a lightweight command-line tool for post-processing vibrational
analyses from [VASP](https://www.vasp.at/). It is designed to extract
vibrational Hessians from `OUTCAR` files and store them together with the
corresponding structural information (unit cell and atomic positions) in a
compact and scalable HDF5 (`.h5`) format.

By separating the mass-independent Hessian from the mass-dependent vibrational
analysis, VibraShift enables rapid recomputation of vibrational frequencies,
zero-point energies, and isotope effects entirely in post-processing, without
the need to rerun electronic-structure calculations. This makes it particularly
well suited for studies involving isotope substitution, thermodynamic
corrections, and microkinetic modeling.

VibraShift is optimized for large systems, surface models, and non-orthogonal
unit cells, and follows VASP's conventions closely. The HDF5-based workflow
allows vibrational data to be stored once and reused efficiently across
different analyses, facilitating reproducibility and integration with automated
reaction modeling and [microkinetic simulations](https://www.mkmcxx.nl/).

## Purpose

VASP can compute vibrational Hessians, but:

- the raw data is embedded deep inside OUTCAR
- isotopic substitution normally requires rerunning calculations
- large Hessians are expensive to repeatedly parse

VibraShift solves this by:

- extracting Hessians once
- storing them together with structural data (unit cell and fractional
  coordinates)
- allowing rapid recomputation of vibrational frequencies for different isotopes

The .h5 format is compact, versioned, and suitable for large systems.

## Commands

### outcar2h5

Extract structural data and the Hessian from a VASP OUTCAR file and store them
in a Vibrashift .h5 file.

Usage:
```bash
vibrashift outcar2h5 [-i OUTCAR] [-o FILE]
```

Options:

* `-i`, `--outcar`   Path to the VASP OUTCAR file (default: OUTCAR)
* `-o`, `--output`   Output Vibrashift file (default: vibrashift.h5)

Example:
```bash
vibrashift outcar2h5 -i OUTCAR -o system.h5
```

### info

Print a short summary of the contents of a Vibrashift .h5 file.

The output depends on the file type.

For structure (Hessian) files, it reports:
* element types and counts
* total number of atoms
* number of vibrational degrees of freedom
* number of frequencies stored

For frequency bundle files, it reports:
* which states are present (IS, TS, FS)
* number of frequencies per state
* total number of frequencies

Usage:
```bash
vibrashift info FILE
```

Example:
```bash
vibrashift info system.h5
```

### atoms

Print the unit cell and atomic positions.

- Unit cell is printed in Cartesian coordinates (Å)
- Atomic positions are printed in Cartesian coordinates (Å)
- Positions are stored internally in fractional coordinates

Usage:
```bash
vibrashift atoms FILE
```

Example:
```bash
vibrashift atoms system.h5
```

### frequencies

Compute vibrational frequencies from the stored Hessian.

Optional isotope substitution can be applied without rerunning VASP.

Usage:
```bash
vibrashift frequencies FILE [--swap EL:MASS]
```

Options:
* `--swap EL:MASS` Isotope substitution (can be repeated)

Examples:
```bash
vibrashift frequencies system.h5
vibrashift frequencies system.h5 --swap H:2
vibrashift frequencies system.h5 --swap H:2 --swap C:13
```

Frequencies are printed in cm^-1. Negative values indicate imaginary modes.

### ZPE

Compute the vibrational zero-point energy (ZPE) from a Vibrashift .h5 file.

The ZPE is computed as

ZPE = 1/2 · Σ h c ν

where the sum runs over all real (positive) vibrational frequencies.
Imaginary and near-zero modes are ignored.

Optional isotope substitution can be applied without rerunning VASP.

Usage:
```bash
vibrashift zpe FILE [--swap EL:MASS] [--cutoff CM1]
```

Options:
* `--swap EL:MASS` Isotope substitution (can be repeated)
* `--cutoff CM1` Ignore vibrational modes with |frequency| ≤ cutoff (in cm⁻¹).

Examples:
```bash
vibrashift zpe system.h5
vibrashift zpe system.h5 --swap H:2
vibrashift zpe system.h5 --swap H:2 --swap C:13 --cutoff 5.0
```

### harvest

Harvest multiple Hessian `.h5` files and collect all frequencies. These
frequencies can be used in MKMCXX to auto-calculate the pre-exponentials
factors.

Usage:
```bash
vibrashift harvest --is [] --ts [] --fs[] -o OUTPUT
```

Options:
* `--is` One or more Hessian `.h5` files for the initial state
* `--ts` One or more Hessian `.h5` files for the transition state
* `--fs` One or more Hessian `.h5` files for the final state
* `-o`   Output file

Examples:
```bash
vibrashift harest --is data/is.h5 --ts data/ts.h5 --fs data/fs.h5 -o reac.h5
```

### list-frequencies

List all the frequencies in a reaction frequencies `.h5` file

Usage:
```bash
vibrashift list-frequencies FILE
```

Examples:
```bash
vibrashift list-frequencies reac.h5
```