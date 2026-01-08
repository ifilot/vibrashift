#!/usr/bin/env python3
"""
Command-line interface for Vibrashift.

Vibrashift is a post-processing tool for VASP vibrational analyses.
It extracts Hessians from VASP OUTCAR files and stores them in a
compact, scalable HDF5 (.h5) format for further analysis.
"""

import argparse
import sys

from .io import outcar_to_h5, scan_h5, read_structure_h5
from .analysis import frac_to_cart, parse_isotope_swaps, list_frequencies_h5, \
    zpe_h5, harvest_frequencies_h5, list_stored_frequencies_h5

# ----------------------------------------------------------------------
# Parser construction
# ----------------------------------------------------------------------

def build_parser():
    parser = argparse.ArgumentParser(
        prog="vibrashift",
        description=(
            "Vibrashift: post-processing of VASP vibrational analyses\n\n"
            "Convert VASP OUTCAR files into a reusable .h5 format\n"
            "containing atoms, Hessians, and metadata."
        ),
        formatter_class=argparse.RawTextHelpFormatter,
        epilog=(
            "Examples:\n"
            "  vibrashift outcar2h5\n"
            "  vibrashift outcar2h5 -i OUTCAR -o system.h5\n"
        ),
    )

    subparsers = parser.add_subparsers(
        title="commands",
        dest="command",
        metavar="<command>",
        required=True,
    )

    # ------------------------------------------------------------------
    # outcar2h5
    # ------------------------------------------------------------------

    p_outcar = subparsers.add_parser(
        "outcar2h5",
        help="Convert VASP OUTCAR → Vibrashift .h5",
        description=(
            "Extract the atomic structure and Hessian matrix from a VASP\n"
            "OUTCAR file and store them in a Vibrashift HDF5 (.h5) file.\n\n"
            "The resulting file can be reused for isotope substitution,\n"
            "frequency analysis, and zero-point energy calculations."
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )

    p_outcar.add_argument(
        "-i", "--outcar",
        metavar="OUTCAR",
        default="OUTCAR",
        help="Path to VASP OUTCAR file (default: %(default)s)",
    )

    p_outcar.add_argument(
        "-o", "--output",
        metavar="FILE",
        default="vibrashift.h5",
        help="Output Vibrashift file (.h5) (default: %(default)s)",
    )

    p_outcar.set_defaults(func=cmd_outcar2h5)

    # ------------------------------------------------------------------
    # info
    # ------------------------------------------------------------------
    p_info = subparsers.add_parser(
        "info",
        help="Summarize contents of a Vibrashift .h5 file",
        description=(
            "Scan a Vibrashift .h5 file and report:\n"
            "- element types and counts\n"
            "- total number of atoms\n"
            "- number of vibrational degrees of freedom\n"
        ),
        formatter_class=argparse.RawTextHelpFormatter,
    )

    p_info.add_argument(
        "file",
        metavar="FILE",
        help="Vibrashift .h5 file",
    )

    p_info.set_defaults(func=cmd_info)

    # ------------------------------------------------------------------
    # atoms
    # ------------------------------------------------------------------
    p_atoms = subparsers.add_parser(
        "atoms",
        help="List all atoms in a Vibrashift .h5 file",
        description="Print atom indices, elements, and Cartesian positions.",
    )

    p_atoms.add_argument(
        "file",
        metavar="FILE",
        help="Vibrashift .h5 file",
    )

    p_atoms.set_defaults(func=cmd_atoms)

    # ------------------------------------------------------------------
    # frequencies
    # ------------------------------------------------------------------
    p_freq = subparsers.add_parser(
        "frequencies",
        help="Compute vibrational frequencies",
        description=(
            "Compute vibrational frequencies from a Vibrashift .h5 file.\n"
            "Optional isotope substitution can be applied."
        ),
    )

    p_freq.add_argument(
        "file",
        metavar="FILE",
        help="Vibrashift .h5 file",
    )

    p_freq.add_argument(
        "--swap",
        metavar="EL:MASS",
        action="append",
        default=[],
        help="Isotope substitution, e.g. H:2 or C:13 (can be repeated)",
    )

    p_freq.set_defaults(func=cmd_frequencies)

    # ------------------------------------------------------------------
    # ZPE
    # ------------------------------------------------------------------
    p_zpe = subparsers.add_parser(
        "zpe",
        help="Compute zero-point energy (ZPE)",
        description=(
            "Compute the vibrational zero-point energy (ZPE) from a\n"
            "Vibrashift .h5 file. Imaginary and near-zero modes are ignored."
        ),
    )

    p_zpe.add_argument(
        "file",
        metavar="FILE",
        help="Vibrashift .h5 file",
    )

    p_zpe.add_argument(
        "--swap",
        metavar="EL:MASS",
        action="append",
        default=[],
        help="Isotope substitution, e.g. H:2 or C:13 (can be repeated)",
    )

    p_zpe.add_argument(
        "--cutoff",
        metavar="CM1",
        type=float,
        default=1.0,
        help="Ignore modes with |frequency| <= cutoff (cm^-1) (default: 1.0)",
    )

    p_zpe.set_defaults(func=cmd_zpe)

    # ----------------------------------------------------------------------
    # Harvest
    # ----------------------------------------------------------------------
    p_harvest = subparsers.add_parser(
        "harvest",
        help="Harvest vibrational frequencies for microkinetics",
        description=(
            "Collect vibrational frequencies from one or more Vibrashift\n"
            "structure .h5 files and store them in a single frequency bundle\n"
            "for use in microkinetic calculations."
        ),
    )

    p_harvest.add_argument(
        "--is",
        dest="is_files",
        metavar="FILE",
        nargs="+",
        help="Initial-state Vibrashift .h5 files",
    )

    p_harvest.add_argument(
        "--ts",
        dest="ts_files",
        metavar="FILE",
        nargs="+",
        help="Transition-state Vibrashift .h5 files",
    )

    p_harvest.add_argument(
        "--fs",
        dest="fs_files",
        metavar="FILE",
        nargs="+",
        help="Final-state Vibrashift .h5 files",
    )

    p_harvest.add_argument(
        "-o", "--output",
        metavar="FILE",
        required=True,
        help="Output frequency bundle (.h5)",
    )

    p_harvest.add_argument(
        "--swap",
        metavar="EL:MASS",
        action="append",
        default=[],
        help="Isotope substitution (e.g. H:2)",
    )

    p_harvest.add_argument(
        "--cutoff",
        type=float,
        default=1.0,
        help="Ignore modes with |frequency| <= cutoff (cm^-1)",
    )

    p_harvest.set_defaults(func=cmd_harvest)

    # ----------------------------------------------------------------------
    # List frequencies
    # ----------------------------------------------------------------------
    p_listfreq = subparsers.add_parser(
        "list-frequencies",
        help="List frequencies stored in a Vibrashift frequency bundle",
        description=(
            "Print vibrational frequencies stored in a Vibrashift frequency\n"
            "bundle (.h5) file. Frequencies are grouped by state (IS, TS, FS)."
        ),
    )

    p_listfreq.add_argument(
        "file",
        metavar="FILE",
        help="Vibrashift frequency bundle (.h5)",
    )

    p_listfreq.set_defaults(func=cmd_list_frequencies)

    return parser

# ----------------------------------------------------------------------
# Command implementations
# ----------------------------------------------------------------------

def cmd_outcar2h5(args):
    try:
        outcar_to_h5(args.outcar, args.output)
    except Exception as exc:
        print(f"[vibrashift] ERROR: {exc}", file=sys.stderr)
        sys.exit(1)

    print(f"[vibrashift] Wrote Vibrashift file: {args.output}")

def cmd_info(args):
    info = scan_h5(args.file)

    print(f"File: {args.file}")
    print("")

    if info["type"] == "structure":
        print("File type: Vibrashift structure (.h5)")
        print("")
        print("Atoms:")
        for el, count in sorted(info["elements"].items()):
            print(f"  {el:>2} : {count}")

        print("")
        print(f"Total atoms        : {info['n_atoms']}")
        print(f"Degrees of freedom : {info['n_dof']}")
        print(f"Frequencies stored : {info['n_frequencies']}")

    elif info["type"] == "frequencies":
        print("File type: Vibrashift frequency bundle")
        print("")
        print("States:")
        for state, n in info["states"].items():
            print(f"  {state} : {n} frequencies")

        print("")
        print(f"Total frequencies : {info['total_frequencies']}")

    else:
        raise RuntimeError("Unhandled Vibrashift file type")

def cmd_atoms(args):
    elements, lattice, positions_frac = read_structure_h5(args.file)
    positions_cart = frac_to_cart(positions_frac, lattice)

    # ---- print unit cell ----
    print("Unit cell (Å):")
    print(f"  a = ({lattice[0,0]:10.6f} {lattice[0,1]:10.6f} {lattice[0,2]:10.6f})")
    print(f"  b = ({lattice[1,0]:10.6f} {lattice[1,1]:10.6f} {lattice[1,2]:10.6f})")
    print(f"  c = ({lattice[2,0]:10.6f} {lattice[2,1]:10.6f} {lattice[2,2]:10.6f})")
    print("")

    # ---- print atoms ----
    print("Atoms (Cartesian, Å):")
    for i, (el, pos) in enumerate(zip(elements, positions_cart), start=1):
        x, y, z = pos
        print(f"{i:4d}  {el:2s}  {x:12.6f} {y:12.6f} {z:12.6f}")

def cmd_frequencies(args):
    # ---- parse isotope swaps ----
    isotope_map = None
    if args.swap:
        isotope_map = parse_isotope_swaps(args.swap)

    # ---- compute frequencies ----
    freqs = list_frequencies_h5(args.file, isotope_map)

    # ---- header ----
    print("Frequencies (cm^-1):")
    if isotope_map:
        swaps = ", ".join(f"{el}:{mass:g}" for el, mass in isotope_map.items())
        print(f"Isotope substitutions: {swaps}")
    print("")

    # ---- output ----
    for f in freqs:
        print(f"{f:12.3f}")

def cmd_zpe(args):
    isotope_map = None
    if args.swap:
        isotope_map = parse_isotope_swaps(args.swap)

    zpe = zpe_h5(
        args.file,
        isotope_map=isotope_map,
        cutoff_cm1=args.cutoff,
    )

    print("Zero-point energy (eV):")
    if isotope_map:
        swaps = ", ".join(f"{el}:{mass:g}" for el, mass in isotope_map.items())
        print(f"Isotope substitutions: {swaps}")
    print(f"{zpe: .6f}")

def cmd_harvest(args):
    isotope_map = None
    if args.swap:
        isotope_map = parse_isotope_swaps(args.swap)

    harvest_frequencies_h5(
        outfile=args.output,
        is_files=args.is_files,
        ts_files=args.ts_files,
        fs_files=args.fs_files,
        isotope_map=isotope_map,
        cutoff_cm1=args.cutoff,
    )

    print(f"[vibrashift] Wrote frequency bundle: {args.output}")

def cmd_list_frequencies(args):
    freqs = list_stored_frequencies_h5(args.file)

    print(f"File: {args.file}")
    print("")

    for state, values in freqs.items():
        print(f"{state} frequencies (cm^-1):")
        for v in values:
            print(f"  {v:12.3f}")
        print("")

# ----------------------------------------------------------------------
# Entry point
# ----------------------------------------------------------------------

def main():
    parser = build_parser()
    args = parser.parse_args()
    args.func(args)
