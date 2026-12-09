#!/usr/bin/env python3
"""Compute relative vibrational IR intensities from a VASP OUTCAR."""

# Based on intensities.sh by David Karhanek (ICIQ Tarragona, 2011).
# Distributed under the license in LICENSE.

import argparse
from math import fsum, isfinite
from pathlib import Path
import re
import sys


NIONS = re.compile(r"\bNIONS\s*=\s*(\d+)")
MODE = re.compile(
    r"^\s*(\d+)\s+(f(?:/i)?)\s*=.*?\s+([^\s]+)\s+cm-1\b"
)
BORN_HEADER = "BORN EFFECTIVE CHARGES"
MODE_HEADER = "Eigenvectors after division by SQRT(mass)"
DYNAMICAL_MATRIX_HEADER = "Eigenvectors and eigenvalues of the dynamical matrix"


def number(token):
    value = float(token.replace("D", "E").replace("d", "e"))
    if not isfinite(value):
        raise ValueError(f"invalid numeric value {token!r}")
    return value


def first_data_line(outcar):
    """Skip blank lines and dashed rules between OUTCAR sections."""
    for line in iter(outcar.readline, ""):
        stripped = line.strip()
        if stripped and set(stripped) != {"-"}:
            return line
    return ""


def read_born(outcar, nions, axes):
    charges = []
    ion_line = first_data_line(outcar)
    for ion in range(1, nions + 1):
        if ion_line.lower().split() != ["ion", str(ion)]:
            raise ValueError(f"expected ion {ion} in the Born charge block")

        selected_rows = []
        # OUTCAR rows label the electric-field/dipole direction.
        for axis in (1, 2, 3):
            fields = outcar.readline().split()
            if len(fields) != 4 or fields[0] != str(axis):
                raise ValueError(f"invalid Born charge row {axis} for ion {ion}")
            row = tuple(number(field) for field in fields[1:])
            if axis in axes:
                selected_rows.append(row)
        charges.append(selected_rows)
        if ion < nions:
            ion_line = first_data_line(outcar)

    # Arrange as charge rows per dipole component across all ions.
    return tuple(zip(*charges))


def read_mode_vectors(outcar, nions, mode):
    if outcar.readline().lower().split() != ["x", "y", "z", "dx", "dy", "dz"]:
        raise ValueError(f"expected the displacement table for mode {mode}")

    displacements = []
    for ion in range(1, nions + 1):
        fields = outcar.readline().split()
        if len(fields) != 6:
            raise ValueError(f"invalid displacement for ion {ion} of mode {mode}")
        displacements.append(tuple(number(field) for field in fields[3:]))
    return displacements


def read_modes(outcar, nions, charges):
    results = []
    mode_line = first_data_line(outcar)
    if mode_line.strip() == DYNAMICAL_MATRIX_HEADER:
        mode_line = first_data_line(outcar)
    while match := MODE.match(mode_line):
        mode = int(match[1])
        if mode != len(results) + 1:
            raise ValueError(f"unexpected mode index {mode}")
        wavenumber = number(match[3])
        if match[2] == "f/i":
            wavenumber = -abs(wavenumber)
        displacements = read_mode_vectors(outcar, nions, mode)
        derivatives = (
            fsum(
                zx * dx + zy * dy + zz * dz
                for (zx, zy, zz), (dx, dy, dz) in zip(rows, displacements)
            )
            for rows in charges
        )
        intensity = fsum(component**2 for component in derivatives)
        results.append((mode, wavenumber, intensity))
        if mode == 3 * nions:
            break
        mode_line = first_data_line(outcar)

    if not results:
        raise ValueError("no vibrational modes in the SQRT(mass) block")
    if mode_line.lstrip()[:1].isdigit() and not MODE.match(mode_line):
        raise ValueError("malformed vibrational mode header in the SQRT(mass) block")
    return results


def read_outcar(path, axes):
    nions = None
    charges = None
    modes_offset = None
    with path.open(encoding="utf-8", errors="replace") as outcar:
        for line in iter(outcar.readline, ""):
            if nions is None and (match := NIONS.search(line)):
                nions = int(match[1])
                if nions == 0:
                    raise ValueError("NIONS must be positive")
            elif charges is None and BORN_HEADER in line:
                if nions is None:
                    raise ValueError("missing NIONS before the Born charge block")
                charges = read_born(outcar, nions, axes)
            elif modes_offset is None and MODE_HEADER in line:
                modes_offset = outcar.tell()
            if charges is not None and modes_offset is not None:
                outcar.seek(modes_offset)
                return nions, read_modes(outcar, nions, charges)

    if nions is None:
        raise ValueError("NIONS not found")
    if charges is None:
        raise ValueError("Born effective charges not found")
    raise ValueError("mass-scaled eigenvectors not found (use NWRITE=3 in VASP)")


def write_results(nions, modes, surface):
    directory = Path("intensities/results")
    directory.mkdir(parents=True, exist_ok=True)
    peak = max(intensity for _, _, intensity in modes)
    with (directory / "exact.res.txt").open("w") as raw, (
        directory / "results.txt"
    ).open("w") as normalized:
        for mode, wavenumber, intensity in modes:
            raw.write(f"{mode:03d} {wavenumber:.12g} {intensity:.16g}\n")
            relative = intensity / peak if peak else 0.0
            line = f"{mode:03d} {wavenumber:6.1f} {relative:5.3f}\n"
            normalized.write(line)
            sys.stdout.write(line)

    axes = "xyz" if surface is None else "xyz"[surface - 1]
    (directory / "statistics.txt").write_text(
        f"{nions:5d} atoms found\n"
        f"{len(modes):5d} vibrations found\n"
        f"      dipole components used: {axes}\n",
        encoding="utf-8",
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("outcar", nargs="?", type=Path, default=Path("OUTCAR"))
    parser.add_argument(
        "-surface", "--surface", type=int, choices=(1, 2, 3),
        help="apply the surface selection rule for a Cartesian normal (1=x, 2=y, 3=z)",
    )
    args = parser.parse_args()
    axes = (args.surface,) if args.surface is not None else (1, 2, 3)

    try:
        nions, modes = read_outcar(args.outcar, axes)
        write_results(nions, modes, args.surface)
    except (OSError, ValueError, OverflowError) as error:
        parser.exit(1, f"{parser.prog}: {args.outcar}: {error}\n")


if __name__ == "__main__":
    main()
