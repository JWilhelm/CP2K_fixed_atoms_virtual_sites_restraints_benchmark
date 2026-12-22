#!/usr/bin/env python3
"""Table of all test cases.  usage: make_table.py <output folder> [<output folder> ...]

For every molecular dynamics run and geometry optimisation:
 - largest change of a fixed x, y or z coordinate from the start position (all printed steps),
 - change of the conserved quantity between the first and the last step (molecular dynamics),
 - number of optimisation steps and "converged" or "not converged" (geometry optimisation).
Such a run counts as wrong when it does not finish, when a number is not finite, when a fixed coordinate changes by
1.0E-6 Angstrom or more, when the force printed for a fixed component is not zero, when a geometry optimisation does not converge, or when the
conserved quantity of an NVE run changes by 1 mHa or more (not with hills, which add energy, and not with reflective walls).
For the pairs of single force evaluations with and without fixed atoms: largest difference between the forces printed with
INCLUDE_FIXED_ATOMS and the forces of the same system without fixed atoms; wrong above 1.0E-8 Ha/bohr.
"""
import lzma
import sys
from math import isfinite
from pathlib import Path

from make_inputs import CONTROLS, FORCES, SYSTEMS

FIXED_ATOM_MOVES_ABOVE = 1.0E-6  # Angstrom
CONSERVED_QUANTITY_CHANGES_ABOVE = 1.0  # mHa
FORCE_DIFFERS_ABOVE = 1.0E-8  # Ha/bohr


def read_lines(path):
    """Lines of an output file, which may be compressed (.xz)"""
    zipped = path.with_name(path.name + ".xz")
    if not zipped.exists() and not path.exists():
        return []
    return (lzma.decompress(zipped.read_bytes()).decode() if zipped.exists() else path.read_text()).splitlines()


def frames(path):
    """List of frames, each a list of x, y, z of all atoms"""
    lines = read_lines(path)
    if not lines:
        return []
    size = int(lines[0]) + 2
    return [[[float(x) for x in line.split()[1:4]] for line in lines[i + 2:i + size]] for i in range(0, len(lines), size)]


def printed_forces(folder):
    """Forces of all atoms printed by FORCE_EVAL%PRINT%FORCES"""
    return [[float(x) for x in line.split()[2:5]] for line in read_lines(folder / "run.out")
            if line.startswith(" FORCES|") and line.split()[1].isdigit()]


def analyse_run(folder, case):
    """(wrong, displacement, change of the conserved quantity or state of the optimisation)"""
    output = read_lines(folder / "run.out")
    positions, forces = frames(folder / "run-pos-1.xyz"), frames(folder / "run-frc-1.xyz")
    if not any("PROGRAM ENDED" in line for line in output) or not positions:
        return True, "aborted", ""
    components = [(a - 1, "xyz".index(c)) for a in case["which"] for c in case["components"]]
    moved = max((abs(frame[a][c] - positions[0][a][c]) for frame in positions for a, c in components), default=None)
    force = max((abs(frame[a][c]) for frame in forces for a, c in components), default=0.0)
    wrong = force > 0.0 or not all(isfinite(x) for frame in positions for r in frame for x in r)
    wrong = wrong or (moved is not None and not moved < FIXED_ATOM_MOVES_ABOVE)
    if case["kind"] in ("BFGS", "CG", "LBFGS", "CELL_OPT"):
        converged = any("GEOMETRY OPTIMIZATION COMPLETED" in line for line in output)
        steps = [line.split()[-1] for line in output if line.startswith(" OPTIMIZATION STEP:")][-1]
        state = f"{'converged' if converged else 'not converged'}, {steps} steps"
        wrong = wrong or not (converged or case["kind"] == "CELL_OPT")
    else:
        conserved = [float(line.split()[5]) for line in read_lines(folder / "run-1.ener")[1:]]
        change = 1000*(conserved[-1] - conserved[0])
        state = f"{change:.3f}"
        wrong = wrong or (case["kind"] == "NVE" and case["energy_conserved"] and not abs(change) < CONSERVED_QUANTITY_CHANGES_ABOVE)
    return wrong, "-" if moved is None else f"{moved:.6f}", state


def main():
    folders = [Path(argument) for argument in sys.argv[1:]]
    cases = {**SYSTEMS, **CONTROLS}
    names = " | ".join(f"{f.name.replace('_', ' ')}: displacement of the fixed atoms (Å) | change of the conserved quantity (mHa) or state"
                       for f in folders)
    print(f"| run | {names} |\n|---|" + "---|---|"*len(folders))
    wrong = {(f, group): [] for f in folders for group in ("systems", "controls", "forces")}
    for name, case in cases.items():
        row = []
        for f in folders:
            is_wrong, moved, state = analyse_run(f / name, case)
            if is_wrong:
                wrong[f, "systems" if name in SYSTEMS else "controls"].append(name)
            row += [f"{moved}{' **wrong**' if is_wrong else ''}", state]
        print(f"| {name} | " + " | ".join(row) + " |")
    print("\nForces printed with INCLUDE_FIXED_ATOMS compared with the same system without fixed atoms, largest difference (Ha/bohr)\n")
    print("| system | " + " | ".join(f.name.replace("_", " ") for f in folders) + " |\n|---|" + "---|"*len(folders))
    for name in FORCES:
        row = []
        for f in folders:
            with_fixed, without = (printed_forces(f / f"forces_{name}__{x}") for x in ("fixed", "nothing_fixed"))
            if not with_fixed or len(with_fixed) != len(without):
                difference = float("nan")
            else:
                difference = max(abs(x - y) for a, b in zip(with_fixed, without) for x, y in zip(a, b))
            if not difference < FORCE_DIFFERS_ABOVE:
                wrong[f, "forces"].append(name)
            row.append(f"{difference:.10f}{'' if difference < FORCE_DIFFERS_ABOVE else ' **wrong**'}")
        print(f"| {name} | " + " | ".join(row) + " |")
    print()
    for f in folders:
        print(f"{f.name}: systems wrong {len(wrong[f, 'systems'])} of {len(SYSTEMS)}, controls wrong {len(wrong[f, 'controls'])} of "
              f"{len(CONTROLS)}, printed forces wrong {len(wrong[f, 'forces'])} of {len(FORCES)}\n")


if __name__ == "__main__":
    main()
