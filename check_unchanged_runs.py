#!/usr/bin/env python3
"""Are the controls identical in every printed digit with both versions?
usage: check_unchanged_runs.py <output folder 1> <output folder 2>

Compared are energies (without the column of the used time), positions, velocities, forces, stress and the total energies in the output.
"""
import sys
from pathlib import Path

from make_inputs import CONTROLS
from make_table import read_lines


def numbers(folder, name):
    lines = read_lines(folder / name)
    if name.endswith("ener"):
        return [line.split()[:6] for line in lines]
    return [line for line in lines if "ENERGY| Total" in line] if name == "run.out" else lines


first, second = (Path(argument) for argument in sys.argv[1:3])
files = ("run-1.ener", "run-pos-1.xyz", "run-vel-1.xyz", "run-frc-1.xyz", "run-1.stress", "run.out")
different = [run for run in CONTROLS if not numbers(first / run, "run.out") or not numbers(first / run, "run-pos-1.xyz")
             or any(numbers(first / run, name) != numbers(second / run, name) for name in files)]
print(f"{first.name} and {second.name}: {len(CONTROLS) - len(different)} of {len(CONTROLS)} runs identical", *different)
