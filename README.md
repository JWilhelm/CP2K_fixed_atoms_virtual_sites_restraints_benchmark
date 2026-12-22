# Forces that CP2K adds to fixed atoms

## What is wrong

CP2K sets the force on the atoms in `&MOTION &CONSTRAINT &FIXED_ATOMS` to zero. Afterwards it still adds other forces to atoms. Everything that
is added after this step (routine `force_env_calc_energy_force`, and the metadynamics in `metadyn_integrator`):

| what is added | the current CP2K master | pull request |
|---|---|---|
| force of a virtual site on the atoms that define it (`&VIRTUAL_SITE`) | fixed atoms move | right |
| external potential (`&FORCE_EVAL &EXTERNAL_POTENTIAL`) | fixed atoms move; the force on a virtual site is lost | right |
| restraint of a collective variable (`&COLLECTIVE &RESTRAINT`) | atoms with a fixed x, y or z coordinate move | right |
| restraint of a rigid group (`&G3X3`, `&G4X6` with `&RESTRAINT`) | an atom with one fixed coordinate loses the force along the other two, so the energy is not conserved | right |
| restraint of a position (`&FIXED_ATOMS &RESTRAINT`) | right | right |
| hills, extended Lagrangian, quadratic, quartic and Gaussian walls of metadynamics | right, the fixed atoms are treated again after the bias | right |
| reflective walls of metadynamics | fixed atoms move | not changed, see below |
| PLUMED | the fixed atoms are treated again after the bias (read in the code, not tested) | not changed |

The first version of `&FIXED_ATOMS` set the forces to zero as the last step (2005); restraints (2006), the external potential and the virtual
sites (2008) were added behind it later. Neither the history nor the manual gives a reason for this order.

`PRINT FORCES INCLUDE_FIXED_ATOMS` should print the force that a fixed atom would have without the constraint. It is wrong when the virtual
site itself is a fixed atom, for restraints of rigid groups, and for restraints of a collective variable with a fixed atom.

The pull request applies restraints, external potential and virtual sites first and sets the forces of the fixed atoms to zero at the
end. The restraints no longer treat fixed atoms themselves.

## Test set

39 systems in which one of these forces acts on a fixed atom or a virtual site, and 26 controls: fixed atoms without such a force, and
restraints, external potential, metadynamics or virtual sites without fixed atoms. MD runs last 100 fs (0.25 fs per step). The energy
and forces come from force fields, GFN1-xTB, QM/MM with AM1 and MIXED (half force field, half GFN1-xTB). Runs are NVE, NVT, NPT,
geometry optimisations with BFGS, CG and LBFGS, and a cell optimisation. In addition the forces of 12 systems are printed twice, with
fixed atoms and `INCLUDE_FIXED_ATOMS`, and without fixed atoms: both must be the same.

The table lists the largest change of a fixed x, y or z coordinate (not the length of the displacement vector). A run counts as wrong
when it does not finish, when a fixed coordinate changes by 10⁻⁶ Å or more, when the force printed for a fixed component is not zero,
when a geometry optimisation does not converge, or when the conserved quantity of an NVE run changes by 1 mHa or more (not checked
with hills, which add energy, and with reflective walls). The cell optimisation (a control) is stopped after 20 steps and need not converge.

Changes of the set after first runs with the current CP2K master: the external potential was 100 times too strong (atoms collided); the
limit for the conserved quantity was raised from 0.1 to 1 mHa (flexible water with a cutoff of 4.9 Å drifts by up to 0.3 mHa without any
fixed atom); a control with virtual sites at constant pressure was replaced by one at constant temperature (CP2K stops: "Virtual Site
Constraint/Restraint not implemented for SHAKE_ROLL!"); two geometry optimisations with virtual sites were added; the systems with
metadynamics and with restraints of rigid groups, and a distance restraint with a fixed oxygen, were added; the walls were moved so that they act, and the 3x3 restraint was
made as stiff as the O-H bonds, which CP2K leaves out in a molecule with this restraint.

## Result (the same counts with 1 and 2 MPI ranks)

| | systems wrong | printed forces wrong | controls wrong |
|---|---|---|---|
| the current CP2K master | 26 of 39 | 4 of 12 | 1 of 26 |
| pull request | 2 of 39 | 0 of 12 | 1 of 26 |

- The 2 systems that stay wrong are the reflective walls of metadynamics. This wall turns around the velocities of all atoms of the
  collective variable, also of fixed ones, after the fixed atoms were treated. It has a second error: its result depends on the number of MPI
  ranks, also without any fixed atom (`control_water_reflective_wall`: conserved quantity after 100 fs -0.33596 Ha with 1 rank and
  -0.33267 Ha with 2 ranks), because every rank only knows the velocities of its own atoms. Both are errors of `metadyn_forces` and not part
  of the pull request.
- The control that is wrong with both versions is `control_virtual_site_pair_bfgs`: the geometry optimisation of two TIP4P molecules without
  any fixed atom stops, because atoms come too close. This is a separate problem.
- All 26 controls are identical in every printed digit with both versions (`check_unchanged_runs.py`): energies, positions, velocities,
  forces and stress.

The table of all test cases is in `table_all_cases.md`.

Another error, not changed: with several 3x3 (or 4x6) restraints in one molecule, CP2K uses the distances of the last one for all of them
(`restraint_3x3_low`, `restraint_4x6_low`), so the energy depends on their order in the input. Every molecule of this test set has only one.

Not tested, and not changed: a metadynamics bias on a virtual site; forces of an external potential, a restraint or a virtual site on
atoms of a core-shell model.

## Rerun

    python3 make_inputs.py
    ./run_all.sh <cp2k.psmp> <output folder> <MPI ranks> <runs at the same time> [pattern]
    python3 make_table.py <output folder> ... > table_all_cases.md
    python3 check_unchanged_runs.py <output folder 1> <output folder 2>

The larger outputs are compressed with `xz`; the scripts read them as they are. In all outputs the account name and the scratch path are replaced by `user` and `/scratch/...` (`neutral_paths.py`). Wavefunction files are not
included. Versions: `versions.txt`.
