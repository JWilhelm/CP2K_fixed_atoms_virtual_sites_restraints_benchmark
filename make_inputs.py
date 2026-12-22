#!/usr/bin/env python3
"""Write all CP2K inputs of the test set: fixed atoms that get a force from a virtual site, an external potential, a restraint
or metadynamics.

Groups of systems
 - virtual_site: a fixed atom belongs to a TIP4P water molecule, whose virtual site passes its force on to the atom,
 - external: EXTERNAL_POTENTIAL acts on fixed atoms or on virtual sites,
 - restraint: a restraint acts on a fixed atom, or on an atom of which only some components are fixed,
 - metadynamics: hills or a wall of a collective variable act on a fixed atom,
 - control: fixed atoms without any of these, or virtual sites without fixed atoms: nothing may change,
 - forces: single force evaluations, with fixed atoms and PRINT FORCES INCLUDE_FIXED_ATOMS, and without fixed atoms.
"""
from pathlib import Path

HERE = Path(__file__).parent
TIME_STEP = 0.25  # fs
N_STEPS = 400
PRINT_INTERVAL = 10  # MD steps
SITE_WEIGHT = 0.128012065  # of each hydrogen atom in the position of the virtual site

WATER = (HERE / "start_structures/water32.coord").read_text()
WATER_BOX = 9.865
AMMONIA = (HERE / "start_structures/ammonia64.coord").read_text()
WATER_DIMER = """      O  3.000  3.000  3.000   H2O
      H  3.957  3.000  3.000   H2O
      H  2.760  3.927  3.000   H2O
      O  5.850  3.100  3.000   H2O
      H  6.150  2.650  3.790   H2O
      H  6.150  2.650  2.210   H2O
"""


def write_liquid_tip4p():
    """The 32 water molecules with a virtual site on each: coordinates and connectivity file"""
    atoms = [(line.split()[0], [float(x) for x in line.split()[1:4]]) for line in WATER.splitlines()]
    coordinates, psf_atoms, bonds = "", "", []
    for m in range(0, len(atoms), 3):
        oxygen, hydrogen_1, hydrogen_2 = (r for _, r in atoms[m:m + 3])
        site = [o + SITE_WEIGHT*(h1 - o) + SITE_WEIGHT*(h2 - o) for o, h1, h2 in zip(oxygen, hydrogen_1, hydrogen_2)]
        first, molecule = m//3*4 + 1, m//3 + 1
        for k, (kind, charge, mass, r) in enumerate((("OW", 0.0, 15.9994, oxygen), ("HW", 0.52, 1.008, hydrogen_1),
                                                     ("HW", 0.52, 1.008, hydrogen_2), ("MW", -1.04, 0.0, site))):
            coordinates += f"      {kind} " + " ".join(f"{x:.10f}" for x in r) + "\n"
            psf_atoms += f"{first + k:10d} MOL1 {molecule:5d}        TIP      {kind}      {kind} {charge:13.6f} {mass:13.3f}           0\n"
        bonds += [(first, first + 1), (first, first + 2), (first + 3, first + 1), (first + 3, first + 2), (first + 3, first)]
    lines = ["".join(f"{a:10d}{b:10d}" for a, b in bonds[i:i + 4]) for i in range(0, len(bonds), 4)]
    psf = f"PSF EXT\n\n         1 !NTITLE\n   32 TIP4P water molecules\n\n{4*len(atoms)//3:10d} !NATOM\n{psf_atoms}\n\n"
    psf += f"{len(bonds):10d} !NBOND\n" + "\n".join(lines) + "\n\n         0 !NTHETA\n\n         0 !NPHI\n\n         0 !NIMPHI\n"
    psf += "\n         0 !NDON\n\n         0 !NACC\n\n         0 !NNB\n"
    (HERE / "start_structures/tip4p32.psf").write_text(psf)
    return coordinates


# --- force fields ---
def charges(values):
    return "".join(f"      &CHARGE\n        ATOM {a}\n        CHARGE {q}\n      &END CHARGE\n" for a, q in values)


def lennard_jones(pairs, rcut):
    text = "      &NONBONDED\n"
    for a, b, eps, sigma in pairs:
        text += (f"        &LENNARD-JONES\n          ATOMS {a} {b}\n          EPSILON [kcalmol] {eps}\n"
                 f"          SIGMA [angstrom] {sigma}\n          RCUT [angstrom] {rcut}\n        &END LENNARD-JONES\n")
    return text + "      &END NONBONDED\n"


def bond(a, b, k, r0):
    return (f"      &BOND\n        ATOMS {a} {b}\n        K [kcalmol*angstrom^-2] {k}\n"
            f"        R0 [angstrom] {r0}\n      &END BOND\n")


def bend(a, b, c, k, theta0):
    return (f"      &BEND\n        ATOMS {a} {b} {c}\n        K [kcalmol*rad^-2] {k}\n"
            f"        THETA0 [deg] {theta0}\n      &END BEND\n")


NO_EWALD = "        EWALD_TYPE NONE\n"


def spme(gmax, alpha=0.5):
    return f"        ALPHA {alpha}\n        EWALD_TYPE SPME\n        GMAX {gmax}\n        O_SPLINE 6\n"


def mm(force_field, ewald):
    return (f"  &MM\n    &FORCEFIELD\n{force_field}    &END FORCEFIELD\n"
            f"    &POISSON\n      &EWALD\n{ewald}      &END EWALD\n    &END POISSON\n  &END MM\n")


def subsys(cell, coordinates, extra=""):
    coord = f"    &COORD\n{coordinates}    &END COORD\n" if coordinates else ""
    return f"  &SUBSYS\n    &CELL\n      ABC {cell} {cell} {cell}\n    &END CELL\n{coord}{extra}  &END SUBSYS\n"


def force_eval(method, body):
    return f"&FORCE_EVAL\n  METHOD {method}\n  STRESS_TENSOR @STRESS@\n@EXTRA@{body}&END FORCE_EVAL\n"


WATER_FF = (charges([("O", -0.82), ("H", 0.41)]) + bend("H", "O", "H", 37.95, 113.24) + bond("O", "H", 529.581, 1.012)
            + lennard_jones([("O", "O", 0.1554253, 3.165492), ("O", "H", 0.0, 3.0), ("H", "H", 0.0, 3.0)], 4.9))
SE = "    &QS\n      METHOD AM1\n      &SE\n      &END SE\n    &END QS\n"
XTB = "    &QS\n      EPS_DEFAULT 1.0E-12\n      METHOD XTB\n      &XTB\n        DO_EWALD T\n      &END XTB\n    &END QS\n"


def dft(method, guess):
    return f"  &DFT\n{method}    &SCF\n      EPS_SCF 1.0E-8\n      MAX_SCF 100\n      SCF_GUESS {guess}\n    &END SCF\n  &END DFT\n"


def water(extra=""):
    return force_eval("FIST", mm(WATER_FF, spme(25)) + subsys(WATER_BOX, WATER, extra))


def ammonia():
    """64 molecules in a periodic box"""
    kinds = "    &KIND NH3\n      ELEMENT N\n    &END KIND\n    &KIND HC\n      ELEMENT H\n    &END KIND\n"
    force_field = (charges([("NH3", -1.14), ("HC", 0.38)]) + bend("HC", "NH3", "HC", 44.0, 109.5) + bond("NH3", "HC", 403.0, 1.04)
                   + lennard_jones([("NH3", "NH3", 0.2, 3.296), ("NH3", "HC", 0.0959, 1.848), ("HC", "HC", 0.046, 0.400)], 6.9))
    return force_eval("FIST", mm(force_field, spme(27)) + subsys(13.858, AMMONIA, kinds))


def water_dimer():
    return force_eval("FIST", mm(WATER_FF, spme(25)) + subsys(12.0, WATER_DIMER))


def xtb_dimer():
    return force_eval("QUICKSTEP", dft(XTB, "MOPAC") + subsys(12.0, WATER_DIMER))


def qmmm_dimer():
    """First molecule AM1 (QM), second molecule force field (MM)"""
    qmmm = "  &QMMM\n    CENTER NEVER\n    ECOUPL NONE\n    &CELL\n      ABC 6.0 6.0 6.0\n    &END CELL\n    &QM_KIND H\n      MM_INDEX 2 3\n"
    qmmm += "    &END QM_KIND\n    &QM_KIND O\n      MM_INDEX 1\n    &END QM_KIND\n  &END QMMM\n"
    return force_eval("QMMM", dft(SE, "ATOMIC") + mm(WATER_FF, spme(40, 0.44)) + qmmm + subsys(20.0, WATER_DIMER))


def mixed_dimer():
    """Half of the force field plus half of GFN1-xTB"""
    mixed = ("  &MIXED\n    MIXING_TYPE LINEAR_COMBINATION\n    &LINEAR\n      LAMBDA 0.5\n    &END LINEAR\n  &END MIXED\n")
    parts = "".join(force_eval(m, b).replace("@EXTRA@", "").replace("@STRESS@", "NONE")
                    for m, b in (("FIST", mm(WATER_FF, spme(25)) + subsys(12.0, WATER_DIMER)),
                                 ("QUICKSTEP", dft(XTB, "MOPAC") + subsys(12.0, WATER_DIMER))))
    return ("&MULTIPLE_FORCE_EVALS\n  FORCE_EVAL_ORDER 2 3\n&END MULTIPLE_FORCE_EVALS\n"
            + force_eval("MIXED", mixed + subsys(12.0, WATER_DIMER)) + parts)


def tip4p(liquid):
    """TIP4P water with flexible bonds: two molecules without periodic images, or 32 molecules in a periodic box"""
    bends = "".join(bend(a, b, c, 75.0 if (a, b, c) == ("HW", "OW", "HW") else 0.0, 104.52)
                    for a, b, c in (("HW", "OW", "HW"), ("HW", "OW", "MW"), ("MW", "HW", "OW"), ("MW", "HW", "HW"),
                                    ("OW", "HW", "HW"), ("OW", "MW", "HW"), ("HW", "MW", "HW")))
    bonds = "".join(bond(a, b, 600.0 if (a, b) == ("OW", "HW") else 0.0, 0.9572)
                    for a, b in (("OW", "HW"), ("OW", "MW"), ("HW", "HW"), ("HW", "MW")))
    pairs = [("OW", "OW", 0.155, 3.15365)]
    pairs += [(a, b, 0.0, 1.0) for a, b in (("OW", "MW"), ("OW", "HW"), ("HW", "HW"), ("HW", "MW"), ("MW", "MW"))]
    rcut = 4.9 if liquid else 12.0
    spline = f"      &SPLINE\n        EMAX_SPLINE 1000000.0\n        RCUT_NB [angstrom] {rcut}\n      &END SPLINE\n"
    force_field = charges([("OW", 0.0), ("HW", 0.52), ("MW", -1.04)]) + bends + bonds + lennard_jones(pairs, rcut) + spline
    kinds = "".join(f"    &KIND {k}\n      ELEMENT {e}\n      MASS {m}\n    &END KIND\n"
                    for k, e, m in (("OW", "O", 15.9994), ("HW", "H", 1.008), ("MW", "H", 0.0)))
    psf = "tip4p32.psf" if liquid else "water_tip4p.psf"
    topology = f"    &TOPOLOGY\n      CONN_FILE_FORMAT PSF\n      CONN_FILE_NAME ../../start_structures/{psf}\n"
    if not liquid:
        topology += "      COORDINATE PDB\n      COORD_FILE_NAME ../../start_structures/water_tip4p.pdb\n"
    topology += "    &END TOPOLOGY\n"
    return force_eval("FIST", mm(force_field, spme(25) if liquid else NO_EWALD)
                      + subsys(WATER_BOX if liquid else 40.0, LIQUID_TIP4P if liquid else "", kinds + topology))


# --- constraints, restraints, external potential ---
def fixed(which, components="XYZ", extra=""):
    return f"    &FIXED_ATOMS\n      COMPONENTS_TO_FIX {components}\n      LIST {which}\n{extra}    &END FIXED_ATOMS\n"


def restraint(k):
    return f"      &RESTRAINT\n        K {k}\n      &END RESTRAINT\n"


def collective(extra=""):
    return f"    &COLLECTIVE\n      COLVAR 1\n      INTERMOLECULAR\n{extra}    &END COLLECTIVE\n"


VIRTUAL_SITE = (f"    &VIRTUAL_SITE\n      ATOMS 4 2 1 3\n      MOLECULE 1\n      PARAMETERS {SITE_WEIGHT} {SITE_WEIGHT}\n"
                "    &END VIRTUAL_SITE\n")
RIGID_TIP4P = "    &G3X3\n      ATOMS 1 2 3\n      DISTANCES 1.89035 1.89035 3.0869\n      MOLECULE 1\n    &END G3X3\n"
G3X3 = "    &G3X3\n      ATOMS 1 2 3\n      DISTANCES [angstrom] 1.0 1.0 1.633\n      MOLECULE 1\n{restraint}    &END G3X3\n"
G4X6 = ("    &G4X6\n      ATOMS 1 2 3 4\n      DISTANCES 1.9275 1.9275 1.9275 3.1483 3.1483 3.1483\n      MOLECULE 1\n"
        "{restraint}    &END G4X6\n")
DISTANCE = "    &COLVAR\n      &DISTANCE\n        ATOMS 1 16\n      &END DISTANCE\n    &END COLVAR\n"
EXTERNAL = ("  &EXTERNAL_POTENTIAL\n    FUNCTION 0.00002*((X-9.0)^2+(Y-9.0)^2+(Z-9.0)^2)\n  &END EXTERNAL_POTENTIAL\n")
HILLS = "      DO_HILLS T\n      NT_HILLS 10\n      WW 1.0E-3\n"
LAGRANGE = "      LAGRANGE T\n"
SPRING = "        LAMBDA 0.5\n        MASS 50.0\n"
WALL_POSITION = 3.3  # Angstrom; the distance at the start is 3.62 Angstrom: the wall acts from the first step on


def metadynamics(options, metavar=""):
    return (f"  &FREE_ENERGY\n    &METADYN\n{options}      &METAVAR\n        COLVAR 1\n        SCALE 0.1\n{metavar}      &END METAVAR\n"
            "    &END METADYN\n  &END FREE_ENERGY\n")


def wall(kind, keywords):
    return metadynamics("      DO_HILLS F\n", f"        &WALL\n          POSITION [angstrom] {WALL_POSITION}\n          TYPE {kind}\n"
                        f"          &{kind}\n{keywords}          &END {kind}\n        &END WALL\n")


WALL_PLUS = "            DIRECTION WALL_PLUS\n"
QUADRATIC_WALL = wall("QUADRATIC", WALL_PLUS + "            K 0.05\n")
QUARTIC_WALL = wall("QUARTIC", WALL_PLUS + "            K 0.05\n")
GAUSSIAN_WALL = wall("GAUSSIAN", "            SIGMA 0.5\n            WW 0.005\n")
REFLECTIVE_WALL = wall("REFLECTIVE", WALL_PLUS)
CSVR = "    &THERMOSTAT\n      TYPE CSVR\n      &CSVR\n        TIMECON 100\n      &END CSVR\n    &END THERMOSTAT\n"
BAROSTAT = "    &BAROSTAT\n      PRESSURE 1.0\n      TIMECON 500\n    &END BAROSTAT\n"

LIQUID_TIP4P = write_liquid_tip4p()


def case(evaluation, constraints="", which=(), components="", kind="NVE", temperature=300, external=False, bias="",
         energy_conserved=True):
    return {"evaluation": evaluation, "constraints": constraints, "which": list(which), "components": components,
            "kind": kind, "temperature": temperature, "external": external, "bias": bias, "energy_conserved": energy_conserved}


# name: force evaluation, constraints, numbers of the fixed atoms, fixed components, kind of run
PAIR, LIQUID = tip4p(False), tip4p(True)
SYSTEMS = {
    "virtual_site_pair_oxygen": case(PAIR, VIRTUAL_SITE + fixed("1"), [1], "xyz", temperature=100),
    "virtual_site_pair_hydrogen": case(PAIR, VIRTUAL_SITE + fixed("2"), [2], "xyz", temperature=100),
    "virtual_site_pair_molecule": case(PAIR, VIRTUAL_SITE + fixed("1..3"), [1, 2, 3], "xyz", temperature=100),
    "virtual_site_pair_molecule_and_site": case(PAIR, VIRTUAL_SITE + fixed("1..4"), [1, 2, 3], "xyz", temperature=100),
    "virtual_site_pair_oxygen_x": case(PAIR, VIRTUAL_SITE + fixed("1", "X"), [1], "x", temperature=100),
    "virtual_site_pair_oxygen_yz": case(PAIR, VIRTUAL_SITE + fixed("1", "YZ"), [1], "yz", temperature=100),
    "virtual_site_pair_rigid_oxygen": case(PAIR, "    CONSTRAINT_INIT T\n" + RIGID_TIP4P + VIRTUAL_SITE + fixed("1"), [1], "xyz",
                                           temperature=100),
    "virtual_site_liquid_oxygen": case(LIQUID, VIRTUAL_SITE + fixed("1"), [1], "xyz"),
    "virtual_site_liquid_16_molecules": case(LIQUID, VIRTUAL_SITE + fixed("1..64"), range(1, 65), "xyz"),
    "virtual_site_liquid_16_molecules_z": case(LIQUID, VIRTUAL_SITE + fixed("1..64", "Z"), range(1, 65), "z"),
    "virtual_site_liquid_oxygen_nvt": case(LIQUID, VIRTUAL_SITE + fixed("1"), [1], "xyz", "NVT"),
    "virtual_site_pair_oxygen_bfgs": case(PAIR, VIRTUAL_SITE + fixed("1"), [1], "xyz", "BFGS"),
    "external_water_oxygen": case(water(), fixed("1"), [1], "xyz", external=True),
    "external_water_16_molecules": case(water(), fixed("1..48"), range(1, 49), "xyz", external=True),
    "external_water_molecule_z": case(water(), fixed("1..3", "Z"), [1, 2, 3], "z", external=True),
    "external_water_oxygen_nvt": case(water(), fixed("1"), [1], "xyz", "NVT", external=True),
    "external_xtb_dimer_oxygen": case(xtb_dimer(), fixed("1"), [1], "xyz", external=True),
    "external_qmmm_dimer_qm_oxygen": case(qmmm_dimer(), fixed("1"), [1], "xyz", external=True),
    "external_mixed_dimer_oxygen": case(mixed_dimer(), fixed("1"), [1], "xyz", external=True),
    "external_dimer_oxygen_bfgs": case(water_dimer(), fixed("1"), [1], "xyz", "BFGS", external=True),
    "external_dimer_oxygen_cg": case(water_dimer(), fixed("1"), [1], "xyz", "CG", external=True),
    "external_dimer_oxygen_lbfgs": case(water_dimer(), fixed("1"), [1], "xyz", "LBFGS", external=True),
    "external_virtual_site_pair": case(PAIR, VIRTUAL_SITE, temperature=100, external=True),
    "external_virtual_site_pair_oxygen": case(PAIR, VIRTUAL_SITE + fixed("1"), [1], "xyz", temperature=100, external=True),
    "external_virtual_site_liquid": case(LIQUID, VIRTUAL_SITE, external=True),
    "restraint_distance_oxygen": case(water(DISTANCE), fixed("1") + collective(
        "      TARGET [angstrom] 4.0\n" + restraint(0.05)), [1], "xyz"),
    "restraint_distance_oxygen_z": case(water(DISTANCE), fixed("1", "Z") + collective(
        "      TARGET [angstrom] 4.0\n" + restraint(0.05)), [1], "z"),
    "restraint_3x3_water_oxygen": case(water(), fixed("1") + G3X3.format(restraint=restraint(0.2)), [1], "xyz"),
    "restraint_3x3_water_oxygen_z": case(water(), fixed("1", "Z") + G3X3.format(restraint=restraint(0.2)), [1], "z"),
    "restraint_4x6_ammonia_nitrogen": case(ammonia(), fixed("1") + G4X6.format(restraint=restraint(0.05)), [1], "xyz"),
    "restraint_4x6_ammonia_nitrogen_z": case(ammonia(), fixed("1", "Z") + G4X6.format(restraint=restraint(0.05)), [1], "z"),
    "metadynamics_hills_oxygen": case(water(DISTANCE), fixed("1"), [1], "xyz", bias=metadynamics(HILLS), energy_conserved=False),
    "metadynamics_hills_oxygen_z": case(water(DISTANCE), fixed("1", "Z"), [1], "z", bias=metadynamics(HILLS), energy_conserved=False),
    "metadynamics_lagrange_oxygen": case(water(DISTANCE), fixed("1"), [1], "xyz", bias=metadynamics(HILLS + LAGRANGE, SPRING),
                                         energy_conserved=False),
    "metadynamics_quadratic_wall_oxygen": case(water(DISTANCE), fixed("1"), [1], "xyz", bias=QUADRATIC_WALL),
    "metadynamics_quartic_wall_oxygen": case(water(DISTANCE), fixed("1"), [1], "xyz", bias=QUARTIC_WALL),
    "metadynamics_gaussian_wall_oxygen": case(water(DISTANCE), fixed("1"), [1], "xyz", bias=GAUSSIAN_WALL),
    "metadynamics_reflective_wall_oxygen": case(water(DISTANCE), fixed("1"), [1], "xyz", bias=REFLECTIVE_WALL, energy_conserved=False),
    "metadynamics_reflective_wall_oxygen_z": case(water(DISTANCE), fixed("1", "Z"), [1], "z", bias=REFLECTIVE_WALL,
                                                  energy_conserved=False),
}
CONTROLS = {
    "control_water_no_constraint": case(water()),
    "control_water_oxygen": case(water(), fixed("1"), [1], "xyz"),
    "control_water_16_molecules": case(water(), fixed("1..48"), range(1, 49), "xyz"),
    "control_water_molecule_z": case(water(), fixed("1..3", "Z"), [1, 2, 3], "z"),
    "control_water_position_restraint": case(water(), fixed("1", extra=restraint(0.01))),
    "control_water_distance_constraint_and_oxygen": case(water(DISTANCE), collective() + fixed("1"), [1], "xyz"),
    "control_water_distance_restraint_and_oxygen": case(water(DISTANCE), collective(restraint(0.01)) + fixed("1"), [1], "xyz"),
    "control_water_external_potential": case(water(), external=True),
    "control_water_3x3_restraint": case(water(), G3X3.format(restraint=restraint(0.2))),
    "control_ammonia_4x6_restraint": case(ammonia(), G4X6.format(restraint=restraint(0.05))),
    "control_water_hills": case(water(DISTANCE), bias=metadynamics(HILLS), energy_conserved=False),
    "control_water_quadratic_wall": case(water(DISTANCE), bias=QUADRATIC_WALL),
    "control_water_reflective_wall": case(water(DISTANCE), bias=REFLECTIVE_WALL, energy_conserved=False),
    "control_water_oxygen_nvt": case(water(), fixed("1"), [1], "xyz", "NVT"),
    "control_water_oxygen_npt": case(water(), fixed("1"), [], "", "NPT_I"),
    "control_xtb_dimer_oxygen": case(xtb_dimer(), fixed("1"), [1], "xyz"),
    "control_qmmm_dimer_qm_oxygen": case(qmmm_dimer(), fixed("1"), [1], "xyz"),
    "control_mixed_dimer_oxygen": case(mixed_dimer(), fixed("1"), [1], "xyz"),
    "control_dimer_oxygen_bfgs": case(water_dimer(), fixed("1"), [1], "xyz", "BFGS"),
    "control_dimer_oxygen_cg": case(water_dimer(), fixed("1"), [1], "xyz", "CG"),
    "control_dimer_oxygen_lbfgs": case(water_dimer(), fixed("1"), [1], "xyz", "LBFGS"),
    "control_water_oxygen_cell_opt": case(water(), fixed("1"), [], "", "CELL_OPT"),
    "control_virtual_site_pair": case(PAIR, VIRTUAL_SITE, temperature=100),
    "control_virtual_site_pair_bfgs": case(PAIR, VIRTUAL_SITE, kind="BFGS"),
    "control_virtual_site_liquid": case(LIQUID, VIRTUAL_SITE),
    "control_virtual_site_liquid_nvt": case(LIQUID, VIRTUAL_SITE, kind="NVT"),
}
# single force evaluations of these systems, with and without the fixed atoms
FORCES = ("virtual_site_pair_oxygen", "virtual_site_pair_oxygen_x", "virtual_site_liquid_16_molecules", "external_water_16_molecules",
          "external_xtb_dimer_oxygen", "external_virtual_site_pair_oxygen", "restraint_distance_oxygen", "restraint_distance_oxygen_z",
          "restraint_3x3_water_oxygen_z", "restraint_4x6_ammonia_nitrogen", "control_water_distance_restraint_and_oxygen", "control_water_16_molecules")

PRINT_OPTIONS = "  &PRINT\n    &FORCES ON\n      NDIGITS 10\n@INCLUDE@    &END FORCES\n    &STRESS_TENSOR ON\n    &END STRESS_TENSOR\n  &END PRINT\n"


def motion(kind, constraints, temperature, bias):
    text = "&MOTION\n"
    if constraints:
        text += f"  &CONSTRAINT\n    SHAKE_TOLERANCE 1.0E-10\n{constraints}  &END CONSTRAINT\n"
    text += bias
    each = f"      &EACH\n        MD {PRINT_INTERVAL}\n        GEO_OPT 1\n        CELL_OPT 1\n      &END EACH\n"
    if kind in ("BFGS", "CG", "LBFGS"):
        text += f"  &GEO_OPT\n    MAX_ITER 500\n    OPTIMIZER {kind}\n  &END GEO_OPT\n"
    elif kind == "CELL_OPT":
        text += "  &CELL_OPT\n    MAX_ITER 20\n    OPTIMIZER BFGS\n  &END CELL_OPT\n"
    elif kind != "ENERGY_FORCE":
        text += f"  &MD\n    ENSEMBLE {kind}\n    STEPS {N_STEPS}\n    TEMPERATURE {temperature}\n    TIMESTEP {TIME_STEP}\n"
        text += (CSVR if kind != "NVE" else "") + (BAROSTAT if kind == "NPT_I" else "") + "  &END MD\n"
    text += "  &PRINT\n    &RESTART OFF\n    &END RESTART\n    &RESTART_HISTORY OFF\n    &END RESTART_HISTORY\n"
    for name in ("TRAJECTORY", "VELOCITIES", "FORCES", "STRESS"):
        fmt = "" if name == "STRESS" else "      FORMAT XYZ\n"
        text += f"    &{name} ON\n{fmt}{each}    &END {name}\n"
    return text + "  &END PRINT\n&END MOTION\n"


def write(name, c, kind, constraints, extra=""):
    run_type = {"BFGS": "GEO_OPT", "CG": "GEO_OPT", "LBFGS": "GEO_OPT", "CELL_OPT": "CELL_OPT",
                "ENERGY_FORCE": "ENERGY_FORCE"}.get(kind, "MD")
    stress = "ANALYTICAL" if kind in ("NPT_I", "CELL_OPT") else "NONE"
    text = f"&GLOBAL\n  PRINT_LEVEL LOW\n  PROJECT run\n  RUN_TYPE {run_type}\n&END GLOBAL\n\n"
    text += motion(kind, constraints, c["temperature"], c["bias"]) + "\n" + c["evaluation"]
    text = text.replace("@EXTRA@", extra + (EXTERNAL if c["external"] else "")).replace("@STRESS@", stress)
    folder = HERE / "inputs" / name
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "run.inp").write_text(text)


def main():
    for name, c in {**SYSTEMS, **CONTROLS}.items():
        write(name, c, c["kind"], c["constraints"])
    for name in FORCES:
        c = {**SYSTEMS, **CONTROLS}[name]
        free = c["constraints"]
        while "&FIXED_ATOMS" in free:
            start, end = free.index("    &FIXED_ATOMS"), free.index("    &END FIXED_ATOMS\n") + len("    &END FIXED_ATOMS\n")
            free = free[:start] + free[end:]
        include = "      INCLUDE_FIXED_ATOMS T\n"
        write(f"forces_{name}__fixed", c, "ENERGY_FORCE", c["constraints"], PRINT_OPTIONS.replace("@INCLUDE@", include))
        write(f"forces_{name}__nothing_fixed", c, "ENERGY_FORCE", free, PRINT_OPTIONS.replace("@INCLUDE@", ""))


if __name__ == "__main__":
    main()
