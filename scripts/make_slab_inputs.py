"""HSE06-like Hartree-Fock (0.25 erfc(0.11 r)/r + 0.75 PBE exchange + PBE correlation) for slabs and graphene nanoribbons whose two sides do not overlap.
Writes <slab>_rihfxk (HF%RI, 3x3 k-points for the slabs, 6 along the ribbons; HF%RI_RS needs at least 2 k-points in each direction) and <slab>_reference (supercell at the Gamma point, four-centre integrals)."""
from pathlib import Path

VACUUM = 15.0  # Angstrom
OUT = Path(__file__).resolve().parent.parent / "inputs"
CHARGE = {"B": 3, "N": 5, "Mg": 10, "O": 6, "Li": 3, "F": 7, "C": 4, "H": 1}


def hbn(layers):  # AA' stacking, a = 2.504, distance of the layers 3.33 Angstrom
    a, d = 2.504, 3.33
    atoms = []
    for i in range(layers):
        first, second = ("B", "N") if i % 2 == 0 else ("N", "B")
        atoms += [(first, (0.0, 0.0, i * d)), (second, (0.0, a / 3**0.5, i * d))]
    return [(a, 0.0, 0.0), (-a / 2, a * 3**0.5 / 2, 0.0)], atoms


def rock_salt_001(cation, anion, lattice_constant, layers):  # primitive surface cell with one formula unit per layer
    b, d = lattice_constant / 2**0.5, lattice_constant / 2
    atoms = []
    for i in range(layers):
        s = (i % 2) * b / 2
        atoms += [(cation, (s, s, i * d)), (anion, (b / 2 - s, b / 2 - s, i * d))]
    return [(b, 0.0, 0.0), (0.0, b, 0.0)], atoms


def armchair_nanoribbon(dimer_lines):  # periodic along x (4.26 Angstrom), H at both edges, planar
    cc, ch = 1.42, 1.09
    a, d = 3 * cc, cc * 3**0.5 / 2
    atoms = []
    for i in range(dimer_lines):
        shift = 0.0 if i % 2 == 0 else 1.5 * cc
        x = [(shift + cc / 2) % a, (shift - cc / 2) % a]
        atoms += [("C", (v, i * d, 0.0)) for v in x]
        if i in (0, dimer_lines - 1):  # C-H bonds point outwards, 30 degrees away from y
            side = -1 if i == 0 else 1
            atoms += [("H", (x[0] + ch / 2, i * d + side * ch * 3**0.5 / 2, 0.0)), ("H", (x[1] - ch / 2, i * d + side * ch * 3**0.5 / 2, 0.0))]
    return [(a, 0.0, 0.0), (0.0, (dimer_lines - 1) * d + 2 * ch + VACUUM, 0.0)], atoms


SLABS = {"hBN_6_layers": hbn(6), "MgO_8_layers": rock_salt_001("Mg", "O", 4.21, 8), "LiF_8_layers": rock_salt_001("Li", "F", 4.03, 8)}
RIBBONS = {f"nanoribbon_{n}": armchair_nanoribbon(n) for n in (11, 13, 14)}  # 11 and 14: small band gap, 13: large
HF_KPOINTS = {
    "rihfxk": "        &RI\n          EPS_FILTER 1.0E-7\n          EPS_PGF_ORB 1.0E-6\n          RI_METRIC IDENTITY\n        &END RI\n",
    "reference": "        &SCREENING\n          EPS_SCHWARZ 1.0E-7\n        &END SCREENING\n",
}


def write(name, method, vectors, atoms, mesh):
    n1, n2 = mesh if method == "reference" else (1, 1)
    height = max(z for _, (_, _, z) in atoms) + VACUUM
    cell = "\n".join(f"      {v} {n * p[0]:.10f} {n * p[1]:.10f} 0.0" for v, n, p in zip("AB", (n1, n2), vectors))
    coord = "\n".join(f"      {e} {x + i * vectors[0][0] + j * vectors[1][0]:.10f} {y + i * vectors[0][1] + j * vectors[1][1]:.10f} {z:.10f}"
                      for i in range(n1) for j in range(n2) for e, (x, y, z) in atoms)
    kinds = "\n".join(f"    &KIND {e}\n      BASIS_SET admm-dzp-q{CHARGE[e]}\n      POTENTIAL GTH-PBE0-q{CHARGE[e]}\n    &END KIND" for e in sorted({a[0] for a in atoms}))
    kpoints = "" if method == "reference" else f"    &KPOINTS\n      GAMMA_CENTERED T\n      SCHEME MONKHORST-PACK {mesh[0]} {mesh[1]} 1\n    &END KPOINTS\n"
    ri_basis = "    AUTO_BASIS RI_HFX MEDIUM\n" if method == "rihfxk" else ""
    pairs = "      MIN_PAIR_LIST_RADIUS -1\n" if method == "reference" else ""
    (OUT / f"{name}_{method}.inp").write_text(f"""&GLOBAL
  PRINT_LEVEL MEDIUM
  PROJECT run
  RUN_TYPE ENERGY
&END GLOBAL
&FORCE_EVAL
  METHOD Quickstep
  &DFT
{ri_basis}    BASIS_SET_FILE_NAME BASIS_ADMM_UZH
    POTENTIAL_FILE_NAME POTENTIAL_UZH
    SORT_BASIS EXP
{kpoints}    &MGRID
      CUTOFF 500
      REL_CUTOFF 60
    &END MGRID
    &QS
      EPS_DEFAULT 1.0E-12
{pairs}    &END QS
    &SCF
      EPS_SCF 1.0E-7
      MAX_SCF 80
      SCF_GUESS ATOMIC
      &MIXING
        ALPHA 0.2
        BETA 0.5
        METHOD BROYDEN_MIXING
      &END MIXING
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
    &XC
      &HF
        FRACTION 0.25
        &INTERACTION_POTENTIAL
          OMEGA 0.11
          POTENTIAL_TYPE SHORTRANGE
        &END INTERACTION_POTENTIAL
{HF_KPOINTS[method]}      &END HF
      &XC_FUNCTIONAL
        &PBE
          SCALE_C 1.0
          SCALE_X 0.75
        &END PBE
      &END XC_FUNCTIONAL
    &END XC
  &END DFT
  &SUBSYS
    &CELL
{cell}
      C 0.0 0.0 {height:.10f}
    &END CELL
    &COORD
{coord}
    &END COORD
{kinds}
  &END SUBSYS
&END FORCE_EVAL
""")


for systems, mesh in ((SLABS, (3, 3)), (RIBBONS, (6, 1))):
    for name, (vectors, atoms) in systems.items():
        for method in HF_KPOINTS:
            write(name, method, vectors, atoms, mesh)
