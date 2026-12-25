"""Prints the table of all test cases from outputs/ (run in the main folder of the repository)."""
import re
from pathlib import Path

HARTREE_IN_MEV = 27211.386
MOF = "MOF-5 (106 atoms), {}, TZV2P-MOLOPT-PBE0-GTH, `3x3x3`"
CASES = [  # description, section, output without the fix, output with the fix
    (MOF.format("HSE06"), "RI_RS", "MOF-5/HSE06_none_without_fix", "MOF-5/HSE06_none"),
    (MOF.format("PBE0"), "RI_RS", "MOF-5/PBE0_none_without_fix", "MOF-5/PBE0_none"),
    ("32 H₂O, short-range exchange, `2x2x2`", "RI_RS", *["{}/w32_sr_rirs_222"] * 2),
    ("32 H₂O, Coulomb exchange, 3 SCF steps, forces and stress, `2x2x2`", "RI_RS", *["{}/kp2_w32_analytic"] * 2),
    ("chain of 12 H atoms, `3x3x3`", "RI_RS", *["{}/chain_rirs_333"] * 2),
    ("chain of 12 H atoms, ADIIS, `3x3x3`", "RI_RS", *["{}/chain_rirs_333_adiis"] * 2),
    ("chain of 12 H atoms (regtest 13), `3x3x3`", "RI_RS", *["{}/13_RIRS_HF_H_chain_distant_atoms"] * 2),
    ("chain of 12 H atoms (regtest 14, ADIIS), `3x3x3`", "RI_RS", *["{}/14_RIRS_HF_H_chain_distant_atoms_ADIIS"] * 2),
    ("2 He atoms, 12 Å cell", "RI_RS", *["{}/he2_12_angstrom"] * 2),
    ("chain of 12 H atoms, `3x3x3`", "RI", *["{}/chain_rihfxk_333_spd"] * 2),
    ("32 H₂O, short-range exchange, `2x2x2`", "RI", *["{}/w32_sr_rihfxk_222"] * 2),
    ("graphene nanoribbon, 11 dimer lines", "RI", *["{}/nanoribbon_11_rihfxk"] * 2),
    ("graphene nanoribbon, 13 dimer lines", "RI", *["{}/nanoribbon_13_rihfxk"] * 2),
    ("graphene nanoribbon, 14 dimer lines", "RI", *["{}/nanoribbon_14_rihfxk"] * 2),
    ("32 H₂O, PBE, `2x2x2`", "none", *["{}/w32_pbe_222_run_1"] * 2),
    ("256 H₂O, PBE, `2x2x2`", "none", *["{}/w256_pbe_222_run_1"] * 2),
]


def result(path):
    text = Path("outputs", path + ".out").read_text(errors="replace")
    energies = re.findall(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*$", text, re.M)
    steps = re.findall(r"^ +(\d+) \S+/(?:Diag|\S+)\. ", text, re.M)
    if "PROGRAM ENDED" in text and energies:
        return f"{float(energies[-1]):.6f}"
    return f"stops in SCF step {int(steps[-1]) + 1 if steps else 1}"


print("| system | `HF%` section | total energy without the fix (Ha) | total energy with the fix (Ha) |\n|---|---|---|---|")
for description, section, without, with_fix in CASES:
    print(f"| {description} | {section} | {result(without.format('without_fix'))} | {result(with_fix.format('with_fix'))} |")
