# Usage: compare_w32_with_supercell.py <run.out of 32 H2O, 2x2x2 k-points> <run.out of the 2x2x2 supercell at Gamma>
import re, sys
def read(f):
    t = open(f, errors="replace").read()
    assert "PROGRAM ENDED" in t and "SCF run NOT converged" not in t, f"{f}: not finished or not converged"
    e = float(re.findall(r"ENERGY\| Total FORCE_EVAL.*?(-?\d+\.\d+)\s*$", t, re.M)[-1])
    x = float(re.findall(r"Hartree-Fock Exchange energy:\s+(-?\d+\.\d+)", t)[-1])
    F = [[float(v) for v in l.split()[2:5]] for l in re.findall(r"^ FORCES\|\s+\d+ .*$", t, re.M)]
    return e, x, F
def rms(v): return (sum(a*a for a in v)/len(v))**0.5
e1, x1, f1 = read(sys.argv[1])
e8, x8, f8 = read(sys.argv[2])
assert len(f1) == 96 and len(f8) == 768
H, HB = 27211.386, 51422.07   # meV per Ha, meV/Angstrom per Ha/bohr
ref = [[sum(f8[96*c+a][k] for c in range(8))/8 for k in range(3)] for a in range(96)]
spread = max(abs(f8[96*c+a][k]-ref[a][k]) for c in range(8) for a in range(96) for k in range(3))
d = [[f1[a][k]-ref[a][k] for k in range(3)] for a in range(96)]
print(f"total energy per cell    [Ha]  {e1:.6f}  supercell/8 {e8/8:.6f}  difference per H2O {(e1-e8/8)*H/32:.3f} meV")
print(f"exchange energy per cell [Ha]  {x1:.6f}  supercell/8 {x8/8:.6f}  difference per H2O {(x1-x8/8)*H/32:.3f} meV")
for name, r in (("O", range(32)), ("H", range(32, 96))):
    v, w = [d[a][k]*HB for a in r for k in range(3)], [ref[a][k]*HB for a in r for k in range(3)]
    print(f"forces on {name} [meV/A]: rms {rms(w):.0f}, rms difference {rms(v):.2f}, largest difference {max(map(abs, v)):.2f}")
print(f"largest spread of the 8 supercell copies {spread*HB:.3f} meV/A")
