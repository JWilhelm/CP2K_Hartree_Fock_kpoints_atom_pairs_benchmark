# 32 H2O, RI-RS exchange on a Gamma-centred 2x2x2 mesh, and its reference: 2x2x2 supercell at Gamma, four-centre exchange.
# Same short-range operator erfc(0.11 r)/r in both, energies and forces.
import re
s = open("inputs/kp2_w32_converged.inp").read()
s = s.replace("RUN_TYPE ENERGY", "RUN_TYPE ENERGY_FORCE").replace("EPS_SCF 1.0E-5", "EPS_SCF 1.0E-7").replace("MAX_SCF 40", "MAX_SCF 80")
s = re.sub(r"    &STRESS_TENSOR\n    &END STRESS_TENSOR\n", "", s)
s = s.replace("POTENTIAL_TYPE COULOMB", "POTENTIAL_TYPE SHORTRANGE\n          OMEGA 0.11")
s = s.replace("SCHEME MONKHORST-PACK 2 2 2", "GAMMA_CENTERED T\n      SCHEME MONKHORST-PACK 2 2 2")
open("inputs/w32_sr_rirs_222.inp", "w").write(s)
def cut(t, name, new):
    i = re.search(rf"^ *&{name}\n", t, re.M).start()
    j = re.search(rf"^ *&END {name}\n", t, re.M).end()
    return t[:i] + new + t[j:]
r = cut(s, "KPOINTS", "")
r = cut(r, "SCF", """    &SCF
      EPS_SCF 1.0E-6
      MAX_SCF 25
      SCF_GUESS ATOMIC
      &OT
        MINIMIZER DIIS
        PRECONDITIONER FULL_SINGLE_INVERSE
      &END OT
      &OUTER_SCF
        EPS_SCF 1.0E-6
        MAX_SCF 10
      &END OUTER_SCF
      &PRINT
        &RESTART OFF
        &END RESTART
      &END PRINT
    &END SCF
""")
r = cut(r, "RI_RS", """        &SCREENING
          EPS_SCHWARZ 1.0E-8
          EPS_SCHWARZ_FORCES 1.0E-7
        &END SCREENING
        &MEMORY
          MAX_MEMORY 5000
        &END MEMORY
""")
L = 9.8528
r = r.replace("ABC 9.8528 9.8528 9.8528", f"ABC {2*L} {2*L} {2*L}")
i, j = r.index("&COORD\n") + 7, r.index("    &END COORD")
at = [l.split() for l in r[i:j].splitlines() if l.strip()]
assert len(at) == 96
r = r[:i] + "".join(f"      {a[0]} {float(a[1])+L*x:.10f} {float(a[2])+L*y:.10f} {float(a[3])+L*z:.10f}\n"
    for x in (0, 1) for y in (0, 1) for z in (0, 1) for a in at) + r[j:]
# all atom pairs in the Kohn-Sham matrix: without this the reference itself would leave out the exchange of far pairs
r = r.replace("    &QS\n", "    &QS\n      MIN_PAIR_LIST_RADIUS -1.0\n")
open("inputs/w256_sr_fourcentre_gamma.inp", "w").write(r)
