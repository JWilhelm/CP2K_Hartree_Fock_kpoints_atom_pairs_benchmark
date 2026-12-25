# Hartree-Fock with k-points: density matrix elements of atom pairs without overlap

Test cases for a CP2K pull request. With k-points and Hartree-Fock exchange, the density matrix has elements for atom pairs without overlapping basis functions. In cells so large that some atom pairs have no overlap in any periodic image, the SCF lost these elements after its first step: the temporary density matrices of the density mixing and of ADIIS were created only for atom pairs with overlap. The patch `density_matrix_elements_without_overlap.patch` creates both with the list of atom pairs of the stored density matrix.

## All test cases

`scripts/make_table.py` writes this table from `outputs/`. "stops" means that the run ended before the energy was printed: with a failed `CPASSERT` in the RI_RS cases, inside the tensor library or killed because of too little memory in the RI cases.

| system | `HF%` section | total energy without the fix (Ha) | total energy with the fix (Ha) |
|---|---|---|---|
| MOF-5 (106 atoms), HSE06, TZV2P-MOLOPT-PBE0-GTH, `3x3x3` | RI_RS | stops in SCF step 2 | -1193.678335 |
| MOF-5 (106 atoms), PBE0, TZV2P-MOLOPT-PBE0-GTH, `3x3x3` | RI_RS | stops in SCF step 2 | -1193.743034 |
| 32 H₂O, short-range exchange, `2x2x2` | RI_RS | stops in SCF step 2 | -546.098094 |
| 32 H₂O, Coulomb exchange, 3 SCF steps, forces and stress, `2x2x2` | RI_RS | stops in SCF step 2 | -549.793680 |
| chain of 12 H atoms, `3x3x3` | RI_RS | stops in SCF step 2 | -4.924266 |
| chain of 12 H atoms, ADIIS, `3x3x3` | RI_RS | stops in SCF step 2 | -4.924266 |
| chain of 12 H atoms (regtest 13), `3x3x3` | RI_RS | stops in SCF step 2 | -4.924308 |
| chain of 12 H atoms (regtest 14, ADIIS), `3x3x3` | RI_RS | stops in SCF step 2 | -4.924308 |
| 2 He atoms, 12 Å cell | RI_RS | stops in SCF step 2 | -6.240450 |
| chain of 12 H atoms, `3x3x3` | RI | -4.931685 | -4.932465 |
| 32 H₂O, short-range exchange, `2x2x2` | RI | stops in SCF step 1 | stops in SCF step 1 |
| graphene nanoribbon, 11 dimer lines | RI | stops in SCF step 1 | stops in SCF step 1 |
| graphene nanoribbon, 13 dimer lines | RI | stops in SCF step 1 | stops in SCF step 1 |
| graphene nanoribbon, 14 dimer lines | RI | stops in SCF step 1 | stops in SCF step 1 |
| 32 H₂O, PBE, `2x2x2` | none | -550.196966 | -550.196966 |
| 256 H₂O, PBE, `2x2x2` | none | -4214.445026 | -4214.445026 |

- **`HF%RI_RS`**: without the fix 9 of 9 cases stop, with the fix 9 of 9 run.
- **`HF%RI`**: the chain of H atoms runs with both versions, but the energy differs by 0.78 mHa: without the fix the exchange of the distant atom pairs is missing. No real material could be calculated: 32 H₂O and the three graphene nanoribbons stop in the first SCF step with both versions, inside the tensor library or because the memory of the node (512 GB) was full (`*_one_thread`), so they say nothing about the fix. Slabs of hBN (6 layers), MgO and LiF (8 layers) were started as well (inputs `*_layers_rihfxk.inp`) and gave no result, because they were stopped for the same reason.
- **PBE**: the energies agree to the last printed digits that are not rounding noise (1E-12 Ha). 256 H₂O, 3 SCF steps (not converged, for time and memory only), two runs each with 64 processes: 246 and 258 s, 725 and 724 MiB per process without the fix; 249 and 247 s, 727 and 718 MiB with the fix.
- The run `kp2_w32_analytic` is limited to 3 SCF steps and is not converged: it only shows that SCF, forces and stress run.

## Accuracy with the fix

- **Water**: 32 H₂O with `2x2x2` k-points and `HF%RI_RS` against 256 H₂O (`2x2x2` supercell) at the Γ point with four-centre integrals, which do not use this density matrix:

```
total energy per cell    [Ha]  -546.098094  supercell/8 -546.099081  difference per H2O 0.840 meV
exchange energy per cell [Ha]  -27.831661  supercell/8 -27.832273  difference per H2O 0.520 meV
forces on O [meV/A]: rms 755, rms difference 5.79, largest difference 16.91
forces on H [meV/A]: rms 530, rms difference 4.37, largest difference 12.36
largest spread of the 8 supercell copies 0.064 meV/A
```

- **MOF-5**: band gap along the band path (`*.bs`) of 4.550 eV with HSE06 and 5.311 eV with PBE0. HSE06 with ADMM (basis set admm-tzp), which also ran without the fix, gives 4.550 eV.
- **Chain of H atoms**: `outputs/reference/chain_fourcentre_supercell.out`, `3x3x3` supercell at the Γ point with four-centre integrals: -133.049422 / 27 = -4.927756 Ha per cell.

## How the runs were made

- Water, chain of H atoms with `HF%RI_RS`, He and PBE: CP2K master of 25 December 2026 (commit f9da830) without and with the patch. The four-centre reference of 256 H₂O was made with a build of 24 December that contains the patch and further pull requests; its Γ-point calculation does not use the changed list.
- Chain of H atoms with `HF%RI`: builds of 24 December 2026, without and with the same patch, both converged in 22 SCF steps.
- MOF-5: CP2K of 24 December 2026 (master with further open pull requests) without and with the same patch, 24 MPI processes with 8 threads on one node.
- `inputs/`: all inputs; `scripts/make_slab_inputs.py` writes the slabs and nanoribbons, `make_w32_reference.py` the supercell of water, `compare_w32_with_supercell.py` the comparison above.
- The names `*_run_1` and `*_run_2` are two runs of the same input for the timing.
