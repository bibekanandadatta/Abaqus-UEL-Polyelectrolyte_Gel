# Single-element tangent verification

`test_pegel_suite.for` is a separate standalone driver. It does not run
Abaqus or solve a global FE boundary-value problem. It evaluates the UEL
at prescribed nodal states and compares its analytical element tangent
with central differences of its residual. The original `test_pegel.for`
is retained.

## Compile and run

From `dev` in an Intel oneAPI command prompt with MKL enabled, run

```powershell
ifort /Qmkl /I..\src -o pegel_suite test_pegel_suite.for
.\pegel_suite
```

The driver includes `../src/uel_pegel.for` and uses the local
`ABA_PARAM.INC`. Compile the suite on its own.

## The 45 checks

| Element | UEL JTYPE | Volume integration points | F-bar |
|---|---:|---:|---:|
| TET4 | 1 | 1 | 0 |
| HEX8 | 2 | 8 | 0 |
| TRI3-PE | 5 | 3 | 0 |
| TRI3-AX | 3 | 3 | 0 |
| QUAD4-PE | 6 | 4 | 0 |
| QUAD4-AX | 4 | 4 | 0 |
| HEX8-Fbar | 2 | 8 | 1 |
| QUAD4-PE-Fbar | 6 | 4 | 1 |
| QUAD4-AX-Fbar | 4 | 4 | 1 |

Each element is checked with five prescribed nodal states (called BCs in
the output):

1. `reference_uniform`: zero displacement, uniform initial potentials.
2. `homogeneous_expansion`: 4% expansion in every modeled coordinate;
   axisymmetric radial expansion also produces hoop expansion. Plane
   strain retains its out-of-plane constraint.
3. `deviatoric_shear`: homogeneous volume-preserving stretch plus shear.
   Axisymmetry uses a radial stretch of 1.04, an axial stretch of
   1/1.04^2, and axial displacement varying with radius. Cartesian
   elements use stretches of 1.04 and 1/1.04 in the first two coordinates.
4. `deformed_solvent_gradient`: nonuniform nodal deformation and a
   solvent-potential gradient; ion potentials remain uniform.
5. `deformed_all_gradients`: the fourth state plus distinct gradients
   for the two ion potentials.

The exact nodal formulas are in `run_case`. The bilinear deformation
terms activate spatial variation of deformation in QUAD4 and HEX8.
Linear simplices naturally represent affine deformation only. All
axisymmetric patches span radii L to 2L to avoid an axis singularity when
individual radial DOFs are perturbed. These checks do not cover axis
regularity conditions.

The side length L is 1e-3 m, and the backward-Euler increment is 60 s.
The test uses phi0=0.31 and two ions. No distributed loads are applied,
so the comparison covers the internal residual and tangent only.

Every call uses KSTEP=1, KINC=1, the same reference previous state, and
DU=U_trial-U_previous. The internal variables are re-solved by the UEL
for every perturbation. The driver allocates a one-element postprocessing
buffer separately for each case, so changing integration sizes cannot
reuse an incorrectly sized buffer.

## Perturbation and error definitions

All 45 cases use the same two perturbation factors.

```
etaU = 1.0e-8_wp
etaP = 1.0e-5_wp
h_j = etaU * max(abs(U_j), one)  # displacement DOF
h_j = etaP * max(abs(U_j), one)  # potential DOF
K_FD(:,j) = -(RHS(U+h_j e_j)-RHS(U-h_j e_j))/(2*h_j)
```

The minus sign follows the Abaqus RHS convention. The CSV records etaP
in `eta` and etaU in `displacement_eta`. Save existing outputs before
rerunning, because filenames are reused.

For the whole matrix and each field block, the relative error is always

```
E = ||K_analytical - K_FD||_F / ||K_analytical||_F
```

The four field groups are displacement `u`, solvent potential `mu`, and
ion potentials `omega1`, `omega2`, giving 16 blocks. A zero analytical
block has an undefined relative error, printed as NaN; inspect its
`difference_norm` instead. Such blocks are counted and excluded from
maxima of relative errors. Very small nonzero blocks can have large
relative errors, so retain the accompanying norms for interpretation.
No arbitrary pass/fail tolerance is imposed.

## Output and reporting

- `pegel_suite_cases.csv`: 45 rows, with whole-matrix relative and
  absolute errors, maximum absolute entry error, maximum relative block
  error, four grouped block-error maxima, and evaluation status.
- `pegel_suite_blocks.csv`: 16 rows per successfully evaluated case,
  containing analytical, finite-difference and difference norms and the
  relative error for every field block. This gives 720 rows if all 45
  cases are evaluated.
- `pegel_suite_elements.csv`: nine rows, summarizing maxima across the
  five states for each element formulation. Failed cases are counted;
  maxima use successfully evaluated cases only.
- `pegel_suite.log`: messages from the existing UEL.
- Set `dumpEntries=.true.` only if needed for debugging. This additionally
  writes every analytical and finite-difference tangent entry to
  `pegel_suite_entries.csv`.

The grouped maxima are E_uu, max(E_uq), max(E_qu), and max(E_qq), where
q denotes the three potential fields. These are maxima of separate
relative block errors, not norms mixing different physical units.

Inspect the block errors alongside the whole-matrix error. A large
mechanical block can mask discrepancies in smaller coupling blocks.
The F-bar formulation uses approximate coupling tangents.

The status `evaluated` indicates that the UEL returned finite values and
admissible states without requesting a cutback. Assess tangent agreement
using the reported errors. Failed evaluations record the phase and
column with NaN error metrics. The driver flushes output after each
case and stops if the UEL calls `XIT`.
