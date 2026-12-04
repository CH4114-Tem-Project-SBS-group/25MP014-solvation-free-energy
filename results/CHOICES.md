# Appropriate choices taken (no external confirmation sought)

Goal: complete project to best verified analytical result; full CPU; honest non-fabrication.

1. **Scope:** converged **Stage-A (ReaxFF)** analytical results; **Stage-B classical TI** runnable scaffold; **no** trustworthy free energy unless truly converged + validated.
2. **Force field:** combined **C+Si+O+H ReaxFF** (`ffield.reax`); **UNVALIDATED** for silica–water/ethanol; **no** scientific-validity claim; no sourced combined classical FF.
3. **λ-scaling:** ReaxFF alchemical scaling **not** cleanly supported; Stage-B scaffold **unvalidated**; no production TI emitted.
4. **Git:** staged only; no invented identity; no push; repo view-only.
5. **Compute:** `mpirun -np 10`; **no GPU** in this LAMMPS build; full power = CPU.
6. **Convergence:** longer runs + block-averaging; `converged=false` unless shown.

Result: verified pipeline + labeled outputs; scientific completeness bounded by unvalidated FF + convergence + unimplemented TI.
