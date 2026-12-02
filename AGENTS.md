# FEA Agent for Gmsh and CalculiX

Run the supplied steel cantilever workflow with the user's local Python environment.

- Build solver inputs with `python run_cantilever.py --mesh-only`.
- Solve all four meshes with `python run_cantilever.py`. For exactly three meshes, pass `--levels 2 4 6`. Supported refinement factors are 1, 2, 4 and 6.
- CalculiX must be on PATH as `ccx`. If it is installed elsewhere, pass the user-selected executable with `--ccx`. If the solver or dependencies are missing, report the exact missing prerequisite.
- Read `convergence.csv` in the output directory printed by the command. Report signed tip displacement in mm, finest result versus beam theory, the change between the two finest meshes if present, and whether clamp reactions balance. Link the plot and CSV. Report any failure in the current run.
- A mesh-only run yields input files. The checked-in plot and CSV record a previous solve. Keep them distinct from current output.
- The workflow covers a single linear-elastic cantilever with fixed dimensions, material and load. Changes beyond the supported mesh levels require a new model and engineering checks.
