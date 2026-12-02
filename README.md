# FEA Agent for Gmsh and CalculiX

Run a 3D cantilever mesh study from your terminal or ask Codex or Claude Code to run it and explain the results. Gmsh builds the mesh, CalculiX solves the model, and Python checks clamp reactions and compares tip displacement with beam theory.

**Need FEA automation for your own models?** [Explore the FEA Agent at Engineering Downloads](https://engineeringdownloads.com/product/fea-agent/).

![CalculiX cantilever mesh convergence against beam theory](examples/convergence.png)

## Run locally

Install Python 3.10 or later and [CalculiX CrunchiX](https://www.dhondt.de/). Open a terminal in this repository and run the following commands.

```sh
python -m pip install -r requirements.txt
python run_cantilever.py
```

The Python workflow needs no AI account or API key. The solver must be available as `ccx` on PATH. If your installation uses a different name or location, pass its executable path.

```powershell
python run_cantilever.py --ccx "C:\path\to\ccx.exe"
```

Use `--levels 2 4 6` for three meshes or `--mesh-only` to generate the Gmsh meshes and CalculiX decks without installing CalculiX. Each run creates a new folder under `build/`.

## Run from chat

Open the repository folder in **Codex** or start **Claude Code** from that folder. Sign in to your chosen assistant as usual, then ask:

> Run the cantilever at three mesh levels. Report the finest tip displacement, how much it changed from the previous mesh, and whether the clamp reactions balance. Show me the CSV and plot.

The repository instructions tell the assistant which commands to run and what to read. Python and CalculiX run in the assistant's execution environment. A cloud session needs its own Python dependencies and CalculiX installation. The same terminal command works without an assistant, and the repository needs no separate API key or MCP server.

## Model and outputs

The model is a 160 × 16 × 16 mm cantilever under a 100 N downward tip load, with linear-elastic steel and structured C3D20R elements. The default run covers four meshes, from 10 to 2,160 elements. It writes:

- A Gmsh mesh (`.msh`) and CalculiX input deck (`.inp`) for each level.
- A solver log and CalculiX results (`.dat`, `.frd`) for each completed solve.
- A convergence CSV and PNG comparing area-averaged tip displacement with Euler–Bernoulli and shear-corrected beam calculations.

In the [example run](examples/convergence.csv), the 2,160-element mesh gave **−0.11909 mm**, a change of **0.044%** from the previous mesh. All four runs passed the clamp force and moment checks. The checks cover global deflection and equilibrium. Local stresses at the clamp require a separate assessment.
