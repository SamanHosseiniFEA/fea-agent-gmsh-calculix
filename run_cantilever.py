"""Generate and solve a 3D cantilever benchmark with Gmsh and CalculiX."""

import argparse
import csv
from datetime import datetime
import math
import os
import re
import shutil
import subprocess
from pathlib import Path
from tempfile import mkdtemp

LENGTH = 160.0  # mm
WIDTH = 16.0  # mm, along global Z
HEIGHT = 16.0  # mm, along global Y
YOUNG = 210_000.0  # N/mm^2
POISSON = 0.30
FORCE = -100.0  # N, along global Y
REFINEMENTS = (1, 2, 4, 6)

# CalculiX C3D20R local nodes in parent coordinates. The second block is
# the midside order of the bottom, top, and vertical edges, respectively.
CORNERS = (
    (-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
    (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1),
)
EDGES = (
    (0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6),
    (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7),
)
LOCAL_NODES = CORNERS + tuple(
    tuple((a + b) // 2 for a, b in zip(CORNERS[start], CORNERS[end]))
    for start, end in EDGES
)
FACES = ((1, 2, 6, 5, 9, 18, 13, 17), (0, 3, 7, 4, 11, 19, 15, 16),
         (0, 1, 5, 4, 8, 17, 12, 16), (3, 2, 6, 7, 10, 18, 14, 19),
         (0, 1, 2, 3, 8, 9, 10, 11), (4, 5, 6, 7, 12, 13, 14, 15))


def generate_mesh(folder, refinement):
    """Return mesh coordinates and CalculiX connectivity; write the native mesh."""
    import gmsh

    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 1)
        gmsh.model.add("cantilever")
        occ = gmsh.model.occ
        volume = occ.addBox(0, -HEIGHT / 2, -WIDTH / 2, LENGTH, HEIGHT, WIDTH)
        occ.synchronize()
        mesh = gmsh.model.mesh
        for _, curve in gmsh.model.getEntities(1):
            length = occ.getMass(1, curve)
            divisions = refinement * (10 if length > HEIGHT else 1)
            mesh.setTransfiniteCurve(curve, divisions + 1)
        for _, surface in gmsh.model.getEntities(2):
            mesh.setTransfiniteSurface(surface)
            mesh.setRecombine(2, surface)
            x, _, _ = occ.getCenterOfMass(2, surface)
            if abs(x) < 1e-8:
                gmsh.model.addPhysicalGroup(2, [surface], name="CLAMP")
            elif abs(x - LENGTH) < 1e-8:
                gmsh.model.addPhysicalGroup(2, [surface], name="TIP")
        mesh.setTransfiniteVolume(volume)
        gmsh.model.addPhysicalGroup(3, [volume], name="BEAM")
        mesh.generate(3)
        mesh.setOrder(2)

        element_type = mesh.getElementType("Hexahedron", 2, serendip=True)
        _, _, _, count, parent_xyz, _ = mesh.getElementProperties(element_type)
        gmsh_order = {
            tuple(round(v) for v in xyz): i
            for i, xyz in enumerate(zip(*(iter(parent_xyz),) * 3))
        }
        permutation = [gmsh_order[xyz] for xyz in LOCAL_NODES]
        element_ids, connectivity = mesh.getElementsByType(element_type, volume)
        if count != 20 or len(element_ids) != 10 * refinement**3:
            raise RuntimeError("Expected a structured 20-node hexahedral mesh.")
        elements = {
            int(element): tuple(int(connectivity[i * count + j]) for j in permutation)
            for i, element in enumerate(element_ids)
        }
        node_ids, xyz, _ = mesh.getNodes()
        nodes = dict(zip(map(int, node_ids), zip(*(iter(xyz),) * 3)))
        gmsh.write(str(folder / "cantilever.msh"))
        return nodes, elements
    finally:
        gmsh.finalize()


def on_plane(nodes, x):
    return {node for node, xyz in nodes.items() if abs(xyz[0] - x) < 1e-8}


def tip_weights(nodes, elements, refinement):
    """Integrate Q8 face shape functions for uniform traction on the tip."""
    tip = on_plane(nodes, LENGTH)
    weights = dict.fromkeys(sorted(tip), 0.0)
    face_count = 0
    for connectivity in elements.values():
        if tip.isdisjoint(connectivity):
            continue
        for local_face in FACES:
            face = [connectivity[i] for i in local_face]
            if not tip.issuperset(face):
                continue
            face_count += 1
            # Equal-area faces. Normalized Q8 integrals give negative
            # corner weights and positive midside weights.
            for node, weight in zip(face, [-1 / 12] * 4 + [1 / 3] * 4):
                weights[node] += weight / refinement**2
    if face_count != refinement**2 or abs(sum(weights.values()) - 1) > 1e-10:
        raise RuntimeError("Tip traction integration failed.")
    return weights


def write_deck(path, nodes, elements, clamp, weights):
    with path.open("w", encoding="ascii", newline="\n") as deck:
        def write(line):
            print(line, file=deck)

        write("*HEADING")
        write("3D rectangular cantilever, units: N, mm, MPa")
        write("*NODE")
        for node, xyz in sorted(nodes.items()):
            write(f"{node}, " + ", ".join(f"{value:.12g}" for value in xyz))
        write("*ELEMENT, TYPE=C3D20R, ELSET=BEAM")
        for element, connectivity in sorted(elements.items()):
            write(", ".join(map(str, (element, *connectivity[:15]))) + ",")
            write(", ".join(map(str, connectivity[15:])))
        for name, ids in (("CLAMP", sorted(clamp)), ("TIP", list(weights))):
            write(f"*NSET, NSET={name}")
            for i in range(0, len(ids), 12):
                write(", ".join(map(str, ids[i:i + 12])))
        write("*MATERIAL, NAME=STEEL")
        write("*ELASTIC")
        write(f"{YOUNG}, {POISSON}")
        write("*SOLID SECTION, ELSET=BEAM, MATERIAL=STEEL")
        write("*BOUNDARY")
        write("CLAMP, 1, 3")
        write("*STEP")
        write("*STATIC")
        write("*CLOAD")
        for node, weight in weights.items():
            write(f"{node}, 2, {FORCE * weight:.12g}")
        write("*NODE PRINT, NSET=TIP")
        write("U")
        write("*NODE PRINT, NSET=CLAMP")
        write("RF")
        write("*NODE FILE")
        write("U, RF")
        write("*EL FILE")
        write("S")
        write("*END STEP")


def read_node_table(path, quantity, nset, expected_ids):
    header = re.compile(rf"^\s*{quantity} .* for set {nset}\s+and time", re.I)
    row = re.compile(r"^\s*(\d+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$")
    data = {}
    with path.open(encoding="ascii", errors="replace") as report:
        for line in report:
            if header.search(line):
                data = {}
                for line in report:
                    match = row.fullmatch(line)
                    if match:
                        node, *xyz = match.groups()
                        data[int(node)] = tuple(float(v.replace("D", "E")) for v in xyz)
                    elif data:
                        break
    if set(data) != set(expected_ids):
        raise RuntimeError(f"Unexpected {quantity} table for {nset} in {path}")
    return data


def references():
    area = WIDTH * HEIGHT
    inertia = WIDTH * HEIGHT**3 / 12
    shear_modulus = YOUNG / (2 * (1 + POISSON))
    bending = FORCE * LENGTH**3 / (3 * YOUNG * inertia)
    return bending, bending + FORCE * LENGTH / ((5 / 6) * shear_modulus * area)


def analyze(folder, nodes, elements, clamp, weights, refinement):
    report = folder / "cantilever.dat"
    displacements = read_node_table(report, "displacements", "TIP", weights)
    reactions = read_node_table(report, "forces", "CLAMP", clamp)
    if not all(math.isfinite(value) for table in (displacements, reactions)
               for vector in table.values() for value in vector):
        raise RuntimeError("Non-finite displacement or reaction in solver table.")
    tip_uy = sum(weights[n] * displacements[n][1] for n in weights)
    reaction_y = sum(r[1] for r in reactions.values())
    reaction_mz = -sum(nodes[n][1] * reactions[n][0] for n in clamp)
    if abs(reaction_y + FORCE) > 0.001 or abs(reaction_mz + FORCE * LENGTH) > 0.1:
        raise RuntimeError("Clamp force or moment does not balance the tip load.")
    bending, shear_corrected = references()
    return {
        "mesh": f"{10 * refinement}x{refinement}x{refinement}",
        "elements": len(elements),
        "nodes": len(nodes),
        "tip_uy_mm": tip_uy,
        "reaction_y_n": reaction_y,
        "reaction_mz_n_mm": reaction_mz,
        "euler_bernoulli_mm": bending,
        "bending_plus_shear_mm": shear_corrected,
        "error_vs_euler_pct": 100 * abs((tip_uy - bending) / bending),
        "error_vs_bending_plus_shear_pct": 100 * abs((tip_uy - shear_corrected) / shear_corrected),
    }


def plot_results(rows, path):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    bending, shear_corrected = references()
    counts = [r["elements"] for r in rows]
    fig, ax = plt.subplots(figsize=(8, 4.8), layout="constrained")
    ax.semilogx(counts, [-r["tip_uy_mm"] for r in rows], "o-", color="#175a86",
                linewidth=2, label="CalculiX (C3D20R)")
    ax.axhline(-bending, color="#626973", linestyle="--", label="Euler–Bernoulli")
    ax.axhline(-shear_corrected, color="#ad5325", linestyle=":", linewidth=2,
               label="Bending + shear")
    ax.set(xticks=counts, xticklabels=[str(n) for n in counts],
           xlabel="Hexahedral elements (log scale)", ylabel="Tip displacement magnitude (mm)",
           title="3D cantilever mesh convergence")
    ax.grid(axis="y", alpha=0.25)
    ax.legend(loc="best")
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ccx", default="ccx", help="CalculiX executable name or absolute path.")
    parser.add_argument("--output", type=Path, default=Path("build"), help="Parent directory for new runs.")
    parser.add_argument("--levels", type=int, nargs="+", choices=REFINEMENTS,
                        default=REFINEMENTS, help="Mesh refinement factors (default: all four).")
    parser.add_argument("--mesh-only", action="store_true", help="Write meshes and decks without solving.")
    args = parser.parse_args()
    ccx = None if args.mesh_only else shutil.which(args.ccx)
    if not args.mesh_only and ccx is None:
        parser.error("CalculiX was not found. Add ccx to PATH or pass --ccx.")
    levels = sorted(set(args.levels))
    if len(levels) != len(args.levels):
        parser.error("Each mesh level must be listed only once.")
    output_parent = args.output.resolve()
    output_parent.mkdir(parents=True, exist_ok=True)
    run = Path(mkdtemp(prefix=datetime.now().strftime("cantilever-%Y%m%d-"), dir=output_parent))
    print(f"Run directory: {run}", flush=True)
    env = os.environ.copy()
    env.setdefault("OMP_NUM_THREADS", "1")
    rows = []
    for refinement in levels:
        folder = run / f"{10 * refinement:02d}x{refinement}x{refinement}"
        folder.mkdir()
        nodes, elements = generate_mesh(folder, refinement)
        clamp = on_plane(nodes, 0.0)
        weights = tip_weights(nodes, elements, refinement)
        write_deck(folder / "cantilever.inp", nodes, elements, clamp, weights)
        if ccx is None:
            print(f"Wrote {folder}")
            continue
        log = folder / "solver.log"
        with log.open("w", encoding="ascii") as output:
            result = subprocess.run([str(Path(ccx).resolve()), "-i", "cantilever"], cwd=folder,
                                    stdout=output, stderr=subprocess.STDOUT, env=env, check=False)
        completed = "Job finished" in log.read_text(encoding="ascii", errors="replace")
        if result.returncode or not completed or not (folder / "cantilever.frd").is_file():
            raise RuntimeError(f"CalculiX failed. See {log}")
        row = analyze(folder, nodes, elements, clamp, weights, refinement)
        rows.append(row)
        print(f'{row["mesh"]}: {row["elements"]} elements, UY = {row["tip_uy_mm"]:.8f} mm')
    if rows:
        with (run / "convergence.csv").open("w", newline="", encoding="ascii") as file:
            writer = csv.DictWriter(file, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)
        plot_results(rows, run / "convergence.png")
        print("Clamp force and moment checks passed for all solved meshes.")


if __name__ == "__main__":
    main()
