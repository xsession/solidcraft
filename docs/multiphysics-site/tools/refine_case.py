"""Split every cell of an exported collocated_flow3d case into factor³ cells, for a run of the
solver companion on its own beyond the app's 32 768 cells.

    python3 refine_case.py case.json fine.json [factor] [--steps-per-cell]

The bodies are surfaces in metres and keep their shape; what is given in cell indices (porous
blocks, rotating regions, internal fans, grid obstacles) is scaled by the factor. A case with
explicit `mesh.coordinates` (a local mesh) is refused. With --steps-per-cell the time step is
divided by the factor and the steps multiplied, keeping the end time and each step's travel in
cells; without it the step and the steps stay.
"""
import json
import sys

INDEXED = ("porous_blocks", "rotating_regions", "internal_fans", "obstacles")


def refine(case, factor, steps_per_cell):
    mesh = case["mesh"]
    if mesh.get("coordinates"):
        raise SystemExit("the case has a local mesh (mesh.coordinates); refine it in the app instead")
    mesh["dimensions"] = [n * factor for n in mesh["dimensions"]]
    for key in INDEXED:
        for item in case.get(key) or []:
            for end in ("min", "max"):
                if end in item:
                    item[end] = [i * factor for i in item[end]]
    if steps_per_cell:
        case["config"]["dt"] /= factor
        out = case["output"]
        out["steps"] *= factor
        out["output_interval"] = min(out.get("output_interval", out["steps"]) * factor, out["steps"])
    return case


def main(argv):
    if len(argv) < 2:
        raise SystemExit(__doc__)
    factor = int(argv[2]) if len(argv) > 2 and argv[2].isdigit() else 2
    if not 2 <= factor <= 4:
        raise SystemExit("the factor is 2 to 4")
    case = json.load(open(argv[0]))
    case = refine(case, factor, "--steps-per-cell" in argv)
    with open(argv[1], "w") as f:
        json.dump(case, f)
    n = case["mesh"]["dimensions"]
    print(f"{argv[1]}: {n[0]} × {n[1]} × {n[2]} = {n[0] * n[1] * n[2]} cells, dt {case['config']['dt']:.4g} s, {case['output']['steps']} steps")


if __name__ == "__main__":
    main(sys.argv[1:])
