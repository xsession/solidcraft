"""A scanner gantry to try an internal study with a turning rotor on: a closed housing with a
bore through it, a rotor disc carrying an X-ray tube, a detector arc and their electronics,
cooled by fans that draw room air in at the bottom and blow it out at the top.

The geometry is an original, simplified sketch built from boxes and cylinders, sized like a
whole-body scanner (a 2 m housing, a 0.74 m bore); it is not any product's design. Everything is
done with SolidCraft's command-line tool:

    python3 ct_gantry_example.py work/ [--rotate]

writes work/ct-gantry.sc with the bodies and a study of the air inside the housing ("Gantry
cooling"): heat on, steady temperatures of the settled flow, each body's material and heat,
the fans on the bottom vents, the top vents open to the room, and goals on the hottest parts.
--rotate also turns the rotor at 60 rpm as a ring between the bore and the housing (otherwise
set it in the app: the study's Rotating node). The air in the bore, which no vent reaches, is
left out of the study. Set SOLIDCRAFT_CLI to the command-line tool (default: on the PATH).
"""
import json
import os
import subprocess
import sys

CLI = os.environ.get("SOLIDCRAFT_CLI", "solidcraft-cli")

# The rotation axis runs along Y through x = z = 0; the gantry is 900 mm deep (Y 0 to 900).
DEPTH = 900.0
HOUSING = 2000.0  # outer width and height
WALL = 30.0
BORE = 370.0  # the patient opening's radius
BORE_WALL = 30.0
DISC = (480.0, 800.0)  # the rotor disc's inner and outer radius
DISC_Y = (250.0, 330.0)  # the disc's front and back faces
PARTS_Y = (330.0, 630.0)  # what is mounted on the disc's back face

# What the rotor carries, as boxes [x0, z0, x1, z1] on the disc's back face, with its
# conductivity (W/(m·K)) and the heat it gives off (W) while scanning.
ROTOR = {
    "Tube": ([-250, 520, 250, 760], 50.0, 2000.0),  # X-ray tube and its oil cooler
    "Detector": ([-380, -690, 380, -560], 150.0, 600.0),  # the detector arc, as a block
    "Generator": ([520, -200, 720, 200], 20.0, 500.0),  # high-voltage generator
    "DAS": ([-720, -200, -520, 200], 20.0, 300.0),  # data acquisition electronics
}
SLOTS_X = (-500.0, 0.0, 500.0)  # vent slots, 400 mm along X and 300 mm along Y
FAN_CURVE = [[0.0, 180.0], [0.3, 140.0], [0.6, 60.0], [0.75, 0.0]]  # m³/s, Pa: the fans together


def cli(design, commands, save, start=None):
    """Run commands with SolidCraft's command-line tool and save the design; their results."""
    script = os.path.abspath(os.path.join(os.path.dirname(save), ".gantry-script.json"))
    out = script + ".out"
    with open(script, "w") as f:
        json.dump({"commands": [{"command": c, "params": p} for c, p in commands]}, f)
    args = [CLI, "run", script, "--results", "--json-out", out, "--quiet", "--save", save]
    if start:
        args += ["--in", start]
    done = subprocess.run(args, capture_output=True, text=True)
    if done.returncode != 0:
        raise SystemExit(f"{CLI} failed: {done.stderr.strip()[-3000:]}")
    with open(out) as f:
        results = json.load(f)
    os.remove(script)
    os.remove(out)
    return results


def geometry():
    """The bodies: the housing with its bore and vents, the rotor disc and what it carries."""
    mid = DEPTH / 2
    steps = [
        ("solid.box", {"length": HOUSING, "width": DEPTH, "height": HOUSING, "center": [0, mid, 0], "body_name": "Housing"}),
        ("solid.box", {"length": HOUSING - 2 * WALL, "width": DEPTH - 2 * WALL, "height": HOUSING - 2 * WALL,
                       "center": [0, mid, 0], "operation": "cut", "targets": ["Housing"]}),
        # The bore: a tube through the housing, open at both ends.
        ("solid.cylinder", {"radius": BORE + BORE_WALL, "height": DEPTH, "base": [0, 0, 0], "axis": "Y",
                            "operation": "join", "targets": ["Housing"]}),
        ("solid.cylinder", {"radius": BORE, "height": DEPTH, "base": [0, 0, 0], "axis": "Y",
                            "operation": "cut", "targets": ["Housing"]}),
    ]
    for side in (-1, 1):  # vents: in at the bottom, out at the top
        for x in SLOTS_X:
            steps.append(("solid.box", {"length": 400, "width": 300, "height": 3 * WALL,
                                        "center": [x, mid, side * (HOUSING / 2 - WALL / 2)],
                                        "operation": "cut", "targets": ["Housing"]}))
    steps += [
        ("solid.cylinder", {"radius": DISC[1], "height": DISC_Y[1] - DISC_Y[0], "base": [0, DISC_Y[0], 0], "axis": "Y",
                            "operation": "new", "body_name": "Disc"}),
        ("solid.cylinder", {"radius": DISC[0], "height": DISC_Y[1] - DISC_Y[0], "base": [0, DISC_Y[0], 0], "axis": "Y",
                            "operation": "cut", "targets": ["Disc"]}),
    ]
    for name, ([x0, z0, x1, z1], _, _) in ROTOR.items():
        steps.append(("solid.box", {"length": x1 - x0, "width": PARTS_Y[1] - PARTS_Y[0], "height": z1 - z0,
                                    "center": [(x0 + x1) / 2, sum(PARTS_Y) / 2, (z0 + z1) / 2],
                                    "operation": "new", "body_name": name}))
    return steps


def study(rotate):
    """The study of the air inside the housing, its heat, fans, vents and goals."""
    face = lambda z: {"body": "Housing", "point": [900.0, DEPTH / 2, z]}  # beside the vents
    rest = [
        # 8 s is eight turns of the rotor, long past the fans' settling; a step of 16 ms (0.1 rad
        # of the rotor) instead of the automatic 1.8 ms makes that 500 steps. Without buoyancy
        # the temperatures are the steady ones of the settled flow: the fans drive the air here.
        ("multiphysics.model.set", {"close_thin_walls": True,
                                    "flow": {"kinematic_viscosity_m2_per_s": 1.5e-5, "density_kg_per_m3": 1.2,
                                             "end_time_s": 8.0, "time_step_s": 0.016}}),
        ("multiphysics.model.heat", {"enabled": True, "buoyancy": False, "inflow_temperature_k": 293.15}),
        ("multiphysics.model.material", {"bodies": ["Housing"], "conductivity_w_per_m_k": 0.3}),
        ("multiphysics.model.material", {"bodies": ["Disc"], "conductivity_w_per_m_k": 200.0}),
    ]
    for name, (_, k, power) in ROTOR.items():
        rest.append(("multiphysics.model.material", {"bodies": [name], "conductivity_w_per_m_k": k, "power_w": power,
                                                     "max_temperature_k": 273.15 + (40.0 if name == "Detector" else 70.0)}))
    rest += [
        # The outlet first: a fan blows against one.
        ("multiphysics.model.condition", {"name": "top_vents", "face": face(HOUSING / 2), "role": {"kind": "outlet", "pressure_m2_per_s2": 0.0}}),
        ("multiphysics.model.fan", {"face": face(-HOUSING / 2), "curve": FAN_CURVE, "name": "gantry_fans"}),
        ("multiphysics.model.goal", {"name": "fan_flow", "kind": "face_volume_flow", "face": face(-HOUSING / 2)}),
    ]
    for name in ROTOR:
        rest.append(("multiphysics.model.goal", {"name": f"{name.lower()}_max", "kind": "body_max_temperature", "body": name}))
    rest.append(("multiphysics.model.goal", {"name": "air_max", "kind": "global_max_fluid_temperature"}))
    if rotate:
        rest.append(("multiphysics.model.set", {"rotating": [{
            "name": "rotor", "bodies": ["Disc", *ROTOR], "axis": 1, "rpm": 60.0, "margin_cells": 1,
            "radii_mm": [BORE + BORE_WALL + 45.0, DISC[1] + 30.0]}]}))
    return rest


def main(argv):
    if not argv:
        raise SystemExit(__doc__)
    work = os.path.abspath(argv[0])
    os.makedirs(work, exist_ok=True)
    design = os.path.join(work, "ct-gantry.sc")
    cli(None, geometry(), design)
    made = cli(None, [("multiphysics.model.create", {"name": "Gantry cooling", "analysis": "internal"})], design, start=design)[0]
    sid = made["study"]["id"]
    print(f"bodies built; study {sid}")
    # Each command needs the study's revision as it is then: run them one at a time.
    for command, params in study("--rotate" in argv):
        revision = cli(None, [("multiphysics.study.list", {})], design, start=design)[0]["project"]["studies"]
        revision = next(s["revision"] for s in revision if s["id"] == sid)
        reply = cli(None, [(command, {"id": sid, "expected_revision": revision, **params})], design, start=design)[0]
        notes = [n for n in reply.get("notes", []) if n]
        print(f"{command}: done{'; ' + notes[0] if notes else ''}")
    status = cli(None, [("multiphysics.model.status", {"id": sid})], design, start=design)[0]
    print(json.dumps({k: status.get(k) for k in ("current", "cells", "cell_mm", "domain_mm")}))
    print(f"saved {design}")


if __name__ == "__main__":
    main(sys.argv[1:])
