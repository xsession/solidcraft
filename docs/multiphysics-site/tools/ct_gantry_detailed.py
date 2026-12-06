"""The scanner gantry of ct_gantry_example.py with many more parts: the detector as twelve
modules along an arc, the data acquisition as three boards, the generator as a high-voltage tank
and an inverter, a collimator, a counterweight, a power distribution unit and the rotor's control
board on the disc; a drive motor, a power supply and the gantry's controller in the housing's
still corners. An original sketch of boxes, like the simpler gantry, not any product's design.

    python3 ct_gantry_detailed.py work/ [--rotate]

writes work/ct-gantry-detailed.sc with the bodies and the study "Gantry cooling, detailed" (heat,
materials, the porous oil cooler, the fans, the vents and goals; --rotate adds the rotor ring).
At the app's 32 768 cells the grid's 51 mm cells are coarser than the thinnest parts (40 mm
boards); refine_case.py splits the exported case's cells for a run of the solver on its own.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_gantry_example as gantry  # noqa: E402

Y0, Y1 = gantry.PARTS_Y
# What the rotor carries: name -> ([x0, z0, x1, z1] mm, conductivity W/(m·K), heat W).
ROTOR = {
    "Tube": ([-250, 520, 250, 760], 50.0, 300.0),  # the tube's casing; its oil cooler is porous
    "Collimator": ([-100, 440, 100, 510], 100.0, 0.0),  # between the tube and the bore
    "HV tank": ([520, -50, 720, 200], 15.0, 300.0),  # the generator's oil-filled high-voltage tank
    "Inverter": ([540, -200, 700, -70], 20.0, 200.0),  # the generator's inverter
    "Counterweight": ([-700, 380, -550, 520], 50.0, 0.0),  # steel, balancing the tube
    "PDU": ([550, 380, 700, 500], 20.0, 80.0),  # power distribution on the rotor
    "Rotor control": ([560, 250, 700, 290], 20.0, 40.0),  # the rotor's control board
}
for i, x in enumerate((-720, -645, -570)):  # data acquisition: three boards, 35 mm apart
    ROTOR[f"DAS {i + 1}"] = ([x, -200, x + 40, 200], 20.0, 100.0)
MODULES = 12  # detector modules on an arc 640 mm from the axis, from 140° to 40° below it
for i in range(MODULES):
    angle = math.radians(-140.0 + 100.0 * (i + 0.5) / MODULES)
    cx, cz = 640.0 * math.cos(angle), 640.0 * math.sin(angle)
    ROTOR[f"Module {i + 1:02d}"] = ([cx - 40, cz - 30, cx + 40, cz + 30], 150.0, 560.0 / MODULES)
# Still parts, in the housing's corners outside the turning ring.
STILL = {
    "Drive motor": ([650, -900, 900, -700], 30.0, 400.0),
    "Power supply": ([-900, -900, -650, -700], 20.0, 250.0),
    "Gantry control": ([-900, 700, -700, 740], 20.0, 40.0),
}


def geometry():
    """The simple gantry's housing, bore, vents, disc, tube and cooler, and the parts above."""
    base = gantry.geometry()
    # Housing, bore and vents (10 steps), the disc (2), the tube (1), then the cooler's halves.
    steps = base[:12] + [base[12]] + base[16:]
    for name, ([x0, z0, x1, z1], _, _) in {**ROTOR, **STILL}.items():
        if name == "Tube":
            continue
        steps.append(("solid.box", {"length": x1 - x0, "width": Y1 - Y0, "height": z1 - z0,
                                    "center": [(x0 + x1) / 2, (Y0 + Y1) / 2, (z0 + z1) / 2],
                                    "operation": "new", "body_name": name}))
    return steps


def study(rotate):
    face = lambda z: {"body": "Housing", "point": [900.0, gantry.DEPTH / 2, z]}
    rest = [
        ("multiphysics.model.set", {"close_thin_walls": True,
                                    "flow": {"kinematic_viscosity_m2_per_s": 1.5e-5, "density_kg_per_m3": 1.2,
                                             "end_time_s": 8.0, "time_step_s": 0.016}}),
        ("multiphysics.model.heat", {"enabled": True, "buoyancy": False, "inflow_temperature_k": 293.15}),
        ("multiphysics.model.material", {"bodies": ["Housing"], "conductivity_w_per_m_k": 0.3}),
        ("multiphysics.model.material", {"bodies": ["Disc"], "conductivity_w_per_m_k": 200.0}),
    ]
    for name, (_, k, power) in {**ROTOR, **STILL}.items():
        material = {"bodies": [name], "conductivity_w_per_m_k": k, "power_w": power}
        if power > 0:
            material["max_temperature_k"] = 273.15 + (40.0 if name.startswith("Module") else 70.0)
        rest.append(("multiphysics.model.material", material))
    rest.append(("multiphysics.model.set", {"porous": [
        {"body": name, "viscous_resistance_per_m2": round(gantry.COOLER_D), "inertial_resistance_per_m": gantry.COOLER_C,
         "power_w": gantry.COOLER["power"]} for name in gantry.COOLERS]}))
    rest += [
        ("multiphysics.model.condition", {"name": "top_vents", "face": face(gantry.HOUSING / 2), "role": {"kind": "outlet", "pressure_m2_per_s2": 0.0}}),
        ("multiphysics.model.fan", {"face": face(-gantry.HOUSING / 2), "curve": gantry.FAN_CURVE, "name": "gantry_fans"}),
        ("multiphysics.model.goal", {"name": "fan_flow", "kind": "face_volume_flow", "face": face(-gantry.HOUSING / 2)}),
    ]
    for name in ["Tube", "HV tank", "Inverter", "DAS 1", "Module 01", "Module 06", "Module 12", "Drive motor", "Power supply"]:
        goal = "".join(c if c.isalnum() else "_" for c in name.lower())
        rest.append(("multiphysics.model.goal", {"name": f"{goal}_max", "kind": "body_max_temperature", "body": name}))
    rest.append(("multiphysics.model.goal", {"name": "air_max", "kind": "global_max_fluid_temperature"}))
    if rotate:
        rest.append(("multiphysics.model.set", {"rotating": [{
            "name": "rotor", "bodies": ["Disc", *ROTOR], "axis": 1, "rpm": 60.0, "margin_cells": 1,
            "radii_mm": list(gantry.RING)}]}))
    return rest


def main(argv):
    if not argv:
        raise SystemExit(__doc__)
    work = os.path.abspath(argv[0])
    os.makedirs(work, exist_ok=True)
    design = os.path.join(work, "ct-gantry-detailed.sc")
    gantry.cli(None, geometry(), design)
    made = gantry.cli(None, [("multiphysics.model.create", {"name": "Gantry cooling, detailed", "analysis": "internal"})],
                      design, start=design)[0]
    sid = made["study"]["id"]
    print(f"{len(geometry())} steps of bodies; study {sid}")
    for command, params in study("--rotate" in argv):
        revision = gantry.cli(None, [("multiphysics.study.list", {})], design, start=design)[0]["project"]["studies"]
        revision = next(s["revision"] for s in revision if s["id"] == sid)
        reply = gantry.cli(None, [(command, {"id": sid, "expected_revision": revision, **params})], design, start=design)[0]
        notes = [n for n in reply.get("notes", []) if n]
        print(f"{command}: done{'; ' + notes[-1] if notes else ''}")
    print(f"saved {design}")


if __name__ == "__main__":
    main(sys.argv[1:])
