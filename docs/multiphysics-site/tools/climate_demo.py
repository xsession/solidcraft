"""Build the climate tutorial's study in the SolidCraft window and leave captions for a screen
recording of it.

Start SolidCraft with a control port and the solver companion, maximise it, start a screen
recording, then run this script:

    SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-solve solidcraft --control 7979 &
    python3 climate_demo.py /path/to/universal-weather-node captions.srt

Each setting is changed by its command, with SolidCraft's agent cursor gliding to the command's
button and naming it; the Analysis tree and the ribbon are clicked to open the panels, which then
show each value as it is set. It writes the captions (SRT, from the script's start) and the clicks
(`captions-clicks.json`), which `make_demo_video.py` burns into the recording.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from control import Control  # noqa: E402

PANEL = (1000, 430)  # a point over the property panel, for scrolling it (screen points)
WINDOW = (1280, 690)  # the maximised window in screen points (1920 x 1036 pixels at 1.5)


def unstick(app, escape=False):
    """Before trying a click again: move the pointer away and let the window settle."""
    if escape:
        app.call("ui.key", {"key": "Escape"})
    app.call("ui.move", {"x": 640, "y": 420})
    time.sleep(1.2)


class Demo:
    def __init__(self, app, captions):
        self.app = app
        self.captions = captions
        self.start = time.time()
        self.lines = []
        self.clicks = []

    def say(self, text, hold=2.5):
        """A caption from now until the next one; pause so it can be read."""
        now = time.time() - self.start
        if self.lines:
            self.lines[-1][1] = now
        self.lines.append([now, None, text])
        print(f"{now:7.1f}s  {text}", flush=True)
        self.write()
        time.sleep(hold)

    def write(self):
        def stamp(t):
            ms = int(round(t * 1000))
            return f"{ms // 3600000:02d}:{ms // 60000 % 60:02d}:{ms // 1000 % 60:02d},{ms % 1000:03d}"

        with open(self.captions, "w") as f:
            for n, (a, b, text) in enumerate(self.lines, 1):
                end = b if b is not None else time.time() - self.start + 3
                f.write(f"{n}\n{stamp(a)} --> {stamp(end)}\n{text}\n\n")

    def mark(self, name):
        """Log a click (seconds from the start, screen points) for the recording's highlights."""
        at = self.app.handles(name).get(name)
        if at:
            self.clicks.append([round(time.time() - self.start, 2), at[0], at[1]])
            with open(os.path.splitext(self.captions)[0] + "-clicks.json", "w") as f:
                json.dump(self.clicks, f)

    def visible(self, name):
        """Whether a control is drawn inside the window, not scrolled out of its panel."""
        at = self.app.handles(name).get(name)
        return at is not None and 0 <= at[0] <= WINDOW[0] and 0 <= at[1] <= (WINDOW[1] - 65 if name.startswith("multiphysics:model") else WINDOW[1])

    def find(self, name):
        """Bring a panel control into view: scroll the panel down, then back up, until it shows."""
        for direction in [-1] * 15 + [1] * 30:
            if self.visible(name):
                return
            if not name.startswith("multiphysics:model"):
                time.sleep(0.3)
                continue
            self.app.call("ui.scroll", {"x": PANEL[0], "y": PANEL[1], "delta": 120 * direction})
            time.sleep(0.3)
        print(f"  ({name} not in view; going on)", flush=True)

    def click(self, name, expect=None, **kw):
        """Click a control; with `expect`, until that control shows (a click can be lost while the
        cursor is still gliding)."""
        for attempt, pause in enumerate([0.3, 0.3, 1.0]):
            if attempt:
                unstick(self.app, escape=attempt == 2)
            self.find(name)
            self.mark(name)
            self.app.click(name, pause=pause, **kw)
            time.sleep(0.8)
            if expect is None:
                return
            for _ in range(15):
                if self.visible(expect):
                    return
                time.sleep(0.3)
        print(f"  (clicking {name} did not show {expect}; going on)", flush=True)

    def menu(self, opener, item, expect):
        """Open a menu and pick an item, until `expect` shows (the item's effect)."""
        for attempt in range(5):
            if attempt:
                unstick(self.app, escape=True)
            self.mark(opener)
            self.app.click(opener, pause=0.3)
            for _ in range(10):
                time.sleep(0.3)
                if self.visible(item):
                    self.mark(item)
                    self.app.click(item, pause=0.3)
                    for _ in range(10):
                        time.sleep(0.3)
                        if self.visible(expect):
                            time.sleep(0.8)
                            return
                    break
        raise RuntimeError(f"{item} in its menu never showed {expect}")

    def type(self, name, text):
        self.find(name)
        self.app.type_into(name, text)
        time.sleep(0.4)

    def run(self, command, params):
        result = self.app.run(command, params)
        time.sleep(0.8)
        return result

    def pick(self, bodies):
        self.run("select.set", {"items": [{"type": "body", "name": b} for b in bodies]})


def main(source, captions):
    app = Control()
    d = Demo(app, captions)
    # The agent cursor shows where each command's button is and names the command.
    app.call("ui.agent_cursor", {"show": True, "speed": 1.5, "follow_camera": False})
    board = os.path.join(source, "pcb", "v2.0", "universal-weather-node.kicad_pcb")
    case = os.path.join(source, "3dprint", "v20-v4", "universal-weather-node-v2.0-v4-assembly.step")

    d.say("A weather station in a dusty shed: what does a year of weather do to it?", 4)
    d.say("1. Open the KiCad board. Copper and silkscreen stay out: no flow grid holds a 35 µm trace.")
    opened = d.run("doc.open", {"path": board, "copper": "none", "silkscreen": False})
    app.call("ui.view", {"view": "iso"})
    time.sleep(2)
    d.say("2. Insert the 3D-printed case. Its STEP assembly also holds blocks for the radio module, jacks and terminals.")
    inserted = d.run("file.insert_step", {"path": case})
    app.call("ui.view", {"view": "fit"})
    time.sleep(2)
    d.say("3. Put the board on the case's standoffs: 8.4 mm up, its corner where the case expects it.")
    for occurrence, move in [(opened["occurrence"], [-50, 50, 8.4]), (inserted["occurrence"], [50, -50, -8.4])]:
        d.run("occurrence.ground", {"occurrence": occurrence, "grounded": False})
        d.run("occurrence.move", {"occurrence": occurrence, "space": "world", "translate": move})
    app.call("ui.view", {"view": "fit"})
    d.say("4. Name the parts by designator: U1 is the radio module, J3 to J18 the connectors.")
    names = {"COMPOUND": "Case", "COMPOUND (2)": "Lid", "COMPOUND (3)": "Button", "COMPOUND (4)": "PCB envelope",
             "COMPOUND (5)": "U1", "COMPOUND (6)": "J6", "COMPOUND (7)": "J4", "COMPOUND (8)": "J3", "COMPOUND (9)": "J12",
             "COMPOUND (10)": "J13", "COMPOUND (11)": "J11", "COMPOUND (12)": "J10", "COMPOUND (13)": "J9",
             "COMPOUND (14)": "J7", "COMPOUND (15)": "J5", "COMPOUND (16)": "J17", "COMPOUND (17)": "J14", "COMPOUND (18)": "J18",
             "universal-weather-node": "PCB"}
    for n, (a, b) in enumerate(names.items()):
        # The first few with the cursor, the rest at once.
        app.call("engine.execute", {"command": "body.rename", "params": {"body": a, "name": b}, "animate": n < 3})
    d.say("5. A plain 100 × 100 × 1.6 mm block stands in for the board's 600 holes and pads in the flow grid.")
    d.run("solid.box", {"length": 100, "width": 100, "height": 1.6, "corner": [-50, 50, 8.4], "operation": "new", "body_name": "Board"})

    d.say("6. Switch to the Multiphysics workspace.")
    # The workspace button's menu; marked in the recording, switched through the control channel.
    d.mark("ribbon:workspace")
    app.call("ui.workspace", {"workspace": "multiphysics"})
    time.sleep(1.5)
    connectors = ["J3", "J4", "J5", "J6", "J7", "J9", "J10", "J11", "J12", "J13", "J14", "J17", "J18"]
    d.say("7. A study of the model: the air around the case and inside it, 8 mm on every side, 30 s of air.")
    created = d.run("multiphysics.model.create", {
        "name": "Weather node climate", "analysis": "external", "margin_mm": 8,
        "bodies": ["Case", "Lid", "Button", "Board", "U1"] + connectors,
        "flow": {"kinematic_viscosity_m2_per_s": 1.5e-5, "density_kg_per_m3": 1.2, "end_time_s": 30, "converge_tolerance": 1e-3}})
    sid = created["study"]["id"]
    time.sleep(1.5)

    def edit(command, params):
        revision = next(s["revision"] for s in app.run("multiphysics.study.list", {})["project"]["studies"] if s["id"] == sid)
        return d.run(command, dict(params, id=sid, expected_revision=revision))

    d.say("8. Solid materials: heat transfer on, with natural convection: warm air rises.")
    d.click("multiphysics:tree:tree_solid_materials", expect="multiphysics:model_heat")
    edit("multiphysics.model.heat", {"enabled": True, "buoyancy": True})
    time.sleep(1.5)
    for bodies, k, power, text in [
        (["Case", "Lid", "Button"], 0.2, 0.0, "The printed case: PETG, 0.2 W/(m·K)."),
        (["Board"], 3.0, 0.08, "The board: FR-4 with copper planes, 3 W/(m·K), 0.08 W for the regulator and the rest."),
        (["U1"], 5.0, 0.42, "U1, the ESP32-S3 radio module with Wi-Fi on: 0.42 W."),
        (connectors, 0.25, 0.0, "The connectors: plastic, 0.25 W/(m·K)."),
    ]:
        d.say(text, 1.5)
        edit("multiphysics.model.material", {"bodies": bodies, "conductivity_w_per_m_k": k, "power_w": power})

    d.say("9. The case's 1.4 to 2.6 mm walls are thinner than a 3.6 mm cell: close thin walls, so only real openings stay open.")
    edit("multiphysics.model.set", {"close_thin_walls": True})
    d.say("10. Settings, the study's environment: a 0.1 m/s breeze through the shed, open above, a floor below.")
    app.call("ui.key", {"key": "Escape"})
    d.click("multiphysics:general", expect="multiphysics:model_breeze")
    edit("multiphysics.model.surroundings", {"breeze_m_per_s": 0.1, "breeze_from": "-x", "floor": True})
    d.say("11. Dust: 0.5 mg/m³ of farm dust, 1 to 20 µm, counted where it comes into the case: a box inside its walls.")
    edit("multiphysics.model.dust", {"concentration_mg_per_m3": 0.5,
                                     "entry": {"kind": "box", "low_mm": [-50.5, 21, 1], "high_mm": [50.5, 152, 38]}})
    d.say("12. The year: four seasons, each a night, morning, afternoon and evening.")
    edit("multiphysics.model.climate", {"seasons": [
        {"name": "winter", "low_c": -4, "high_c": 3, "dew_point_c": -5, "dust_mg_per_m3": 0.1},
        {"name": "spring", "low_c": 4, "high_c": 16, "dew_point_c": 3, "dust_mg_per_m3": 0.4},
        {"name": "summer", "low_c": 14, "high_c": 30, "dew_point_c": 13, "dust_mg_per_m3": 0.8},
        {"name": "autumn", "low_c": 6, "high_c": 16, "dew_point_c": 7, "dust_mg_per_m3": 0.5}]})
    time.sleep(1.5)
    d.say("16 conditions, from a −4 °C winter night to a 30 °C summer afternoon, with their hours, breeze and dust.", 4)
    d.say("13. Make one study per condition.")
    d.run("multiphysics.model.climate_studies", {"id": sid})
    time.sleep(2)
    studies = app.run("multiphysics.study.list", {})["project"]["studies"]
    afternoon = next(s for s in studies if s["name"].endswith("summer afternoon"))

    d.say("14. Open the summer afternoon's study, and run it. In the app a run is kept short; the year's runs go outside it.")
    if os.environ.get("DEMO_STOP_BEFORE_RUN"):
        d.write()
        return
    d.click(f"multiphysics:study:{afternoon['id']}")
    d.say("For a quick look here: the coarsest grid and 1 s of air. The year's settled runs are made with climate_year.py.")
    d.run("multiphysics.model.set", {"id": afternoon["id"], "expected_revision": afternoon["revision"], "mesh_level": 1,
                                     "flow": {"kinematic_viscosity_m2_per_s": 1.5e-5, "density_kg_per_m3": 1.2, "end_time_s": 1.0,
                                              "converge_tolerance": 1e-3}})
    d.run("multiphysics.model.build", {"id": afternoon["id"]})
    d.run("multiphysics.run.start", {"id": afternoon["id"]})
    for _ in range(3600):
        jobs = app.call("engine.execute", {"command": "multiphysics.run.status", "params": {}})
        mine = [j for j in jobs.get("jobs", []) if j.get("study_id") == afternoon["id"]]
        if mine and mine[-1]["state"] not in ("running", "cancelling"):
            break
        time.sleep(5)
    d.say(f"The run: {mine[-1]['state'] if mine else 'unknown'}.", 3)
    d.say("15. Year summary: dust per part, and the hours each part's dust spends humid.")
    d.click(f"multiphysics:study:{sid}")
    app.call("ui.key", {"key": "Escape"})
    d.click("multiphysics:general", expect="multiphysics:model_climate_summary")
    d.click("multiphysics:model_climate_summary")
    time.sleep(3)
    d.say("Done. The tutorial 'Climate, humidity and dust' explains each step and what the results mean.", 4)
    d.write()


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    main(sys.argv[1], sys.argv[2])
