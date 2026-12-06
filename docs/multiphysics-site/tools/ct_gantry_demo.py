"""Build the scanner gantry of tutorial 8 from nothing in the SolidCraft window, run it still and
turning at 60 rpm, and leave captions for a screen recording of it.

Start SolidCraft with a control port and the solver companion, maximise it, start a screen
recording, then run this script:

    SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-solve solidcraft --control 7979 &
    python3 ct_gantry_demo.py captions.srt

The bodies are built by their commands, with SolidCraft's agent cursor gliding to each command's
button; the study's panels are opened by clicking, and the cooler and the rotor are set up in
their panels as a person would. It writes the captions (SRT, from the script's start), the clicks
(`captions-clicks.json`) and the stretches spent waiting for a run (`captions-waits.json`), which
`make_demo_video.py` speeds up. Each run takes some ten minutes on one core.

    python3 ct_gantry_demo.py --ending mp-study-2 ending.srt

records the end again (the turning run's cut and results) in an app a full take has left with
both runs, as a second take for `make_demo_video.py`.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import climate_demo  # noqa: E402
from climate_demo import Demo  # noqa: E402
from control import Control  # noqa: E402
import ct_gantry_example as gantry  # noqa: E402

# Pixels per screen point: SolidCraft started with WINIT_X11_SCALE_FACTOR=1 draws one point a
# pixel. Menus, the tree and the ribbon keep their size in points; the window grows with fewer
# pixels a point, so the points below that sit beside its right edge follow its width.
SCALE = float(os.environ.get("DEMO_SCALE", "1"))
WINDOW = climate_demo.WINDOW = (1920 / SCALE, 1036 / SCALE)  # the maximised window (1920 x 1036 pixels)
PANEL = climate_demo.PANEL = (WINDOW[0] - 280, 430)  # a point over the property panel, for scrolling it
INSERT_X = 203  # the Insert menu's opener
PANEL_MENU = (230, 350)  # a point over the Insert menu's list, for scrolling it
MENU_BOTTOM = 430  # the lowest item of a long menu's list that is clear of its bottom edge
PLOT = ((290 + WINDOW[0]) / 2, 460)  # a point over the cut plot page's plot, once scrolled to it
TREE = (150, 450)  # a point over the analysis tree, for scrolling it
TREE_TOP = 187  # the analysis tree's first row


class Gantry(Demo):
    def __init__(self, app, captions):
        super().__init__(app, captions)
        self.waits = []

    def wait_run(self, sid, label):
        """Start a run and wait for it, logging the wait for the video to speed up."""
        if os.environ.get("DEMO_QUICK"):
            # A rehearsal: 0.1 s of air instead of 8.
            study = next(s for s in self.app.run("multiphysics.study.list", {})["project"]["studies"] if s["id"] == sid)
            flow = self.app.run("multiphysics.model.status", {"id": sid})["link"]["flow"]
            self.run("multiphysics.model.set", {"id": sid, "expected_revision": study["revision"], "flow": dict(flow, end_time_s=0.1)})
            self.run("multiphysics.model.build", {"id": sid})
        start = time.time() - self.start
        self.run("multiphysics.run.start", {"id": sid})
        state = "unknown"
        for _ in range(1800):
            jobs = self.app.call("engine.execute", {"command": "multiphysics.run.status", "params": {}})
            mine = [j for j in jobs.get("jobs", []) if j.get("study_id") == sid]
            if mine and mine[-1]["state"] not in ("queued", "running", "cancelling"):
                state = mine[-1]["state"]
                break
            time.sleep(5)
        end = time.time() - self.start
        self.waits.append([round(start + 6, 1), round(end - 2, 1), label])
        with open(os.path.splitext(self.captions)[0] + "-waits.json", "w") as f:
            json.dump(self.waits, f)
        return state

    def say(self, text, hold=2.5):
        """A caption; first put off a recovery dialog (designs autosaved by earlier runs), which
        takes the window's clicks while it is open."""
        if self.app.call("ui.recover", {}).get("dialog"):
            self.app.call("ui.recover", {"action": "later"})
        return super().say(text, hold)

    def results(self):
        """Keep the finished run and show its results: the goals' final values."""
        self.click("multiphysics:load_results")
        time.sleep(4)

    def show_view(self, sid, view, index=0):
        """Save a result view and apply it from the Parts panel, which sets the cut plot; then
        scroll the cut plot page down to the plot and fit the model in it. `index`: its place in
        the study's saved views (the first saved is 0)."""
        self.run("multiphysics.view.save", {"id": sid, "view": view})
        # The Parts panel takes a moment to fill after its row is picked, and a click on its views
        # before then is lost: wait for the button, and pick it again until the cut plot shows.
        for _ in range(3):
            self.tree("multiphysics:tree:tree_parts")
            time.sleep(2)
            self.click(f"multiphysics:view_apply:{index}")
            time.sleep(2)
            if self.app.handles("multiphysics:range_mode:locked"):
                break
            print("  (the saved view did not open its cut plot; again)", flush=True)
        self.app.call("ui.move", {"x": PLOT[0], "y": PLOT[1]})
        for _ in range(6):
            self.app.call("ui.scroll", {"x": PLOT[0], "y": PLOT[1], "delta": -120})
            time.sleep(0.3)
        self.app.call("ui.view", {"view": "fit"})
        time.sleep(1)
        self.app.call("ui.move", {"x": PLOT[0] + 1, "y": PLOT[1]})

    def find(self, name):
        """Bring a panel control into view, the saved views' buttons too: scroll the panel down,
        then back up, until it shows."""
        if not name.startswith("multiphysics:view_"):
            return super().find(name)
        for direction in [-1] * 15 + [1] * 30:
            if self.visible(name) and self.app.handles(name)[name][1] <= WINDOW[1] - 65:
                return
            self.app.call("ui.scroll", {"x": PANEL[0], "y": PANEL[1], "delta": 120 * direction})
            time.sleep(0.3)
        print(f"  ({name} not in view; going on)", flush=True)

    def part(self, name, ctrl=False):
        """Pick a part in the analysis tree, scrolling the tree until it is in view."""
        self.tree(f"multiphysics:tree_part:{name}", ctrl)

    def tree(self, handle, ctrl=False):
        """Click a row of the analysis tree, scrolling the tree until it is in view."""
        for _ in range(20):
            at = self.app.handles(handle).get(handle)
            if at is None or TREE_TOP < at[1] < WINDOW[1] - 60:
                break
            self.app.call("ui.move", {"x": TREE[0], "y": TREE[1]})
            time.sleep(0.2)
            self.app.call("ui.scroll", {"x": TREE[0], "y": TREE[1], "delta": -60 if at[1] > TREE[1] else 60})
            time.sleep(0.4)
        self.mark(handle)
        self.app.click(handle, pause=0.3, ctrl=ctrl)
        time.sleep(0.5)

    def menu_item(self, item, expect, opener="multiphysics:menu:insert"):
        """Open a long menu, scroll its list until `item` lies inside it (the list keeps its
        scroll, and an item above its top edge sits under the menu bar), click it, and wait for
        `expect`."""
        at_opener = self.app.handles(opener).get(opener, (203, 47))
        top = at_opener[1] + 30
        # A point over the open list, below its opener.
        over = (at_opener[0] + PANEL_MENU[0] - INSERT_X, PANEL_MENU[1])
        for attempt in range(4):
            self.app.click(opener, pause=0.3)
            time.sleep(0.8)
            for _ in range(20):
                self.app.call("ui.move", {"x": over[0], "y": over[1]})
                time.sleep(0.2)
                at = {h["name"]: h["y"] for h in self.app.call("ui.handles", {"prefix": item})}.get(item)
                if at is None:
                    break
                if top <= at <= MENU_BOTTOM:
                    self.mark(item)
                    self.app.click(item, pause=0.3)
                    for _ in range(10):
                        time.sleep(0.4)
                        if self.visible(expect):
                            time.sleep(0.8)
                            return
                    break
                self.app.call("ui.scroll", {"x": over[0], "y": over[1], "delta": 60 if at < top else -60})
                time.sleep(0.3)
            self.app.call("ui.key", {"key": "Escape"})
            time.sleep(0.5)
        raise RuntimeError(f"{item} in its menu never showed {expect}")


# The saved view both runs are shown in: a cut along the axis through the tube, the housing ghosted.
VIEW = {"name": "Temperature through the parts", "ghosted": ["Housing"], "colour_by": "none",
        "plot": {"field": "temperature_c", "axis": 1, "anchor": "part", "part": "Tube", "vectors": True},
        "range": "locked", "locked_range": [20, 150]}


def main(captions):
    app = Control()
    d = Gantry(app, captions)
    app.call("ui.agent_cursor", {"show": True, "speed": 1.5, "follow_camera": False})

    def build(steps, animated=2):
        for n, (command, params) in enumerate(steps):
            app.call("engine.execute", {"command": command, "params": params, "animate": n < animated})
        app.call("ui.view", {"view": "iso"})
        app.call("ui.view", {"view": "fit"})
        time.sleep(1.2)

    steps = gantry.geometry()
    d.say("A CT scanner's gantry, from nothing: build it, cool it, and see what turning it at 60 rpm does.", 4)
    d.say("Part 1, the bodies. They are an original sketch of boxes and cylinders, sized like a whole-body scanner.", 3)
    d.say("1. The housing: a 2 m box, 900 mm deep, with 30 mm walls.")
    build(steps[0:2])
    d.say("2. The bore through it: a tube with a 740 mm opening, open at both ends.")
    build(steps[2:4])
    d.say("3. Vents: three 400 × 300 mm slots at the bottom, where the fans draw room air in, and three at the top.")
    build(steps[4:10], animated=1)
    d.say("Hide the housing to build inside it.", 1.5)
    app.run("browser.visibility", {"items": ["Housing"], "visible": False})
    d.say("4. The rotor's disc around the bore, 480 to 800 mm from its axis.")
    build(steps[10:12])
    d.say("5. What the disc carries: the X-ray tube at the top, the detector across from it, the generator and the DAS.")
    build(steps[12:16])
    d.say("6. The tube's oil cooler, in two halves beside it: a base plate and twelve 2 mm fins each, 25 mm apart.", 3)
    build(steps[16:], animated=3)
    app.run("browser.visibility", {"items": ["Housing"], "visible": True})
    app.call("ui.view", {"view": "iso"})

    d.say("Part 2, the study. Switch to the Multiphysics workspace.")
    d.mark("ribbon:workspace")
    app.call("ui.workspace", {"workspace": "multiphysics"})
    time.sleep(1.5)
    d.say("7. A study of the model, internal: the air inside the housing. Its box is the domain; its sides are walls.")
    created = d.run("multiphysics.model.create", {"name": "Gantry cooling", "analysis": "internal"})
    sid = created["study"]["id"]
    time.sleep(1.5)

    def edit(command, params, study=None):
        study = study or sid
        revision = next(s["revision"] for s in app.run("multiphysics.study.list", {})["project"]["studies"] if s["id"] == study)
        return d.run(command, dict(params, id=study, expected_revision=revision))

    multi = [(c, p) for c, p in gantry.study(False)]
    d.say("8. The grid has 32 768 cells, 51 mm each: close thin walls, so the 30 mm housing does not leak.")
    edit(*multi[0])
    d.say("Eight seconds of air, eight turns of the rotor, in 16 ms steps: 0.1 rad of the rotor a step.", 2)
    d.say("9. Heat on, buoyancy off: the fans drive the air, and the temperatures are those of the settled flow.")
    d.click("multiphysics:tree:tree_solid_materials", expect="multiphysics:model_heat")
    edit(*multi[1])
    materials = [m for m in multi if m[0] == "multiphysics.model.material"]
    d.say("10. Each part's material and heat: the tube's casing 300 W, the detector 600 W, the generator 500 W, the DAS 300 W.", 2)
    for command, params in materials:
        edit(command, params)
    d.say("11. The cooler. Its fins are far finer than a cell: the study takes each half whole, as a porous heat exchanger.", 3)
    d.menu_item("multiphysics:menu:insert:porous", "multiphysics:model_porous_make")
    d.say("Pick a half, give the resistance of the channels between its fins, and the heat it gives the air: 850 W.", 2)
    for n, half in enumerate(gantry.COOLERS):
        d.part(half)
        if n == 0:
            d.type("multiphysics:model_porous_d", str(round(gantry.COOLER_D)))
            d.type("multiphysics:model_porous_c", str(gantry.COOLER_C))
            d.type("multiphysics:model_porous_power", str(gantry.COOLER["power"]))
        d.click("multiphysics:model_porous_make")
        time.sleep(1.5)
    d.say("D = 12/(φ·g²) for laminar flow between plates a gap g apart, φ of the box open; C, about one dynamic pressure over its depth.", 4)
    d.say("12. The top vents open to the room, fans on the bottom ones: 180 Pa at no flow, 0.75 m³/s against none.")
    rest = [m for m in multi if m[0] in ("multiphysics.model.condition", "multiphysics.model.fan", "multiphysics.model.goal")]
    for command, params in rest:
        if command == "multiphysics.model.goal" and params["name"] == "tube_max":
            d.say("13. Goals: the fans' flow, each part's hottest point and the hottest air.", 1.5)
        edit(command, params)
    d.say("14. Build the grid. The bore's air, which no vent reaches, is filled and left out.")
    d.run("multiphysics.model.build", {"id": sid})
    time.sleep(2)

    d.say("Part 3, standing still. Run it: 500 steps of some 18 000 cells of air, ten minutes on one core.", 3)
    state = d.wait_run(sid, "still")
    d.say(f"The run: {state}. Results: the goals' final values. The fans give 0.74 m³/s. The flow, the tube and the generator have settled; the detector, the DAS and the hottest air still change by up to 1 %.", 4)
    d.results()
    time.sleep(2)
    view = VIEW
    d.say("15. A cut through the parts, 300 mm deep, along the axis: the temperature, with the air's direction.")
    d.show_view(sid, view)
    time.sleep(1.5)
    d.say("The fans' air rises from the bottom vents to the top ones. The cooler warms it to some 43 °C; the tube's casing reaches 128 °C.", 5)

    d.say("Part 4, turning. Clone the study, and give the clone a rotor.")
    clone = d.run("multiphysics.study.clone", {"id": sid, "name": "Gantry cooling at 60 rpm"})
    cid = clone["study"]["id"]
    d.tree(f"multiphysics:study:{cid}")
    d.say("16. Insert → Rotating regions.")
    d.menu_item("multiphysics:menu:insert:rotating", "multiphysics:model_rotating_add")
    d.say("17. Pick the parts that turn: the disc, the tube, the detector, the generator and the DAS. The cooler turns with its ring.", 2)
    for n, part in enumerate(["Disc", *gantry.ROTOR]):
        d.part(part, ctrl=n > 0)
    d.say("18. Name it, 60 rpm about Y, and a ring 445 to 830 mm: the bore's wall and the housing stay still.")
    d.type("multiphysics:model_rotating_name", "rotor")
    d.type("multiphysics:model_rotating_rpm", "60")
    d.click("multiphysics:model_rotating_axis:1")
    d.type("multiphysics:model_rotating_inner", str(round(gantry.RING[0])))
    d.type("multiphysics:model_rotating_outer", "830")
    d.click("multiphysics:model_rotating_add")
    time.sleep(1.5)
    d.run("multiphysics.model.build", {"id": cid})
    d.say("Run it: the same ten minutes.", 2)
    state = d.wait_run(cid, "60 rpm")
    d.say(f"The run: {state}.", 2)
    d.results()
    ending(d, cid, view)


def ending(d, cid, view):
    """The turning run's cut and results: the end of the take, which can be recorded again on its
    own once a full take has left the app with both runs (`ct_gantry_demo.py --ending`)."""
    d.say("19. The same cut, turning. The ring's air turns with the rotor, slower than it, and sweeps every side of each part.", 3)
    d.show_view(cid, view)
    time.sleep(3)
    d.say("The cooler moves through that air: 2.2 m/s through its leading half instead of 0.4, and the air leaving it is cooler.", 5)
    d.say("20. Back to the turning run's results: every part runs 11 to 21 K cooler than standing still, the fans give 1 % less flow.")
    d.results()
    time.sleep(3)
    d.say("Tutorial 8, 'A turning rotor', explains each step, checks the time step and says what the numbers do and do not show.", 5)
    d.write()


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--ending":
        demo = Gantry(Control(), sys.argv[3])
        demo.app.call("ui.agent_cursor", {"show": True, "speed": 1.5, "follow_camera": False})
        demo.results()
        ending(demo, sys.argv[2], VIEW)
    elif len(sys.argv) == 2:
        main(sys.argv[1])
    else:
        raise SystemExit(__doc__)
