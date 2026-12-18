"""The tours of "From nothing to results" (tutorial 9): four studies built from an empty design in
a running SolidCraft, each written as pictures and sentences for `make_tour_video.py`.

    SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-solve solidcraft --control 7979 &
    python3 zero_to_hero.py OUT_FOLDER [duct] [disc] [ring] [anode]
    python3 make_tour_video.py OUT_FOLDER/anode anode.mp4 --gif anode.gif

Settings are made by their commands, panels are opened by clicking, and every run is a real one.
`WINDOW` is the window's size in points (default 1280,690: small, so the panels read well in a
video); `PORT` is the control port. Clicks reach only a window in front: on a desktop that does not keep
it there, `BEFORE_CLICK` names a command that raises it, run before each click.
"""
import json
import os
import subprocess
import sys
import time

from control import Control
from tour import Tour

PORT = int(os.environ.get("PORT", "7979"))
WIDTH, HEIGHT = (float(v) for v in os.environ.get("WINDOW", "1280,690").split(","))
PANEL = (WIDTH - 190.0, HEIGHT * 0.6)  # a point over the property panel, for scrolling it
TREE = (160.0, HEIGHT * 0.6)  # a point over the analysis tree, for scrolling it
HERE = os.path.dirname(os.path.abspath(__file__))


class Study:
    """A study in the running app: its id, its revision, its runs."""

    def __init__(self, app, reply):
        self.app, self.id = app, reply["study"]["id"]

    def rev(self):
        studies = self.app.run("multiphysics.study.list")["project"]["studies"]
        return next(s for s in studies if s["id"] == self.id)["revision"]

    def edit(self, command, **params):
        return self.app.run(command, dict(params, id=self.id, expected_revision=self.rev()))

    def solve(self, limit=1800):
        job = self.app.run("multiphysics.run.start", {"id": self.id})
        job_id = job.get("id") or job["job"]["id"]
        end = time.time() + limit
        while True:
            status = self.app.run("multiphysics.run.status")
            mine = status if "state" in status else next(j for j in status["jobs"] if j["id"] == job_id)
            if mine["state"] not in ("running", "cancelling", "queued"):
                break
            if time.time() > end:
                raise SystemExit(f"the run of {self.id} took too long")
            time.sleep(0.5)
        if mine["state"] != "succeeded":
            raise SystemExit(f"run {mine['state']}: {json.dumps(mine)[:600]}")
        self.app.run("multiphysics.run.keep", {"job_id": job_id})


def start(app, folder, name, title):
    app.call("ui.home", {"open": False})
    # A "Recover unsaved design?" prompt of an earlier session would cover the window: later.
    app.call("ui.recover", {"action": "later"}, check=False)
    app.run("file.new", {"name": name})
    app.call("ui.set", {"tab": "MODEL"})
    return Tour(app, os.path.join(folder, title), title=name)


def seek(app, handle):
    """Scroll the analysis tree until `handle` is in view and at rest: the tree scrolls
    smoothly, and a click on a node that is still moving misses it."""
    last = None
    for _ in range(40):
        at = app.handles(handle).get(handle)
        if at and 240 < at[1] < HEIGHT - 90:
            if at == last:
                return
        else:
            down = at is None or at[1] >= HEIGHT - 90
            app.call("ui.scroll", {"x": TREE[0], "y": TREE[1], "delta": -300 if down else 300})
        last = at
        time.sleep(0.5)
    raise SystemExit(f"{handle} is not in the tree")


def open_node(tour, study, node, text):
    """Click a tree node, with a ring on it, and say `text` over its panel. (Never scroll at
    the panel's place while no panel is open: the wheel then zooms the view.)"""
    seek(tour.app, f"multiphysics:tree:{node}")
    top = lambda: tour.app.call("ui.scroll", {"x": PANEL[0], "y": PANEL[1], "delta": 5000})
    # The panel keeps how far it was last scrolled: to the top, once it is open.
    tour.click(f"multiphysics:tree:{node}", text, after=3.0, then=top)


def show(tour, node, scroll=0):
    """Open a tree node's panel again without a scene: an edit or a run closes it. The panel
    keeps how far it was scrolled, so it goes to the top first."""
    time.sleep(1.5)  # a run's results are still being laid out in the tree
    seek(tour.app, f"multiphysics:tree:{node}")
    tour.app.click(f"multiphysics:tree:{node}")
    time.sleep(2.5)
    tour.scroll(*PANEL, 5000, wait=0.5)
    if scroll:
        tour.scroll(*PANEL, scroll)


def duct(app, folder):
    """Air and heat: a board with three warm parts in a duct."""
    tour = start(app, folder, "Board in a duct", "duct")
    box = lambda **p: app.run("solid.box", dict(p, operation=p.get("operation", "new")))
    tour.say("We start with an empty design. The first study is of air and heat: a board with three warm parts in a duct.")
    box(length=160, width=60, height=40, corner=[0, 0, 0], body_name="Duct")
    box(length=170, width=52, height=32, center=[80, 30, 20], operation="cut")
    box(length=120, width=44, height=4, corner=[20, 8, 6], body_name="PCB1")
    for part, (x, y), (l, w, h) in [("U1", [45, 30], [14, 14, 5]), ("U2", [80, 20], [10, 10, 5]), ("Q1", [105, 38], [8, 8, 5]), ("J1", [130, 30], [8, 20, 10])]:
        box(length=l, width=w, height=h, center=[x, y, 10 + h / 2], body_name=part)
    app.call("ui.view", {"view": "iso"})
    app.call("ui.view", {"view": "fit"})
    tour.say("The duct is a box with a hole cut through it. Inside are the board, two chips, a transistor and a connector. They are ordinary bodies of the design.")
    app.call("ui.set", {"tab": "MULTIPHYSICS"})
    tour.say("Now we switch to the Multiphysics workspace. The ribbon runs from left to right in the order you work: project, conditions, mesh, solve, results.")
    air = {"kinematic_viscosity_m2_per_s": 1.5e-5, "density_kg_per_m3": 1.2, "end_time_s": 2.0, "converge_tolerance": 1e-3}
    study = Study(app, app.run("multiphysics.model.create", {"name": "Board in duct", "analysis": "internal", "cell_mm": 4.0, "flow": air}))
    tour.say("Model study makes a study of the design's own bodies. This one is of the air inside the duct, with cells of four millimetres.")
    face = lambda p: {"body": "Duct", "point": p}
    study.edit("multiphysics.model.condition", name="Inlet", face=face([0, 30, 2]), role={"kind": "inlet", "speed_m_per_s": 1.0})
    study.edit("multiphysics.model.condition", name="Outlet", face=face([160, 30, 2]), role={"kind": "outlet", "pressure_m2_per_s2": 0.0})
    tour.say("Air enters at one open end at one metre a second, and leaves at the other. Each condition sits on a face of the model.")
    study.edit("multiphysics.model.heat", enabled=True, inflow_temperature_k=298.15)
    for bodies, k, power, limit in [(["U1"], 150.0, 0.8, 358.15), (["U2"], 150.0, 0.5, 358.15), (["Q1"], 150.0, 0.4, 348.15), (["J1"], 0.3, 0.0, 358.15), (["PCB1"], 10.0, 0.0, None)]:
        params = {"bodies": bodies, "conductivity_w_per_m_k": k, "power_w": power}
        if limit:
            params["max_temperature_k"] = limit
        study.edit("multiphysics.model.material", **params)
    open_node(tour, study, "tree_solid_materials", "With heat switched on, each part gets a material, the power it releases and the temperature it must stay under. Solid Materials shows them.")
    tour.say("Run starts the solver. It is a separate program, and the window stays free while it works.", wait=0.5)
    study.solve()
    open_node(tour, study, "tree_parts", "The run is kept in the design, with the exact input it came from. Parts lists every part with its temperature, its margin to the limit and a verdict.")
    tour.say("The two chips release 0.8 and 0.5 watts and the transistor 0.4. Each has a limit, and the run found how far below it each part stays.")
    app.run("multiphysics.parts.ghost", {"bodies": ["Duct"], "ghost": True})
    app.run("multiphysics.parts.colour", {"by": "verdict", "id": study.id})
    tour.orbit("Colour by verdict paints the parts on the model: green passes, amber is near its limit, red is over it. The duct is drawn see-through.")
    tour.say("That is a complete study: bodies, conditions, heat, a run and a verdict for every part. The other studies follow the same path.")
    return tour.finish()


def disc(app, folder):
    """Light: a disc's grooves throw a white LED's light on a wall as a spectrum."""
    tour = start(app, folder, "Colours of a disc", "disc")
    tour.say("The second study is of light. A DVD lies on a table before a white wall, with a white LED above it.")
    app.run("solid.box", {"length": 500, "width": 500, "height": 2, "center": [0, 0, -1], "body_name": "Table"})
    app.run("solid.cylinder", {"diameter": 120, "height": 1.2, "base": [0, 0, 0], "body_name": "Disc"})
    app.run("solid.box", {"length": 500, "width": 4, "height": 300, "center": [0, 252, 150], "body_name": "Wall"})
    app.call("ui.view", {"view": "iso"})
    app.call("ui.view", {"view": "fit"})
    tour.say("Three bodies are enough: the table, the disc and the wall.")
    app.call("ui.set", {"tab": "MULTIPHYSICS"})
    study = Study(app, app.run("multiphysics.optics.create", {"name": "Disc colours"}))
    grooves = {"shape": "circular", "center_mm": [0, 0, 1.2], "axis": [0, 0, 1]}
    study.edit("multiphysics.optics.surface", body="Disc", surface={"kind": "grating", "period_nm": 740.0, "grooves": grooves, "reflectance": 0.8, "depth_nm": 190.0, "groove_part": 0.4})
    study.edit("multiphysics.optics.surface", body="Table", surface={"kind": "diffuse", "reflectance": 0.35})
    study.edit("multiphysics.optics.surface", body="Wall", surface={"kind": "diffuse", "reflectance": 0.8})
    open_node(tour, study, "tree_sources", "New Optical Study makes the study. Bodies absorb light until they get a surface. Everything is set under Sources.")
    tour.say("The disc is a grating: its grooves are 740 nanometres apart and run around its axis. The table and the wall are diffuse, like paint.")
    example = os.path.join(HERE, "..", "..", "..", "companion", "cfd-solvers-rs", "examples", "disc-spectrum.json")
    spectrum = json.load(open(example))["sources"][0]["spectrum"]
    study.edit("multiphysics.optics.source", name="White LED", point_mm=[0, -120, 300], direction=[0, 0.33, -0.94], half_angle_deg=12, power_w=1.0, radius_mm=4, luminous_efficacy_lm_per_w=300, spectrum=spectrum, rays=400000)
    study.edit("multiphysics.optics.spectrometer", name="Point on the wall", center_mm=[0, 249, 120], normal=[0, -1, 0], radius_mm=8)
    study.edit("multiphysics.optics.spectrometer", name="Table beside the disc", center_mm=[120, 0, 0.5], normal=[0, 0, 1], up=[0, 1, 0], size_mm=[60, 60])
    study.edit("multiphysics.optics.camera", name="From above", eye_mm=[160, -380, 340], target_mm=[0, 50, 50], samples=16, light_rays=1500000, gather_mm=5)
    show(tour, "tree_sources", -900)
    tour.say("A white LED of one watt shines down on the disc. Two spectrum meters measure the light, one at a point on the wall and one over an area of the table. A camera will draw a picture. The view marks each of them.")
    tour.say("Run follows four hundred thousand rays from the LED, and the light for the picture.", wait=0.5)
    study.solve()
    open_node(tour, study, "tree_point_params", "Point Parameters holds the results. First the camera's picture: the disc throws the LED's light on the wall as a rainbow.")
    tour.scroll(*PANEL, -330, wait=3.0)
    tour.say("Below the picture is each meter's spectrum. On the wall the meter sees mostly green, with its peak at 542 nanometres: one band of the rainbow.")
    tour.scroll(*PANEL, -400, wait=3.0)
    tour.say("The table beside the disc gets the LED's own white light: a narrow blue peak from its chip and a broad yellow one from its phosphor, 1900 lux in all.")
    tour.orbit("In the view, the sample rays show where the light went: down to the disc, and from its grooves up to the wall.")
    return tour.finish()


def ring(app, folder):
    """Corrosion: a silver slip ring and its brush over ten years."""
    tour = start(app, folder, "A slip ring's corrosion", "ring")
    app.call("ui.set", {"tab": "MULTIPHYSICS"})
    tour.say("The third study needs no bodies at all. It asks how a slip ring's contact ages in ten years of real air.")
    study = Study(app, app.run("multiphysics.corrosion.create", {"name": "Slip ring"}))
    open_node(tour, study, "tree_sources", "New Contact Corrosion Study starts from a silver slip ring with its brush. The form is under Sources.")
    tour.say("The air comes in periods that repeat: here a humid summer in use, a standstill and a dry winter. Each has its temperature, humidity and gases in parts per billion, the current, and how often the brush slides over a place.")
    tour.scroll(*PANEL, -800)
    tour.say("A surface is typed as its layers from the outside in: here 15 micrometres of silver on copper. The contact presses the ring and the brush together with half a newton.")
    study.solve()
    open_node(tour, study, "tree_point_params", "The run takes a second. The results start with the contact's resistance: half a milliohm when new and at the end, and 0.7 at its worst day.")
    tour.say("The resistance rises while the ring stands still and a film grows, and falls again when sliding wipes the film off. Those are the spikes in the plot.")
    tour.scroll(*PANEL, -800)
    tour.say("For each period the table gives the humidity at the surface and the class of the air, from G1, mild, to GX, severe. This air is mild all year.")
    tour.say("How fast the film grows comes from published measurements. What resistance a film gives is an assumption, and the notes at the end say so. Put in your own measurements before you trust the ohms.")
    return tour.finish()


def anode(app, folder):
    """Heat in an X-ray tube's anode over six scans."""
    tour = start(app, folder, "An X-ray tube's anode", "anode")
    app.call("ui.set", {"tab": "MULTIPHYSICS"})
    tour.say("The last study is of an X-ray tube. Only one hundredth of its power leaves as X-rays. The rest heats the anode.")
    study = Study(app, app.run("multiphysics.xray_anode.create", {"name": "CT tube"}))
    open_node(tour, study, "tree_sources", "New X-ray Anode Heat Study starts from a CT tube: a disc of 200 millimetres, turning 150 times a second, with a focal spot one millimetre wide.")
    tour.scroll(*PANEL, -280)
    tour.say("The anode is typed as layers from the heated face: tungsten 1.5, molybdenum 12, graphite 30, in millimetres. Below are the housing with its oil and its cooler.")
    tour.scroll(*PANEL, -600)
    tour.say("Then come the limits and the exposures: a scout of 6 kilowatts and a helical scan of 48, for six patients in a row.")
    scan = {"name": "Helical scan", "kv": 120.0, "ma": 450.0, "seconds": 12.0, "pause_s": 240.0}
    study.edit("multiphysics.xray_anode.exposure", name="Helical scan", exposure=scan)
    show(tour, "tree_sources", -900)
    tour.say("We raise the helical scan's current from 400 to 450 milliamperes, to see what the tube says, and run.", wait=1.0)
    study.solve()
    open_node(tour, study, "tree_point_params", "The results open with a warning: the focal spot passes its limit in the third helical scan, after ten minutes. Below it are the peaks beside their limits.")
    tour.scroll(*PANEL, -230)
    tour.say("The plot shows why. The top line is the focal spot, which flashes higher in every scan, to 2832 degrees in the last. The anode's mean, the bottom line, stays far below its limit and climbs slowly from scan to scan.")
    tour.scroll(*PANEL, -330)
    tour.say("The second plot is the heat the anode holds, and the table gives each exposure's power and peaks. A place of the track is under the spot for only twelve microseconds, and rises by 1400 kelvin in that time.")
    tour.scroll(*PANEL, -300)
    tour.say("The rating chart is the power the cold tube takes for each exposure time. For twelve seconds it is about 58 kilowatts, so 54 was close to it, and too much once the anode is warm.")
    tour.scroll(*PANEL, -600)
    tour.say("Last, the disc's cross-section at the hottest moment: the heated track is the bright spot at the top right, and the graphite below stores the heat.")
    scan["ma"] = 400.0
    study.edit("multiphysics.xray_anode.exposure", name="Helical scan", exposure=scan)
    study.solve()
    show(tour, "tree_point_params")
    tour.say("Back at 400 milliamperes no limit is passed: the focal spot stays at 2540 degrees. The limits and the metals' properties are defaults, so take your tube's own from its data sheet.")
    return tour.finish()


TOURS = {"duct": duct, "disc": disc, "ring": ring, "anode": anode}

if __name__ == "__main__":
    out = sys.argv[1]
    app = Control(port=PORT)
    before = os.environ.get("BEFORE_CLICK")

    def click(name, *args, **kw):
        # A plain click where the node is: a pointer move just before it can leave the press
        # on a tree node unanswered.
        x, y = app.where(name)
        if before:
            subprocess.run(before, shell=True, check=False)
        return app.call("ui.click", {"x": x + 0.5, "y": y})

    app.click = click
    for name in sys.argv[2:] or list(TOURS):
        print("made", TOURS[name](app, out), flush=True)
