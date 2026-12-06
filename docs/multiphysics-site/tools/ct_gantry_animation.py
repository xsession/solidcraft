"""Play the turning gantry back on SolidCraft's Animation page, for a screen recording: the
vorticity of the air in a cut across the axis as the rotor's parts move through it at 60 rpm,
from a run that moved them step by step (wakes, vortices and all).

Start SolidCraft on a design whose study moves its rotor's parts and has a kept run
(ct_gantry_example.py --moving, then Run and Load results in the app, then Save), maximise it,
start a recording, then:

    python3 ct_gantry_animation.py captions.srt [study id]

It writes the captions and the clicks as ct_gantry_demo.py does, for make_demo_video.py.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ct_gantry_demo as demo  # noqa: E402
from control import Control  # noqa: E402


def pick(d, menu, item):
    """Open a page's picker and click the item it lists by that name."""
    press(d, menu)
    time.sleep(0.8)
    d.mark(item)
    d.app.click(item, pause=0.3)
    time.sleep(1.5)


def press(d, handle):
    """Click one of the page's controls. The page keeps the cut plot page's scroll, which can
    leave its upper rows under the menu bar (where a click lands on the ribbon): scroll them back
    first, over the page's controls (over the plot the wheel zooms the view instead)."""
    for _ in range(20):
        at = d.app.handles(handle).get(handle)
        if at is None or at[1] > 200:
            break
        d.app.call("ui.move", {"x": demo.PLOT[0], "y": 240})
        time.sleep(0.2)
        d.app.call("ui.scroll", {"x": demo.PLOT[0], "y": 240, "delta": 120})
        time.sleep(0.4)
    d.click(handle)


def press_play(d):
    """Press Play (or Pause)."""
    press(d, "multiphysics:frame_play")


def look_along_the_axis(d):
    """The axis is Y: the front view looks along it. Then a little closer: the wheel over the
    plot zooms the view about the pointer."""
    d.app.call("ui.view", {"view": "front"})
    d.app.call("ui.view", {"view": "fit"})
    centre = (demo.PLOT[0], demo.WINDOW[1] - 300)
    for _ in range(2):
        d.app.call("ui.scroll", {"x": centre[0], "y": centre[1], "delta": 120})
        time.sleep(0.2)
    d.app.call("ui.move", {"x": 4, "y": demo.WINDOW[1] - 300})


def main(captions, sid="mp-study-1"):
    app = Control()
    d = demo.Gantry(app, captions)
    app.call("ui.agent_cursor", {"show": True, "speed": 1.5, "follow_camera": False})
    app.call("ui.workspace", {"workspace": "multiphysics"})
    time.sleep(2)
    d.tree(f"multiphysics:study:{sid}")
    d.say("The gantry at 60 rpm, its parts moved through the air step by step: Results ▸ Animation, then Play.", 2)
    d.results()
    # Load results leaves the Results menu open: close it, or the next click only closes it.
    app.call("ui.key", {"key": "Escape"})
    time.sleep(0.5)
    d.show_view(sid, demo.VIEW)
    d.tree("multiphysics:tree:tree_animation")
    time.sleep(2)
    d.say("The swirl of the air (its vorticity) in a cut across the axis, with a colour scale from the cut's own values.", 1)
    # The view on the model colours its cut by the field the flat cut plot shows: pick the field
    # there, then go back to the model.
    press(d, "multiphysics:view_2d")
    time.sleep(1)
    pick(d, "multiphysics:slice_field_menu", "dialog:list:multiphysics_slice_field:vorticity_per_s")
    press(d, "multiphysics:view_on_model")
    time.sleep(1)
    press(d, "multiphysics:range_mode:percentile")
    press_play(d)
    look_along_the_axis(d)
    d.say("Each frame is the air as the run had it: wakes shed by the tube, the detector arc and the cooler, carried round the ring and into the still air of the housing.", 14)
    d.say("At a quarter speed: the vortices peel off the parts' edges and travel on.", 1)
    pick(d, "multiphysics:frame_speed_menu", "dialog:list:multiphysics_frame_speed_0")
    time.sleep(12)
    press_play(d)
    d.say("Large-eddy simulation on a 50 mm grid: the large vortices are resolved, the smaller ones modelled. Temperatures come from the frozen-rotor study.", 6)
    d.write()


if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        raise SystemExit(__doc__)
    main(*sys.argv[1:])
