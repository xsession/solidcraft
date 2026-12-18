# Making this site

The pages are Markdown in `docs/multiphysics-site/docs`, built with
[MkDocs](https://www.mkdocs.org/) and the
[Material for MkDocs](https://squidfunk.github.io/mkdocs-material/) theme. Both are build
tools only (BSD-2-Clause and MIT); nothing from them is part of SolidCraft.

## Build the site

```sh
python3 -m venv .venv
.venv/bin/pip install mkdocs mkdocs-material
.venv/bin/mkdocs build --strict -f docs/multiphysics-site/mkdocs.yml
```

The site is written to `target/multiphysics-site`. `mkdocs serve -f
docs/multiphysics-site/mkdocs.yml` serves it at <http://127.0.0.1:8000> while you edit. The
site fetches no web fonts or scripts from elsewhere, so it reads offline.

## The example design

`docs/examples/board-in-duct.sc` holds the tutorials' design and two real runs. To make it
again, start SolidCraft with the solver companion and a control port, then run the script:

```sh
SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-solve solidcraft --control 7979 &
cd docs/multiphysics-site/tools
SOLIDCRAFT_CONTROL_TOKEN=$(cat ~/.local/share/solidcraft/control/7979.token) \
    python3 make_study.py ../docs/examples/board-in-duct.sc
```

The script sends commands only (no clicks), so it runs the same on any desktop.

## The pictures

Every picture is drawn by SolidCraft from the example design, on the GPU, by a test of the
Multiphysics workspace that opens the design, sets each scene up through the workspace's own
panels and saves the frame:

```sh
cargo test -p solidcraft-multiphysics-ui --lib documentation_pictures -- --ignored
```

It writes `docs/images/*.png` and the batch report in `docs/examples/report`. Without a GPU
adapter it skips. Run it again after a change to the workspace, and the pictures follow.

## The training cases

The [training cases](../theory/training-cases.md) are made and run by
`docs/multiphysics-site/tools/make_training_cases.py`, against a running SolidCraft as above. It
writes each case's design, a `results.json` the page quotes and nothing into the repository:

```sh
SOLIDCRAFT_CONTROL_TOKEN=$(cat ~/.local/share/solidcraft/control/7979.token) PORT=7979 \
    python3 make_training_cases.py /path/to/outdir [case …]
```

The cases measured from downloaded geometry read it from `TRAINING_GEOMETRY` (default
`outdir/../geometry`): extract only the geometry files (STL, STEP) there.
`stl_parts.py FILE.stl` lists an STL's connected pieces with their boxes and volumes.

## The climate tutorial's video

The video of [tutorial 7](../tutorials/climate-and-dust.md) is a screen recording of
`tools/climate_demo.py` building the study in a running SolidCraft, with captions the script
writes as it goes. Nothing of it goes into the repository: the design is an open-hardware
project's (CERN-OHL-P-2.0), downloaded for the purpose.

```sh
# 1. SolidCraft with a control port and the solver companion, maximised.
SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-solve solidcraft --control 7979 &
# 2. Record the screen (X11 here; any recorder will do).
ffmpeg -f x11grab -framerate 15 -video_size 1920x1080 -i :0.0 -c:v libx264 -crf 26 raw.mkv &
date +%s.%N > rec-start
# 3. The demo: writes captions.srt and captions-clicks.json, times from its own start.
date +%s.%N > demo-start
python3 tools/climate_demo.py /path/to/universal-weather-node captions.srt
# 4. Cut, speed up the waits, mark the clicks and burn the captions in (plan.json: see the script).
python3 tools/make_demo_video.py plan.json climate-demo.mp4
```

## The narrated videos

The videos and GIFs of [tutorial 9](../tutorials/zero-to-hero.md) are made from the running app
by three scripts in `docs/multiphysics-site/tools`:

- `zero_to_hero.py` builds each study with commands, opens its panels with clicks, and writes a
  *tour*: a picture of the window for each scene, with the sentence said over it.
- `tour.py` is the small recorder it uses. Use it for a tour of your own.
- `make_tour_video.py` reads each sentence with [Piper](https://github.com/rhasspy/piper), a
  text-to-speech program that runs on your machine, and joins pictures and speech into an MP4
  with a captions file and a GIF.

```sh
SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-solve solidcraft --control 7979 &
cd docs/multiphysics-site/tools
python3 zero_to_hero.py /tmp/tours
PIPER_VOICE=/path/to/voice.onnx \
    python3 make_tour_video.py /tmp/tours/anode ../docs/videos/zero-to-hero-anode.mp4 \
    --gif ../docs/images/hero-anode.gif
```

Piper and its voices are tools beside the repository, not part of it: nothing of them is
copied in. The site's videos use the `en_US-ljspeech-medium` voice, trained on the
public-domain LJ Speech recordings; another voice needs a model card that allows your use and
its own `ATTRIBUTION.md` row. Without `PIPER_VOICE` the video is silent, with captions.

## The gantry tutorial's video

The video of [tutorial 8](../tutorials/rotating-gantry.md) is made the same way, by
`tools/ct_gantry_demo.py captions.srt`. It builds the gantry's bodies, then the study, the cooler and
the rotor in their panels, runs the study still and turning, and shows each run's results and a
cut through the parts. Each run takes some ten minutes. The script also writes
`captions-waits.json`, the stretches spent waiting for a run, for the plan's `fast` list. With
`DEMO_QUICK=1` every run is 0.1 s of air: a rehearsal of the clicks, minutes long. It was recorded at one point a pixel
(SolidCraft started with `WINIT_X11_SCALE_FACTOR=1`); `DEMO_SCALE` gives the script another scale.

`tools/control.py` is the control-channel client the scripts share. Some things about driving the
window from a script:

- **Handles are in screen points**, not pixels: on a display scaled 1.5 times, a 1920 × 1036 window
  is 1280 × 690 points.
- **The window draws only on input.** `ui.handles` lists the controls of the last frame drawn, so
  after a click it can still show the panel from before. `Control.handles` moves the pointer to a
  corner first, which draws a frame of the window as it is.
- **A click needs a frame with the pointer over its control.** `Control.click` moves there, moves
  half a point more and only then presses. Where a click must open something, `Demo.click` takes
  `expect`, the control that should then show, and tries again until it does.
- **Long lists keep their scroll.** An item of a long menu, or a row of the analysis tree, can be
  drawn outside its list's visible part. `Gantry.menu_item` and `Gantry.tree` scroll the list until
  the item lies inside it before clicking.
- **Keep the screen awake.** The script's input reaches the app through the control channel, not
  the window system, so the desktop counts the take as idle and blanks the screen. A window on a
  blanked screen cannot show its frames: each frame waits seconds and is dropped (the app's log
  says `Dropped frame with error: Timeout`), and clicks are lost. Run
  `xset dpms force on; xset s reset` every 20 s for the length of the take.

A take that goes wrong only at its end need not be made again: `ct_gantry_demo.py --ending
<study id> ending.srt` records the turning run's cut and results once more, in the app the take
left behind, and the plan joins it as a second take after the first one's `until`.

Settings are changed by their commands, with the agent cursor gliding to each one's button, and
panels are opened by clicking: a panel then shows each value as it is set.

`tools/ct_gantry_animation.py captions.srt` records the turning gantry played back on the
Animation page (the vorticity of its air, looking along the axis, as the parts move through it),
in an app opened on a design whose study moves its parts (`ct_gantry_example.py --moving`) and
has a kept run: run it in the app, Load results, and Save first. It
picks the flow frame and the vorticity by name (the pickers' items are
`dialog:list:multiphysics_artifact:<file>` and `dialog:list:multiphysics_slice_field:<field>`), and
scrolls the page's frame row out from under the menu bar before it presses Play: a click there
would open the Results menu instead.
