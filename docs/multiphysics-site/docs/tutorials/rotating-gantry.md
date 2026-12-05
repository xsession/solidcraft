# 8. A turning rotor: a scanner gantry at 60 rpm

You will set up the air inside a closed housing whose rotor turns: a scanner gantry, with an
X-ray tube, a detector and their electronics on a disc that turns once a second around a bore.
Fans draw room air in at the bottom and blow it out at the top. You will see how the air moves,
where the heat goes, and what the rotor's turning changes.

The gantry is an original, simplified sketch built from boxes and cylinders, sized like a
whole-body scanner (a 2 m housing, a 0.74 m bore); it is not any product's design.

!!! tip "The scripts"
    [`tools/ct_gantry_example.py`](https://github.com/tangency-labs/solidcraft/blob/main/docs/multiphysics-site/tools/ct_gantry_example.py)
    builds the bodies and the study of this page with commands (`--rotate` adds the rotor), and
    [`tools/ct_gantry_maps.py`](https://github.com/tangency-labs/solidcraft/blob/main/docs/multiphysics-site/tools/ct_gantry_maps.py)
    draws the maps below from two runs.

## The gantry

| Body | What it is | Size | Material | Heat |
|---|---|---|---|---|
| Housing | the cover, 30 mm walls, with the bore through it and three 400 × 300 mm vents at the bottom and at the top | 2000 × 900 × 2000 mm | 0.3 W/(m·K) | |
| Disc | the rotor's disc, around the bore | radius 480 to 800 mm, 80 mm thick | 200 W/(m·K) | |
| Tube | the X-ray tube and its oil cooler, on the disc's back | 500 × 300 × 240 mm | 50 W/(m·K) | 2000 W |
| Detector | the detector arc, as a block, across from the tube | 760 × 300 × 130 mm | 150 W/(m·K) | 600 W |
| Generator | the high-voltage generator | 200 × 300 × 400 mm | 20 W/(m·K) | 500 W |
| DAS | the data acquisition electronics | 200 × 300 × 400 mm | 20 W/(m·K) | 300 W |

The rotor turns about the bore's axis (Y). The heat is what the parts give off while scanning.

## The study

1. Make a **Model study**, **Internal**, of all six bodies, and call it *Gantry cooling*. The
   domain is the housing's box; its sides are walls except where a condition opens them.
2. Tick **Close thin walls**: at 32 768 cells the grid's cells are 51 mm, and the housing's
   30 mm walls would otherwise leak.
3. Put an **outlet** on the top vents (a face of the housing on the top side), then a **fan** on
   the bottom vents: the fans together give 180 Pa at no flow and 0.75 m³/s against no pressure.
4. Turn **Heat** on, with buoyancy off, and give each body its material and heat. Add goals on
   the fan's flow, the hottest point of each powered part and of the air.
5. In **Flow**, give an end time of 8 s and a **Time step** of 0.016 s. The automatic step is
   1.8 ms here, set by the fast air at the vents in 51 mm cells: 8 s would take 4 400 steps. At
   60 rpm the rotor turns 0.1 rad in 16 ms, the most a step may turn it, and the fans' flow
   settles in about 2 s, so 500 steps of 16 ms cover eight turns. The study notes a step much
   longer than the automatic one: check the result against a shorter one, as below.

!!! info "Steady temperatures"
    With buoyancy off, the temperatures are solved for steady state on the settled flow. With
    buoyancy on, they are carried along with the flow in time, and the solids take up heat as
    if they were air: after 8 or 20 s of flow the tube is still warming, hundreds of kelvin
    short of its steady temperature. Here the fans drive the air, so leave buoyancy off.

### The air in the bore

The bore's air is room air, outside the device, and no vent reaches it. Inside the housing's box
it is a second body of air that the walls close off, and a flow solver has no pressure level for
it. An internal study whose conditions are all on the domain's sides leaves such air out: it is
filled with the solid around it and not solved, and the study's notes give its size (3 096 cells
here). The map below shows it grey, with the housing.

## Turn the rotor

**Insert → Rotating regions** opens the rotor's panel.

![The Rotating regions panel with the rotor at 60 rpm about Y, a ring 445 to 830 mm](../images/gantry-rotating-panel.png)

1. Pick the parts that turn: Disc, Tube, Detector, Generator and DAS (Ctrl-click in the
   tree or in the graphics window).
2. Name the region *rotor*, give 60 rpm, and the axis **Y**: it runs through the middle of the
   picked parts' box, the bore's axis.
3. Give a **ring** of 445 to 830 mm. Without one, every cell of the parts' box turns: the bore's
   wall and the housing around the disc would turn too. With it only the cells between those
   radii turn: the rotor and the air around it, clear of the bore's wall (400 mm) and inside the
   housing.
4. **Add rotating region around picked parts.** The row reads *rotor: 60 rpm about Y · ring 445
   to 830 mm* with its parts.

The air in the ring is moved by the turning walls of the rotor's parts (a moving reference frame
for the air, the parts' walls turning in it).

??? info "The commands"
    `multiphysics.model.set {"rotating": [{"name": "rotor", "bodies": ["Disc", "Tube", "Detector",
    "Generator", "DAS"], "axis": 1, "rpm": 60, "margin_cells": 1, "radii_mm": [445, 830]}]}`, and
    for the step, `multiphysics.model.set {"flow": {…, "end_time_s": 8, "time_step_s": 0.016}}`.

## Run it, still and turning

Each run is 500 steps of 18 036 cells of air, about ten minutes on one core. Run the study, then
clone it, remove the rotor and run the clone, for the same gantry standing still.

![Temperature on the plane through the rotor's parts, with the air's direction, still and at 60 rpm](../images/gantry-still-vs-60rpm.png)

*The plane through the parts mounted on the disc (300 mm deep), seen along the axis: the tube at
the top, the detector at the bottom, the generator on the right and the DAS on the left. The
colour is the warmest cell across that depth; the arrows are the air's direction and speed in
the plane.*

Standing still, the fans' air rises straight from the bottom vents to the top ones, around the
parts. The warm air leaves each part in a plume going up, and the parts' sides that face away
from the flow stay hot. At 60 rpm the ring's air turns with the rotor (it has a third of the
rotor's speed on average, its *swirl ratio* 0.34) and sweeps past every side of each part. The
air in the housing holds nearly three times the kinetic energy, and the fans work against 7.4 Pa instead
of 5.8, for 0.6 % less flow.

| Goal | Still | 60 rpm | Change |
|---|---|---|---|
| Fan flow | 0.736 m³/s | 0.731 m³/s | −0.6 % |
| Tube, hottest | 572 °C | 537 °C | −35 K |
| Tube, mean | 266 °C | 219 °C | −47 K |
| Detector, hottest | 240 °C | 217 °C | −22 K |
| Detector, mean | 134 °C | 105 °C | −29 K |
| Generator, hottest | 259 °C | 233 °C | −26 K |
| DAS, hottest | 183 °C | 161 °C | −23 K |
| Disc, mean | 131 °C | 91 °C | −40 K |
| Air, hottest cell | 157 °C | 120 °C | −37 K |

Either way the energy balance closes: the air carries out the 3 400 W the parts give off.

![The turning run's goals in the app: the fan's flow and each part settled, the hottest air not](../images/gantry-goals.png)

*The turning run's goals (kelvin). The fan's flow and every part's hottest point settle; the
hottest air cell does not, as the next section explains.*

!!! warning "Read the change, not the numbers"
    The temperatures are far above what a scanner runs at, because the sketch leaves out what
    really cools it. A real tube's heat goes to an oil-to-air heat exchanger with its own fins
    and fan; here it leaves a plain block. The detector has its own temperature control. The air
    is laminar, and 51 mm cells hold no boundary layer, so every surface gives off its heat less
    readily than a real one. What the study does show is the pattern: where the fans' air goes,
    which part warms which, and that the turning rotor cools every part by tens of kelvin by
    sweeping its air past them.

## Check the step

A step of 16 ms is nine times the automatic one. Run the turning study again with a step of
8 ms (1 000 steps) and compare. Here every part's hottest and mean temperature moved by less
than 0.6 K, the fan's flow not at all, and the swirl ratio from 0.34 to 0.35: the 16 ms step is
enough for the parts. The hottest air was 25 K cooler. It is one cell beside the tube at one
instant, and the turning rotor's wake moves it from step to step, so judge the air by a
probe or a plot, not by its single hottest cell.

## Make it yours

- Give the tube an oil cooler: a finned block, or a porous block with the fins' resistance, with its own internal fan (**Fans**, on a body).
- Refine the grid around the rotor's parts (**Local mesh**) once the domain fits your machine.
- Try other speeds: at 120 rpm, give a step of at most 8 ms (0.1 rad a step).
