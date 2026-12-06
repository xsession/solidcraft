# 8. A turning rotor: a scanner gantry at 60 rpm

You will set up the air inside a closed housing whose rotor turns: a scanner gantry, with an
X-ray tube and its finned oil cooler, a detector and their electronics on a disc that turns once
a second around a bore. Fans draw room air in at the bottom and blow it out at the top. You will
see how the air moves, where the heat goes, how a cooler whose fins are finer than the grid is
taken whole, and what the rotor's turning changes.

The gantry is an original, simplified sketch built from boxes and cylinders, sized like a
whole-body scanner (a 2 m housing, a 0.74 m bore); it is not any product's design.

!!! tip "The scripts"
    [`tools/ct_gantry_example.py`](https://github.com/tangency-labs/solidcraft/blob/main/docs/multiphysics-site/tools/ct_gantry_example.py)
    builds the bodies and the study of this page with commands (`--rotate` adds the rotor), and
    [`tools/ct_gantry_maps.py`](https://github.com/tangency-labs/solidcraft/blob/main/docs/multiphysics-site/tools/ct_gantry_maps.py)
    draws the maps below from two runs.

!!! tip "Watch it built"
    [`tools/ct_gantry_demo.py`](https://github.com/tangency-labs/solidcraft/blob/main/docs/multiphysics-site/tools/ct_gantry_demo.py)
    builds this page's gantry and both studies in a running SolidCraft, from nothing to the
    results, for a screen recording; [Making this site](../reference/making-this-site.md#the-gantry-tutorials-video)
    says how.

## The gantry

| Body | What it is | Size | Material | Heat |
|---|---|---|---|---|
| Housing | the cover, 30 mm walls, with the bore through it and three 400 × 300 mm vents at the bottom and at the top | 2000 × 900 × 2000 mm | 0.3 W/(m·K) | |
| Disc | the rotor's disc, around the bore | radius 480 to 800 mm, 80 mm thick | 200 W/(m·K) | |
| Tube | the X-ray tube's casing, on the disc's back | 500 × 300 × 240 mm | 50 W/(m·K) | 300 W |
| CoolerLeft, CoolerRight | the tube's oil-to-air cooler, in two halves either side of it: a 30 mm base plate and twelve 2 mm fins, 25 mm apart | 200 × 300 × 240 mm each | porous | 850 W each |
| Detector | the detector arc, as a block, across from the tube | 760 × 300 × 130 mm | 150 W/(m·K) | 600 W |
| Generator | the high-voltage generator | 200 × 300 × 400 mm | 20 W/(m·K) | 500 W |
| DAS | the data acquisition electronics | 200 × 300 × 400 mm | 20 W/(m·K) | 300 W |

The rotor turns about the bore's axis (Y). The heat is what the parts give off while scanning:
the tube's oil carries most of its 2 kW to the cooler, and its casing gives off the rest.

## The study

1. Make a **Model study**, **Internal**, of all eight bodies, and call it *Gantry cooling*. The
   domain is the housing's box; its sides are walls except where a condition opens them.
2. Tick **Close thin walls**: at 32 768 cells the grid's cells are 51 mm, and the housing's
   30 mm walls would otherwise leak.
3. Put an **outlet** on the top vents (a face of the housing on the top side), then a **fan** on
   the bottom vents: the fans together give 180 Pa at no flow and 0.75 m³/s against no pressure.
4. Turn **Heat** on, with buoyancy off, and give each body but the cooler's halves its
   material and heat (the cooler comes next). Add goals on the fan's flow, the hottest point of
   each powered part and of the air.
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

### The oil cooler

The cooler's fins are 2 mm thick and 25 mm apart; the grid's cells are 51 mm. Drawn as solids,
each fin would fill or close a whole row of cells, and the air could not pass between them.
Smaller cells around the cooler do not fit either: a quarter of the size there needs some
175 000 cells against the limit of 32 768. So the study takes each half whole, as a porous
heat exchanger: the air in its box meets the resistance of the channels between the fins, and
takes the cooler's heat.

1. **Insert → Porous bodies**, pick *CoolerLeft* in the tree.
2. Give **Darcy D** 24 657 1/m², **Forchheimer C** 5 1/m and **Heat to the air** 850 W, and
   **Make porous**. Then the same for *CoolerRight*.

Air flowing slowly between plates a gap *g* apart, with a share *φ* of the box open between
them, loses 12·μ·*u*/(*φ*·*g*²) of pressure per metre, *u* the speed through the whole box:
D = 12/(*φ*·*g*²), here with *g* = 23 mm and *φ* = 23/25. Entering and leaving the channels
costs about one dynamic pressure over the box's 0.2 m: C ≈ 5 1/m. The heat is spread over the
air in the box by volume.

??? info "The commands"
    `multiphysics.model.set {"porous": [{"body": "CoolerLeft", "viscous_resistance_per_m2":
    24657, "inertial_resistance_per_m": 5, "power_w": 850}, {"body": "CoolerRight", …}]}`

The study gives the air's temperature in the cooler, and the porous report (`porous_zones.json`)
the air's speed through it; it does not give the fins' own temperature. A cooler's data sheet
gives the heat it passes for an air speed and the air's temperature going in: check yours
passes 850 W at the study's.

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
   tree or in the graphics window). The cooler is porous, not a part: it turns with the ring
   it lies in, and its channels resist the air's speed relative to it.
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

Each run is 500 steps of some 18 000 cells of air, about ten minutes on one core. Run the study, then
clone it, remove the rotor and run the clone, for the same gantry standing still.

![Temperature on the plane through the rotor's parts, with the air's direction, still and at 60 rpm](../images/gantry-still-vs-60rpm.png)

*The plane through the parts mounted on the disc (300 mm deep), seen along the axis: the tube at
the top with its cooler's halves (dashed) either side, the detector at the bottom, the generator
on the right and the DAS on the left. The colour is the warmest cell across that depth; the
arrows are the air's direction and speed in the plane.*

Standing still, the fans' air rises straight from the bottom vents to the top ones, around the
parts. The warm air leaves each part in a plume going up, and the parts' sides that face away
from the flow stay hot. The fans' air reaches the cooler slowly, 0.42 m/s through it, and leaves
it at 43 °C on average.

At 60 rpm the ring's air turns with the rotor, but slower (on average 0.38 of the rotor's speed,
its *swirl ratio*), so the parts move through it and it sweeps past every side of each one. The
cooler moves through the air too: the half that leads meets fresh air at 2.2 m/s and warms it
to 25 °C on average; the half that trails sits in the tube's wake and meets it at 1.2 m/s,
warming it to 35 °C. The air in the housing holds three times the kinetic energy, and the fans
work against 8.4 Pa instead of 5.8, for 1 % less flow.

| Goal | Still | 60 rpm | Change |
|---|---|---|---|
| Goal | Still | 60 rpm | Change |
|---|---|---|---|
| Fan flow | 0.736 m³/s | 0.729 m³/s | −1.0 % |
| Tube, hottest | 128 °C | 109 °C | −19 K |
| Tube, mean | 86 °C | 65 °C | −21 K |
| Air through the cooler, relative to it | 0.42 m/s | 2.2 and 1.2 m/s | |
| Air in the cooler, mean | 43 °C | 25 and 35 °C | |
| Detector, hottest | 222 °C | 210 °C | −12 K |
| Detector, mean | 111 °C | 94 °C | −17 K |
| Generator, hottest | 233 °C | 220 °C | −13 K |
| DAS, hottest | 158 °C | 147 °C | −11 K |
| Disc, mean | 78 °C | 59 °C | −19 K |
| Air, hottest cell | 79 °C | 69 °C | −10 K |

Either way the energy balance closes: the air carries out the 3 400 W the parts and the cooler
give off. In the turning run the fan's flow and every part's hottest point settle; the hottest
air cell does not, as the next section explains.

!!! warning "Read the change, not the numbers"
    The parts' temperatures are far above what a scanner runs at, because the sketch leaves out
    what really cools them. A real cooler has its own fan, which drives air through its fins
    much faster than the gantry's fans do here. The detector has its own temperature control. The air
    is laminar, and 51 mm cells hold no boundary layer, so every surface gives off its heat less
    readily than a real one. What the study does show is the pattern: where the fans' air goes,
    which part warms which, and that the turning rotor cools every part by tens of kelvin by
    sweeping its air past them.

## Watch it turn

The study so far is a frozen rotor: the parts stay where they are and the ring's air is solved
as it turns with them, which gives the temperatures but only one settled state of the air. To
see the air move, with the wakes the tube, the detector arc and the cooler shed into the still
air of the housing and the bore, let the parts move through it:

1. Open the study's **Rotating** node and set the rotor to **Moving through the air** (or
   build the gantry again with `ct_gantry_example.py work/ --moving`). Set it back to **Frozen
   rotor** for temperatures.
2. Run it. The run turns each part through the grid at every step, with a turbulence model
   (large-eddy simulation, WALE) and second-order convection, so vortices are not smeared out
   within a few cells. It solves the flow alone: a moving solid would carry its heat, so the
   temperatures stay with the frozen rotor.
3. Open **Results ▸ Animation**, pick `vorticity_per_s` as the cut's field, look along the axis
   (the front view) and press **Play**.

The run keeps a series of frames over its last turn, as many as fit in a run's 16 MiB (some
three dozen for this grid), at screen precision. Each frame is the air as the run had it then,
and the parts are drawn where they were at that frame's time. **Speed** plays the run's time at
¼ to 2 times; the series loops.

!!! note "What the frames show"
    The grid is coarse for a 2 m gantry, so the large-eddy simulation resolves the large
    vortices (the wakes of the parts, the shear layer between the ring and the still air) and
    models the smaller ones by the eddy viscosity. The parts are staircases of cells that step
    from cell to cell as they turn: at most half a cell a step, which sets the step's length.

## Check the step

A step of 16 ms is nine times the automatic one. Run the turning study again with a step of
8 ms (1 000 steps) and compare. Here every part's hottest and mean temperature moved by less
than 0.8 K, the fan's flow by 0.1 %, the air's speed through the cooler by 1.2 %, and the swirl
ratio by 0.006: the 16 ms step is enough for the parts and the cooler. The hottest air
was 9 K warmer. It is one cell in the turning rotor's wake at one instant, and the wake moves it
from step to step, so judge the air by a probe or a plot, not by its single hottest cell.

## A detailed gantry

[`tools/ct_gantry_detailed.py`](https://github.com/tangency-labs/solidcraft/blob/main/docs/multiphysics-site/tools/ct_gantry_detailed.py)
builds the same gantry with 27 parts in place of 9:

- **The detector** as twelve 80 × 60 mm modules along an arc 640 mm from the axis.
- **The data acquisition** as three 40 mm boards, 35 mm apart.
- **The generator** as a high-voltage tank and an inverter.
- **More on the rotor:** a collimator, a counterweight, a power distribution unit and the rotor's
  control board.
- **Still parts in the housing's corners**, outside the turning ring: a drive motor (400 W), a
  power supply (250 W) and the gantry's controller.

The cooler and the fans are the simple gantry's. It gives off 4 170 W in all. On a grid of 40 × 18 × 40
cells, still and at 60 rpm:

| Hottest point | Still | 60 rpm | Change |
|---|---|---|---|
| Tube casing | 112 °C | 101 °C | −11 K |
| High-voltage tank | 227 °C | 219 °C | −8 K |
| Inverter | 275 °C | 270 °C | −6 K |
| Rotor control board | 171 °C | 163 °C | −8 K |
| Detector modules | 84–178 °C | 75–175 °C | −1 to −9 K |
| Drive motor (still) | 1013 °C | 1011 °C | −1 K |
| Power supply (still) | 642 °C | 641 °C | −1 K |
| Air, hottest cell | 82 °C | 67 °C | −15 K |

The energy balance closes to 10⁻⁶ W in both runs, and the fans give 0.73 m³/s. The pattern of
the simple gantry holds: every part on the rotor runs cooler turning. The parts that stand still
outside the ring gain nothing.

Two of its numbers are not results; they show where a grid of 50 mm cells stops:

- **A part that touches only air hardly sheds its heat.** The air is laminar, and heat crosses
  from a wall to the first cell's centre by conduction alone, over half a cell: about
  k / (Δ/2) = 0.026 / 0.025 ≈ 1 W/(m²·K), where a fan-cooled surface gives some 10 to 30. The
  drive motor's 400 W over its 0.37 m² then needs a rise of some 1 000 K, which is what the run
  shows. The parts on the rotor fare better only because they touch the aluminium disc, which
  spreads their heat. Halving the cells doubles that coefficient; it does not make it right.
- **A board thinner than a cell is taken by the cell it lies in.** The middle data acquisition
  board (40 mm) lies wholly within one column of cells, and its neighbours each straddle two. It
  reaches 137 °C and they reach 37 °C, for the same 100 W.

`tools/refine_case.py` splits each cell of an exported case into 2³ (or 3³, 4³) cells, for a run
of the solver companion on its own beyond the app's 32 768 cells (the companion takes grids with
parts up to 2 097 152 cells). Split in two along each axis, the detailed gantry has 230 400 cells of 25 mm, and
each of its 1 006 steps takes some 25 s on one core: some seven hours a run.

## Make it yours

- Give the cooler its own fan: a thin body against its fins as an internal fan (**Fans**, on a body), blowing through them.
- Refine the grid around the rotor's parts (**Local mesh**) once the domain fits your machine.
- Try other speeds: at 120 rpm, give a step of at most 8 ms (0.1 rad a step).
