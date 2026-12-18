# 9. From nothing to results

Four studies, each from an empty design to an answer, in a few minutes each. Every one follows
the same path, so after the first you know where to look in the others:

1. **Bodies**, if the study needs them.
2. **A study**, made from the Project menu.
3. **Settings**, under Input data.
4. **Run.**
5. **Results**, under Results › Point Parameters.

Each part has a narrated video. The voice is a computer's (Piper, with a voice trained on public-domain
recordings); the captions say the same and can be switched on in the player.

| Part | Study | You learn |
|---|---|---|
| [1](#1-a-board-in-a-duct) | Air and heat | Conditions, materials, powers, verdicts |
| [2](#2-the-colours-of-a-disc) | Light | Surfaces, sources, spectrum meters, a camera |
| [3](#3-a-slip-rings-corrosion) | Corrosion | A study without bodies, typed as a form |
| [4](#4-an-x-ray-tubes-anode) | Heat in an X-ray tube | Limits, a rating chart, changing a value and running again |

## 1. A board in a duct

<video controls preload="metadata" width="100%" poster="../../images/hero-duct.png">
  <source src="../../videos/zero-to-hero-duct.mp4" type="video/mp4">
  <track kind="captions" src="../../videos/zero-to-hero-duct.vtt" srclang="en" label="English">
</video>

![The parts of the board coloured by their verdicts, turning](../images/hero-duct.gif)

1. Draw the duct, the board and its parts as boxes. Name the parts as on a board: `U1`, `U2`,
   `Q1`, `J1`.
2. Switch to **Multiphysics** and choose **Model study**: internal, cells of 4 mm.
3. Put an **inlet** of 1 m/s on one open end and an **outlet** on the other.
4. Switch **heat** on, and give each part its material, power and limit under **Solid
   Materials**.
5. **Run.** Open **Parts** for each part's temperature, margin and verdict, and colour the model
   by verdict.

[Tutorial 1](board-in-duct.md) goes through the same study slowly, button by button.

## 2. The colours of a disc

<video controls preload="metadata" width="100%" poster="../../images/hero-disc.png">
  <source src="../../videos/zero-to-hero-disc.mp4" type="video/mp4">
  <track kind="captions" src="../../videos/zero-to-hero-disc.vtt" srclang="en" label="English">
</video>

![The disc study turning, with its sample rays](../images/hero-disc.gif)

1. Draw a table, a disc of 120 mm on it and a wall behind.
2. **Project › New Optical Study.**
3. Under **Sources**, make the disc a **grating** with grooves 740 nm apart around its axis, and
   the table and the wall **diffuse**.
4. Add a white LED above the disc, a **spectrum meter** on the wall and one on the table, and a
   **camera**.
5. **Run.** **Point Parameters** shows the picture with the rainbow on the wall, and each meter's
   spectrum, colour and colour temperature.

More in [Optics](../studies/optics.md).

## 3. A slip ring's corrosion

<video controls preload="metadata" width="100%" poster="../../images/hero-ring.png">
  <source src="../../videos/zero-to-hero-ring.mp4" type="video/mp4">
  <track kind="captions" src="../../videos/zero-to-hero-ring.vtt" srclang="en" label="English">
</video>

1. **Project › New Contact Corrosion Study.** It starts as a silver slip ring with its brush, and
   needs no bodies.
2. Under **Sources**, read or change the periods of air and use, the surfaces' layers and the
   contact's force.
3. **Run.** It takes about a second.
4. **Point Parameters** shows the contact's resistance over ten years, each surface's film and
   lost metal, and each period's class of air.

More in [Corrosion of contacts](../studies/corrosion.md), with what is measured and what is
assumed.

## 4. An X-ray tube's anode

<video controls preload="metadata" width="100%" poster="../../images/hero-anode.png">
  <source src="../../videos/zero-to-hero-anode.mp4" type="video/mp4">
  <track kind="captions" src="../../videos/zero-to-hero-anode.vtt" srclang="en" label="English">
</video>

1. **Project › New X-ray Anode Heat Study.** It starts as a CT tube that scans six patients.
2. Under **Sources**, raise the helical scan's current from 400 to 450 mA.
3. **Run.** The results open with a warning: the focal spot passed its limit in the third helical scan,
   once the anode was warm.
4. Read the temperatures, the rating chart and the disc's cross-section to see why.
5. Set 400 mA again and run: no limit is passed.

More in [X-ray tube and detector](../studies/xray.md#heat-in-the-anode).

## As a script

All four are made by `docs/multiphysics-site/tools/zero_to_hero.py`, which sends the same
commands to a running SolidCraft. Read it for the exact parameters, or run it to have the
studies in your own window. [Making this site](../reference/making-this-site.md#the-narrated-videos)
says how the videos are made from it.
