# Vibration

A vibration study finds the frequencies at which the design's bodies resonate: a casing's walls,
a bracket, a board on its standoffs.

![A casing with its support and force, and its first mode shape as a surface plot](../images/study-vibration.png)

## Set it up

1. **Project › New Vibration Study** (`multiphysics.vibration.create`).
2. **Input data › Sources**: every body is steel until you give it a material. Bodies that touch
   are joined as if glued.
3. Add **supports**: a box around a point, such as a screw hole, or a whole body, such as a
   mounting plate. Without one the model vibrates freely.
4. Optionally add a **force** and a **measuring point**. The run then also gives the frequency
   response: how strongly the point moves as the force's frequency is swept.
5. **Run**.

## Read the results

**Results › Point Parameters** lists each resonance: its frequency, the body that moves most and
the share of the mass it moves along x, y and z. Click one to ring it on the model. **Surface
Plots** and **Cut Plots** draw the mode shapes, from 0 (still) to 1 (where that mode moves most).

## Know before trusting a number

- A wall should be a whole number of cells thick: its stiffness grows with the cube of its
  thickness. Halve the cell size to check how far a frequency still moves.
- The study is linear. Contacts do not rattle or slip, and preload from screws is not modelled.
- Damping is the same fraction of critical for every mode (2 % unless set). Measure it on the
  real part when peak heights matter.
