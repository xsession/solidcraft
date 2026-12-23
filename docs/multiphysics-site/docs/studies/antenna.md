# Antennas and emission

An antenna study solves Maxwell's equations around the design's bodies. It answers two kinds of question: how an
antenna or a printed line behaves (match, gain, efficiency), and how strong a field a noise source inside a product
makes some metres away.

## Set it up

1. **Project › New Antenna Study** (`multiphysics.antenna.create`), with the band to study.
2. **Input data › Sources**: every body is copper until you give it another radio material. A circuit board is a
   *dielectric* with its permittivity and loss tangent.
3. Add a **port**: a source and its resistance between two points, straight along one axis, from one conductor to
   another. A port on a wide strip needs the strip's width (`across_mm`), so that the current enters over all of it.
   With several ports the study gives the whole S-parameter matrix.
4. Optionally name **field frequencies**, for gain, efficiency and heat, and **emission points**, for the field
   strength at a distance.
5. **Run**.

## Read the results

**Results › Point Parameters** shows the best match, the S-parameters, and at each field frequency the gain, the
efficiency and the heat in each body. The run also holds the S-parameters as a Touchstone file, the far-field pattern
as a CSV file, and the fields for the plots.

An airflow study of the same design can take the heat: `multiphysics.model.light_heat` with the antenna study's id.

## Know before trusting a number

- The grid is made of boxes. Curved and slanted metal becomes steps, so a circular patch needs more cells.
- Copper thinner than a cell is a sheet without thickness; its loss is computed from the current on it.
- A dielectric's loss is set at the middle of the band.
- Transistors, resistors and other parts are not in the model, only the bodies and the ports.
- Emission is computed in free space. A test site's floor can add up to 6 dB, and cables count only when they are bodies.

## How it was checked

| Case | The study | Expected |
|---|---|---|
| Half-wave dipole, resistance at resonance | 72.5 Ω | 73 Ω |
| The same, directivity | 2.16 dBi | 2.15 dBi |
| The same, field at 3 m for 1 W | 2.32 V/m | 2.34 V/m |
| Matched microstrip line, reflection | -31 dB or less | none |
| The same, delay | 3 % longer than the line formula | |
