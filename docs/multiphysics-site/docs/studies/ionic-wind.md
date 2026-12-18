# Ionic wind

Thin wires at high voltage give off ions. The ions drift to grounded rings or plates, and on the
way they push the air. An ionic thruster or a levitator is a stack of such wires above collector
rings. An airflow study of the model can carry this push.

## Set it up

In an airflow study of the model, open **Input data › Environment › Ionic wind**
(`multiphysics.model.ion_wind`).

- **Emitters**: pick the wire bodies and add them with their voltage (kV) and the real wire's
  diameter (mm). The drawn wire can be thicker than the real one: the diameter you type sets
  where the corona starts.
- **Collectors**: pick the rings or plates the ions land on, with their voltage (0 kV is
  grounded).

## Read the results

`ion_wind.json` gives the current, the power, the thrust on the device, the thrust per watt and
each wire's current. `ion_wind.vti` holds the field, the charge density and the push, for cut
plots. The airflow results show the wind itself.

## Know before trusting a number

- The ions' drift ignores the air's own motion, which is much slower.
- The corona is steady.
- Use cells of a few millimetres near the wires.
