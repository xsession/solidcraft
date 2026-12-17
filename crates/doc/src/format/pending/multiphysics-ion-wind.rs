//! Saves the ionic wind of a Multiphysics study of the model (`ion_wind`: its emitter wires with
//! voltage and wire diameter, its collectors with voltage, the air's relative density, the wires'
//! surface factor and the grounded sides of the domain). Omitted when a study has none, so older
//! designs are unchanged. The last release warns about the newer format, opens the design and
//! keeps the section it cannot read when saving.
