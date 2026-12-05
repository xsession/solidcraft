//! Saves the radii a Multiphysics study of the model's rotating region turns between
//! (`radii_mm` on a `rotating` row of a study's `model`): a rotor ring with a still bore inside
//! it and a still housing around it. Omitted when absent, and an older design's regions turn
//! their whole block as before. The last release warns about the newer format, opens the design
//! and keeps the section it cannot read when saving.
