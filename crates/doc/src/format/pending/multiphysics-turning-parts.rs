//! Saves whether a Multiphysics study of the model moves a rotating region's parts through the
//! air (`turning: true` on a `rotating` row of a study's `model`), a transient run with the wakes
//! the parts shed, instead of keeping them still in a turning frame. Omitted when off, so an
//! older design's regions stay frozen rotors as before. The last release warns about the newer
//! format, opens the design and keeps the section it cannot read when saving.
