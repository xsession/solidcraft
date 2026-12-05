//! Saves the heat a porous body of a Multiphysics study of the model gives to the air through it
//! (`power_w` on a `porous` row of a study's `model`): a finned heat exchanger, such as an oil
//! cooler, taken whole. Omitted when absent, and an older design's porous bodies give no heat as
//! before. The last release warns about the newer format, opens the design and keeps the section
//! it cannot read when saving.
