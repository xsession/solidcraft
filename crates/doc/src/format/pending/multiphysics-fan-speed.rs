//! Saves the speed of a fan inside the domain of a Multiphysics study of the model (`rpm` on an
//! entry of the study's `internal_fans`), which playback turns the fan's body at. Omitted when the
//! fan has none, so older designs are unchanged. The last release warns about the newer format,
//! opens the design and keeps the section it cannot read when saving.
