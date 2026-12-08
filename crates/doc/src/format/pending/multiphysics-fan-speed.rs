//! Saves the speed of a fan inside the domain of a Multiphysics study of the model (`rpm` on an
//! entry of the study's `internal_fans`): the air leaving the fan turns with it, and playback
//! turns the fan's body at that speed. Omitted when the fan has none, so older designs are
//! unchanged. The last release warns about the newer format, opens the design and keeps the
//! section it cannot read when saving.
