//! Saves a Multiphysics study of the model's chosen time step (`time_step_s` in a study's
//! `model.flow`), used in place of the automatic one. Omitted when the step is automatic, so
//! older designs are unchanged. The last release warns about the newer format, opens the design
//! and keeps the section it cannot read when saving.
