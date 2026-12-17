//! Saves the room light of an optical study of the model (`optics.room_light`: illuminance,
//! luminous efficacy, wavelength, rays, the openings light can get in by with name, centre,
//! facing, up and size, and the spinning bodies with a point on their axis and its direction)
//! and foam as an optical surface (`foam`: scattering and absorption per metre, anisotropy),
//! the Abbe number of a clear surface (`abbe_number`), a light source's colours (`spectrum`), and
//! the heat an optical run's light leaves in the bodies of a flow study (`heat.light`).
//! Omitted when a study has none, so older designs are unchanged. The last release warns about
//! the newer format, opens the design and keeps the section it cannot read when saving.
