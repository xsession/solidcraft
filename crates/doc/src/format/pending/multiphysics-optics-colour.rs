//! Saves an optical study's gratings (`grating` as an optical surface: period, grooves with their
//! centre and axis or direction, reflectance, depth, groove width, transmission), its spectrum
//! meters (`optics.spectrometers`: name, centre, facing, radius or size, up, field of view, range,
//! steps) and its cameras (`optics.cameras`: name, place, target, up, angle, pixels, rays, gathering
//! distance, white level, fill light).
//! Omitted when a study has none, so older designs are unchanged. The last release warns about
//! the newer format, opens the design and keeps the section it cannot read when saving.
