//! Saves an optical study of the model (`optics` in a study's model link): the default optical
//! surface and the surfaces of single bodies by name (absorbing, mirror or diffuse with a
//! reflectance, clear with a refractive index and bulk absorption), the test objects of a light
//! curtain, the light sources (name, point, direction, half-intensity angle, power, rays, radius,
//! luminous efficacy, wavelength), the receivers (name, point, facing, radius, field of view,
//! paired source), the detector planes (name, centre, facing, up, size, cells, two-sided), and
//! the bounce limit, the rays kept to draw, the switching fraction and the seed. Studies saved
//! before have none and build and run as before. The last release warns about the newer format,
//! opens the design and keeps the section it cannot read when saving.
