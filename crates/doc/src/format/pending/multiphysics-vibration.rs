//! Saves a vibration study of the model (`vibration` in a study's model link): the cell size,
//! the default material and the materials of single bodies by name (Young's modulus, Poisson's
//! ratio, density), the supports (a whole body, or the material inside a box), the number of
//! modes, the damping ratio, the forces (name, point, direction, amplitude), the measuring
//! points (name, point, direction) and the response's highest frequency. Studies saved before
//! have none and build and run as before. The last release warns about the newer format, opens
//! the design and keeps the section it cannot read when saving.
