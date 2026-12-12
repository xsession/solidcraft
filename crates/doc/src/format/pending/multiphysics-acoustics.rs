//! Saves an acoustic study of the model (`acoustics` in a study's model link): the speed of
//! sound and air density, how long the run listens and from when, the absorption of the bodies'
//! walls (all of them and single bodies by name), the domain sides that reflect fully, the sound
//! sources (name, point, level at one metre, signal, delay), the microphones (name, point) and
//! the frequencies its level maps are made at. Studies saved before have none and build and run
//! as before. The last release warns about the newer format, opens the design and keeps the
//! section it cannot read when saving.
