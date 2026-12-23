//! Saves an antenna study of the model (`antenna` in a study's model link): its band and sweep,
//! how fine the grid is and when the run ends, the frequencies of its patterns and field maps,
//! the source's power and the distance field strengths are given at, what each body is made of
//! for radio waves, its ports (name, two points, width, resistance, excited) and its field probes
//! (name, point). An airflow study's `heat.light` may now also name an antenna study. Studies
//! saved before have none and build and run as before. The last release warns about the newer
//! format, opens the design and keeps the section it cannot read when saving.
