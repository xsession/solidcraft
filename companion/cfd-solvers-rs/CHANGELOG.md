# Changes

## Unreleased

- `part_strength_v1`: the stress in small mechanical parts, five cases (`tests/strength.rs`).
  `flat_part`: a flat part from its outline and holes, pushed in its plane (quadratic plane
  stress) and across it (Kirchhoff plate), with its own mesher that refines at corners and where
  asked, rings of another thickness, acceleration and spin. Howland's strip with a hole, a
  spinning ring and round plates agree with their formulas within 2 %. `plane_spring`: a
  thin strip turned by its hub through large angles; a full circle and a spiral agree with the
  exact bent line. `strip_bending`: a strip bent past its yield stress and let go, with what it
  keeps. `stepped_shaft`: bending, shear and twist of a shaft on two bearings with Peterson's
  notch factors at its shoulders. `line_contact`: Hertz's pressure between two flanks.
- `fan_aeroacoustic3d_v1` (with the `gpu` feature): a `fan_aeroacoustic3d` case, a fan's air and
  its sound together. A large-eddy lattice Boltzmann flow (D3Q19, regularised, Smagorinsky) at the
  true speed of sound, with blades that turn through the lattice. A Ffowcs Williams-Hawkings
  integral over a box round the fan gives the sound at microphones outside. Levels count only up
  to `limit_hz`, what the grid carries of sound and of eddies; the level without that limit is
  reported beside it. `sound_speed_factor` under 1 makes a faster run for flow, pressure and power,
  whose noise is not to be used. There is no wall function: do a grid study. A pulse arrives at
  outside microphones within 5% of the exact solution, and paddles take the same power in both
  senses of rotation (`tests/gpu_fan_noise.rs`).
- `cfd-solve batch DIRECTORY`: a study's `cases/*.json` one after another into `runs/`, in the
  order of `order.txt` if there is one. It goes on where it stopped, keeps finished runs, notes
  failed ones and goes on, and ends when a file `stop` appears. `batch.json` says how far it is
  (`tests/batch.rs`).
- `ionic_wind_v1`: ionic wind in a `collocated_flow3d` case (`ion_wind`). Thin high-voltage
  wires (emitters, lumped bodies with a given wire diameter) give off ions that drift to the
  collectors (bodies at a fixed voltage) and push the air. The field is solved with the ions'
  space charge (Poisson, multigrid-preconditioned conjugate gradients); the charge is carried
  along the field upwind in one sweep from high to low potential; the corona current of each
  wire cell follows Peek's onset field and Kaptsov's condition, with the near-wire region
  solved exactly below the grid's scale, so wires much thinner than a cell are fine. The push
  ρE goes into the flow as a body force; the wires do not block the air, which would make them
  as thick as a cell. The run writes `ion_wind.json` (current, power, thrust,
  thrust per watt, each emitter's and collector's current, where the ions went) and the field,
  charge and push as VTK image data (`ion_wind.vti`). A wire in a square pipe starts its corona
  at Peek's onset voltage and carries the coaxial corona current within 15%, and a wire above a
  plate pushes the air with current × gap ÷ mobility within 10% (`tests/ion_wind.rs`).
  Processor only; the graphics card refuses it.
- `optics_room_light_v1`: the light of the room around an `optics_raytrace3d` case (`room_light`,
  an even illuminance from every side), followed back from each detector plane, so that a leak of
  a millionth is found. Rays are aimed at named `openings` (an intake, a fan, a gap) as well as
  spread over the plane's view, weighted so that the mean is unchanged. `spinning` bodies, such as
  a fan's rotor, are met at a random angle by every ray. A new surface, `foam`, is a cloud that
  scatters and absorbs light (`scattering_per_m`, `absorption_per_m`, `anisotropy`). Per detector
  plane the report gives the mean and peak lux, photons, the fraction of the room's light with its
  standard error (or an upper bound when no ray got out), and the share by opening, through each
  foam and by a clear view of the room. `sources` may be left out when there is room light.
  Example: `detector-light-leak`.
- `optics_dispersion_v1`: a clear body of an `optics_raytrace3d` case may have an `abbe_number`;
  its index then changes with the wavelength by Cauchy's two-term formula through `index` at
  587.6 nm. A source has one `wavelength_nm` or a `spectrum`, from which each ray draws its colour,
  and `detectors.json` gives each cell's mean wavelength. A prism turns the F, d and C lines apart
  by its Abbe number within 2% (`tests/raytrace3d.rs`).
- `xray_scintillator_v1`: an `xray_scintillator` case, X-rays in the crystal pixels of a CT
  detector. A tungsten tube's spectrum (Kramers' law with the anode's absorption, which can be
  fitted to a measured half-value layer) or a given one goes through filters and an object into a
  periodic array of crystal and septa. Photons are followed with photoelectric absorption, K
  fluorescence, Compton and coherent scattering; their cross sections are fits to EPICS2025 (LLNL,
  CC BY 4.0) from 16 to 200 keV. The light made is followed to the photodiodes with the crystal's
  scattering and absorption, the septa, the cover and the glue. `scintillator_report.json` holds the
  spectrum, the energy by depth and pixel, the light collected by depth, crosstalk, electrons per
  photon, the detective quantum efficiency, with a dose rate the current and noise of a pixel, and
  `stray_light`, room light on the detector, over that signal and noise. Example: `ct-scintillator`.
- `xray_tube_steering_v1`: an `xray_tube_steering` case, electromagnets beside an X-ray tube. The
  coils' field (elliptic integrals) and their saturating cores bend relativistic electrons on the
  way to the anode. A sweep of the current gives the focal spot's place and size, the direction of
  the X-ray beam through a fixed aperture, where it lands on a detector, and each coil's
  inductance, resistance, heat and voltage (`steering_report.json`, `steering_paths.json`).
  Example: `xray-tube-steering`.
- `optics_colour_v1`: three additions to an `optics_raytrace3d` case. A `grating` surface (a DVD, a
  CD, a ruled grating) sends each colour its own way by the grating equation in three dimensions,
  its grooves straight or around an axis, and shares the light over the orders by the grooves'
  depth and width (scalar diffraction). `spectrometers` count the light at a point or over an area
  by wavelength: W/(m² nm) with its noise, peak and mean wavelength, lux, CIE xy, colour
  temperature and sRGB. `cameras` draw pictures by photon mapping, so light bent by lenses and
  spread by gratings and prisms is in them (`optics_render.json`, and
  `render_1.png`, which the manifest does not list: what it lists is text). Example:
  `disc-spectrum`.
- `contact_corrosion_v1`: a `contact_corrosion` case, the corrosion of plated metal and of the
  contact between two such surfaces (connectors, slip rings) over years of repeating periods of
  air. Silver and copper indoors follow a published regression on H2S, NO2, SO2, HCl, O3, humidity
  and temperature; steel, zinc, copper and aluminium outdoors ISO 9223's dose-response functions;
  other vapours take rates of your own. A warm surface is drier than the air, a cold one gathers
  dew. Coatings are used up by corrosion and sliding wear, films creep out of their pores, sliding
  wipes films off, and Holm's spot gives the contact's resistance, its own heating and when it
  passes a limit (`corrosion_report.json`). Example: `contact-corrosion`.
- `xray_anode_heat_v1`: an `xray_anode_heat` case, the heat in an X-ray tube's anode over a list
  of exposures. A place of a turning anode's track rises while the focal spot passes it as a
  surface under a steady flux does; the track's mean flux spreads through the disc's cross-section
  (finite volumes over radius and depth, layers of tungsten, molybdenum, graphite or copper,
  implicit steps) and leaves by radiation and the bearing to a housing of one temperature with its
  cooler. A fixed anode is the same disc with the spot at its centre. Reported: the focal spot's,
  the track's, the anode's and the housing's temperature and the heat held over time, where a
  limit is passed, the anode's heat capacity in joules and heat units, the time it takes to lose
  half its heat, a rating chart (power against exposure time) and the cross-section's temperatures
  at the hottest moment (`anode_report.json`). Example: `xray-anode-heat`.
- A run's manifest now repeats the empty lists and tables of an acoustic, optical or vibration
  case. They were left out, so SolidCraft took the case for a changed one and refused the results.
- `modes.vti` starts with the mode shapes and ends with the body numbers, so a plot opens on mode 1.
- `antenna_fdtd3d_v1`: an `antenna_fdtd3d` case, Maxwell's equations in three dimensions around
  closed triangle bodies, each a metal or a lossy dielectric. The grid follows the bodies: thin
  metal is a sheet or a wire, cells are finer at its edges and across thin layers, and absorbing
  layers (convolutional PML) end the open space. Up to eight ports, each a source with a
  resistance, give the scattering parameters (also as a Touchstone file); the fields around the
  bodies give gain, directivity, efficiency, the field strength at a distance and the heat in
  each body. Checked against a half-wave dipole's radiation resistance and gain, a patch
  antenna's resonance and power balance, and a matched microstrip line's delay
  (`tests/antenna3d.rs`). Curved surfaces are staircases and materials do not change with
  frequency. Example: `patch-antenna`.
- `acoustic_fdtd3d_v1`: an `acoustic_fdtd3d` case, sound in air in three dimensions around and
  inside solid bodies (closed triangle surfaces, rasterised by cell centre). Pressure at cell
  centres and velocity on cell faces of a grid of cubes, at most 64³ cells, stepped explicitly at
  a whole sample rate under the grid's stable step. The bodies' walls and the domain's sides are
  walls of an impedance: rigid, absorbing a fraction of the energy (`wall_absorption`,
  `body_absorption`) or, for the sides unless named in `rigid_sides`, the air's own impedance,
  which lets sound meeting them head-on leave. Sources are point monopoles whose free-field level
  one metre away is their `level_db`, sending a tone, band noise, a pulse or a sweep;
  microphones record the pressure between the air cells around them. The run writes
  `microphones.csv`, `acoustics_report.json` (per microphone rms, SPL, dB(A), peak, a spectrum,
  third-octave bands and the strongest tones; the loudest points of the field, away from the
  sources) and the level of every cell as VTK image data (`acoustics.vti`, and
  `acoustics_bands.vti` with the level at up to four `map_frequencies_hz`). The grid resolves sound
  up to a tenth of a wavelength per cell; the report names that frequency. A source's level one
  metre away is within 1 dB in free field and a closed box's first mode is within 2% of
  c / 2L (`tests/acoustic3d.rs`). Example: `acoustic-room`.
- Sound on a graphics card (`gpu_acoustic_kspace2d_v1`) no longer uses the card's own sine and
  cosine, which are coarse on Intel graphics: in a 3000-step test its error
  against the processor's double precision fell from 0.4% of the peak to 0.0003% there, and from
  0.01% to 0.0003% on NVIDIA cards.
- Airflow on graphics cards can be shared between several: `gpu.devices` lists them (`["all"]` for
  every one), or `CFD_SOLVE_GPU=V100,1050`. Each computes a slab of the lattice sized by its
  measured speed, layers move between cards while the run goes on, and a card too slow to help is
  left out. `gpu_lattice.json` tells each card's share. On one card model the result is the same
  bit for bit, however it is split.
- `cfd-solve cards --json --speed` measures each card for airflow and sound.
- `cfd-solve cards [--json]` lists the graphics cards this build can run on. `CFD_SOLVE_GPU` (or a
  case's `device`) also takes `#` and a card's number in that list, which tells two cards of one
  model apart.
- `structural_modal3d_v1`: a `structural_modal3d` case, the natural frequencies and mode shapes
  of solid bodies such as a casing's walls. The bodies are rasterised on a cubic grid; every solid
  cell is an eight-node brick with incompatible (bubble) modes, condensed, so a wall one cell thick
  still bends close to its true stiffness. Touching bodies share nodes and are bonded. Supports
  hold every node of a body or inside a box. The stiffness, shifted by the consistent mass, is
  factored exactly by a sparse Cholesky factorisation in nested-dissection order, and subspace
  iteration with Rayleigh–Ritz finds the lowest modes; rigid-body modes are counted and left out.
  With forces and probes the run gives the frequency response by modal superposition with modal
  damping, and each probe's peaks with their Q. The run writes `modal_report.json`, `modes.vti`
  and `frf.json`. A cantilever bar bends within 3% of Euler–Bernoulli with 61.3% of its mass in
  its first mode, a free bar shows six rigid modes and bends within 4% of the free-free
  frequency, a strip one cell thick flaps between the beam and the plate frequency, and a tip
  force's response starts at the static deflection within 5% and peaks with Q = 1 / (2ζ) within
  10%. Example `casing-modes`: an aluminium box on four rubber feet.
- `optics_raytrace3d_v1`: an `optics_raytrace3d` case, light among solid bodies in three
  dimensions by Monte Carlo ray tracing, for LED lighting, reflectors, lenses and infrared light
  curtains. Each body (a closed triangle surface) has a surface: absorbing, a mirror, a diffuse
  (Lambertian) reflector, or a clear material of a refractive index, reflecting and transmitting
  by Fresnel's equations for unpolarised light, with optional bulk absorption. Sources emit a
  `cos^m` pattern about an axis set by its half-intensity angle (60 degrees is Lambertian), from a
  point or a disc, with an optional luminous efficacy for photometric results. Receivers are
  discs with a field of view that count the power from each source; detector planes count
  irradiance (and illuminance) on a grid; light leaving the scene gives the far-field intensity,
  the beam angle and the field angle. With `test_objects`, a second trace without them gives each
  receiver's clear-path power, and a receiver whose paired source delivers less than
  `switch_fraction` of it is blocked. The run writes `optics_report.json` (energy balance,
  per-body absorbed power, receivers with crosstalk, detector statistics, far field),
  `detectors.json` (the grids) and `ray_paths.json` (sample rays for display). Fixed seeds in
  fixed chunks of rays give the same numbers on any number of threads. A Lambertian source's
  on-axis irradiance is within 6% of P / (π d²) and its beam angle within 4 degrees of 120, a
  mirror returns its reflectance, a glass slab transmits within 0.5% of (1 - R) / (1 + R), rays
  bend by Snell's law within 0.2 degrees, light trapped in a clear cube matches the
  total-internal-reflection condition, and a rod breaks the beam it stands in
  (`tests/raytrace3d.rs`). Example: `light-curtain`.
- `cfd-solve suite DIRECTORY --out DIRECTORY` runs every case file of a folder, each in a
  process of its own and into a folder of its own, and writes `suite_report.json`: per case the
  solver, where it ran, whether it finished (and what it said if not), the time and the most
  memory it held. `examples/ct-scanner/` is such a folder: 51 cases that take a CT scanner
  through every solver (its README lists them), three of them the gantry's air exported from
  SolidCraft and run on the card.
- On the card, a solid that stands while its surface turns (a `rotating_regions` entry without
  `motion`) moves the air along its faces only. What of the surface's velocity pointed through
  a staircase face pushed air into one side of the solid and out of the other; in a gap a few
  lattice cells wide that never settled, and a finely refined gantry diverged.
- `spice_circuit`: a fixed-step transient holds a Newton iteration to half a volt only where a
  device is nonlinear, as the operating point always did. A linear circuit of hundreds of volts
  failed with "did not converge" at its source's first step. (A nonlinear one of hundreds of
  volts still does: junction voltages are not yet limited apart from the nodes'.)
- `thmc_column1d` refuses a time step too long for its cells (its step is explicit), naming
  the longest that holds; it used to run on and fail at writing values that are not numbers.
- `gpu_lattice_local_mesh_v1` (with the `gpu` feature): `mesh.coordinates` with `gpu`. The card
  keeps one lattice of cubes, `refine` times finer than the grid's smallest cell everywhere, so
  a larger grid cell holds more lattice cells; a grid's node planes lie on the lattice planes
  nearest them. Heat, goals and dust stay on the grid's own uneven cells, fed the lattice's
  flow through each of their faces, and heat that drives the flow lifts each lattice cell by
  the grid cell it lies in. Fields are written on the grid's cells (each split evenly by
  `output_refine`). A channel refined towards its walls develops the parabola to 3% of its
  peak; a chip's temperature rise there is 0.5% from the processor's; de Vahl Davis's cavity
  refined towards its warm and cool walls gives Nusselt 1.124 for 1.118.
- `gpu_acoustic_kspace2d_v1` (with the `gpu` feature): an `acoustic_kspace2d` case with `gpu`
  {`device`} runs on a graphics card, in single precision. A step is four Fourier transforms on
  the card, each a pass per stage (two real fields share one complex transform), with the
  field updates between them; the sensors' pressures are kept on the card and read at the end.
  The files are the processor's (`acoustic.vtu`, `sensor_NNN.csv`) and `gpu_acoustic.json`.
  Pressure, velocity and sensors agree with the processor's to 1 part in 10 000 over 300
  steps. A Tesla V100 steps 16.8 million cells 330 million cell-steps a second; the processor
  solver does 2 million.
- `gpu_maxwell3d_v1` (with the `gpu` feature): a `maxwell3d` case with `gpu` {`device`,
  `fields`} runs on a graphics card, in single precision. The fields are stepped in place on
  the card, 32 bytes a cell; each step's energy and probe values are summed and kept there and
  read once at the end, so the files are the processor's: `energy.csv`, `probes.csv`,
  `fields.vtu` (not written with `fields` false, for grids too large to keep as a file) and
  `gpu_maxwell.json` with the card and the speed. Energy, probes and fields agree with the
  processor's to 1 part in 10 000 over 150 steps. A Tesla V100 steps 57 million cells 6 400
  million cell-steps a second, the energy summed with the electric field's step; the processor
  solver does 48 million.
- `gpu_lattice_faces_v1` (with the `gpu` feature): `face_conditions` with `gpu`. A patch on a
  body's face that has a velocity or a fixed pressure makes inlets or openings of the body's
  lattice cells behind the face, each taking what it cannot know from the air cell beside it; a
  wall patch stays the wall it is, and goals read it on the grid. Slip on a body's face is
  refused, and so is air through a body's face with `thermal` (as on the processor) or cut cells.
- `gpu_lattice_turning_v1` and `gpu_lattice_motion_v1` (with the `gpu` feature): with `gpu`, a
  rotating region's `motion` `turning` turns its `parts` through the lattice, and
  `motion_frames` keeps its frames for playback. The parts are marked on the lattice where they
  stand at the start; each step every lattice cell of the region looks up, turned back by the
  angle so far, what stood there: a body fills the cell by the share of it that it covers and
  turns that share of the flow back as off a wall moving with it (Noble and Torczynski 1998), so
  its surface moves smoothly and not cell by cell; a porous block resists the air moving past
  it. Bodies thinner than a grid cell (`lumped`) turn too. Not with `thermal`, `dust` or cut
  cells; goals do not stop such a run early.
- `gpu_lattice_cut_cells_v1` (with the `gpu` feature): `cut_cells` with `gpu`. A lattice cell a
  body's surface crosses keeps its air: the share of it the bodies fill is measured on up to
  4 × 4 × 4 points, and that share of what streams through the cell is turned back as off a wall
  at rest (Noble and Torczynski 1998), so a wall lies where the surface is and not on a cell's
  edge. The pressure's fall over a plate whose top lies 0.3 of a cell inside one is 0.9% from
  what the true height asks, against 7.1% for the staircase. Heat, goals and dust keep the
  grid's whole cells, so cut cells go with them here. Not with rotating regions.
- `gpu_lattice_dust_v1` (with the `gpu` feature): `dust` with `gpu`. After the run the dust is
  followed as in the finite-volume run, through the lattice's flow averaged over the second half
  of the run, each grid cell the mean of its lattice cells (and through the run's temperatures,
  with `thermal`). Not with rotating regions, as on the processor.
- `gpu_lattice_goals_v1` (with the `gpu` feature): `goals` and `goal_control` with `gpu`. The
  goals are the finite-volume run's, read on the case's grid of fluid cells: each cell the mean
  of its lattice cells, each face the lattice's flow through it, both averaged over eight looks
  between two evaluations, so the lattice's sound waves do not pass for change. A goal's step
  counts the case's own time steps. Without `thermal.buoyancy`, temperatures are solved anew at
  each evaluation, and the last evaluation reads the run's reports. A heated channel's goals
  agree with the processor's: flow out 0.9%, mean speed 0.9%, chip's rise 1.4%, inlet pressure
  2.3%. Pressures settle more slowly than on the processor.
- `gpu_lattice_buoyancy_v1` (with the `gpu` feature): `thermal.buoyancy` with `gpu`. The energy
  equation on the case's grid takes a step every `config.dt` (at least 20 lattice steps, at most
  4000 steps a run) with the lattice's flow of that moment through each grid face, and every
  lattice cell is lifted by its grid cell's temperature (Boussinesq) until the next. Flow frames
  carry `temperature_k`. de Vahl Davis's cavity at Rayleigh number 1000 gives a Nusselt number
  of 1.100 on a 32 × 32 lattice (benchmark 1.118). Without `gpu.reference_speed_m_per_s` the
  lattice's speed scale allows for a 30 K rise over the domain's longest side.
- `gpu_lattice_heat_v1` (with the `gpu` feature): a case with `gpu` and `thermal` solves its heat
  after the flow, as the finite-volume run does: the steady conjugate energy equation on the
  case's grid, with every `thermal` member (devices, face sources, partial cells, porous
  `power_w`), fed the lattice's flow through each grid face, averaged over the second half of
  the run from up to 32 read-backs. The same `thermal.vtu`, `thermal_report.json` and
  `thermal_components.csv` are written. A chip in a channel comes out 1% from the
  finite-volume run's temperature.
- `gpu_lattice_flow_v1`, cargo feature `gpu`, optional `gpu` on `collocated_flow3d`: the flow runs
  on a graphics card instead of the finite-volume solver, as a lattice Boltzmann method on a
  lattice `gpu.refine` (1 to 16) times finer than the case's grid along each axis: D3Q19, a
  regularised collision with a Smagorinsky eddy viscosity, forces by Guo's scheme, halfway
  bounce-back at solids (moving where a solid turns with a rotating region), slip sides
  mirrored, and inlets and openings completed from the cell inward. Obstacles, surface bodies,
  the fan on a side, internal fans with their curves and swirl, porous blocks and rotating
  regions are taken from the case. The card is reached through Vulkan (wgpu); `gpu.device` or
  the environment's `CFD_SOLVE_GPU` names it, else the discrete card with the most memory is
  used. The same field files are written, on the case's grid or `gpu.output_refine` times
  finer, with `gpu_lattice.json` (lattice, step, relaxation time, speed in million cell updates
  a second). Heat, goals, dust, cut cells, face conditions, locally refined grids and parts
  moving through the grid are refused by name. The lattice is cubes `refine` times smaller
  than the grid's smallest cell side, laid over the domain by position, so the grid's cells need
  not be cubes; it must be uniform along each axis. On a Tesla V100
  a 1.8 million cell lattice runs at about 630 million cell updates a second. Developed channel
  flow matches the parabola and its pressure fall within 3 % and 6 %; no other physical
  validation is established.

- `internal_fan_swirl_v1`, `internal_fans[].rpm`: an internal fan given its speed also turns
  the air it moves, the way it turns. By Euler's turbomachine relation the swirl it leaves at
  radius r is Δp / (ρ ω r), at most the blade speed ω r, given over the block's length to the
  air crossing it at its axial speed; near the axis r is held at a quarter of the block's
  half-width. The flow through the fan still follows its curve. `internal_fans.json` reports
  each fan's `rpm` and its `swirl_m_per_s_at_mid_radius`.
- A running time series writes `progress.json` in its output directory: the step, the step count, the simulated and wall time and each goal's latest value, for a watching app's run monitor. It is removed when the series finishes.
- `multigrid_pressure_v1`, `config.pressure_preconditioner` `multigrid`: conjugate gradients on
  the pressure equation preconditioned by an aggregation multigrid V-cycle (cells grouped with
  their strongly coupled neighbours, level by level, Gauss-Seidel sweeps). About ten times fewer
  iterations than `jacobi` on a study's grid, and the count hardly grows with the grid; should a
  solve not converge, it is solved again with `jacobi`. The hierarchy is built once for the
  correctors of a step.
- Faster flow steps without changing results: face interpolation weights are kept with the
  mesh instead of being recomputed on every visit, the per-face checks no longer format a
  message unless they fail, and with `parallel` the pressure operator and the least-squares
  gradient run on several threads (each cell on its own, so any number of threads gives the
  same result).
- Faster set-up and output for a flow case with surface bodies, same results: the plates of
  lumped bodies are found once per layout instead of three times, their triangles are binned
  in one flat list sized to the body, the mesh report lays the solids out once instead of
  twice, and VTU arrays write each number as the shortest text that reads back as the same
  value (exact, and about a fifth smaller than seventeen fixed digits). A one-step study of
  29 000 cells with six bodies goes from 0.80 s to 0.57 s on one thread.
- `turning_parts_v1`, optional `motion: "turning"` and `parts` on a rotating region: the named
  surface bodies and porous blocks move through the grid step by step instead of standing still
  in a turning frame. Each step turns a body's triangles to Ω·t and holds the cells inside the
  turned surface at Ω×r by a strong implicit drag; a turned porous block keeps its drag on the
  air's velocity relative to it. The flow is the transient one, with the wakes the parts shed
  into the still air around them. A lumped part (a plate thinner than a cell) cannot step
  through the grid: it stays and its walls move at Ω×r, exact for a disc round about the axis.
  Not with `thermal` or cut cells yet.
- `les_v1`, optional `turbulence` ({`model`: `smagorinsky` | `wale` | `mixing_length`, constants})
  on `collocated_flow3d`: an eddy viscosity from the resolved velocity every step, added to the
  molecular one in momentum diffusion; field files gain `eddy_viscosity_m2_per_s`.
- `bounded_convection_v1`, optional `config.bounded_convection`: second-order momentum
  convection by deferred correction, the upwind cell's value extrapolated to the face along its
  gradient and held between the two cells' values. Upwind alone smears a vortex out within a few
  cells.
- `motion_frames_v1`, optional `motion_frames` {`from_step`, `every_steps`, `fields`}: a compact
  series of frames for playback, `flow_motion.json`, the chosen cell fields as 16-bit integers of
  each frame's own scale, base64 encoded, in the cell order of the run's field files. At most
  400 frames.
- `rotating_rings_v1`, optional `radii` [inner, outer] (m) on a rotating region: only the cells
  of the region's block whose centre lies that far from the axis turn, so a ring of a rotor
  (a scanner's gantry, a drum) turns while the still bore inside it and the housing around it
  stay at rest. Without `radii` the whole block turns, as before.
- `closed_air_fill_v1`, optional `mesh.open_sides`: the sides of the domain that open to the
  outside. Air the solids close off from all of them, whatever its size (the air of a bore
  through a closed housing), is filled with the solid next to it and listed under
  `sealed_pockets_filled` in the mesh report, instead of refusing the case as a second fluid
  region. A configured closed side whose air was all filled is then simply wall.
- `skip_initial_frame_v1`, optional `skip_initial_frame` on `collocated_flow3d`: no field file
  for step 0, the starting state. Near the cell limit a frame is some 7 MB, so a run of the start
  and the end with heat came to over 20 MB; without the start it keeps under 16 MiB.
- `large_solid_grids_v1`: a `collocated_flow3d` grid with obstacles or surface bodies may have up
  to 2 097 152 cells (it was 32 768), for a detailed device's case run on its own; the app keeps
  its own 32 768.
- `porous_heat_v1`, optional `power_w` on a porous block: heat given to the air in its cells, by
  volume, for a finned heat exchanger (an oil cooler) whose fins are finer than the grid. Needs
  `thermal`. A porous block in a rotating region now resists the air's motion relative to the
  turning frame, −β(U − Ω×r), so fins that turn with a rotor drag its air along.
- 0.19.0: `dust_deposition_v1`, opt-in `dust` on `collocated_flow3d`: size classes of dust followed
  through the settled flow to where they deposit (drag with slip correction, gravity,
  thermophoresis, Brownian motion), released with the inflow, where air crosses into a box, or
  through the fluid; `dust_deposition.json` and `dust_deposits.csv`. Lumped bodies close the grid
  faces their surface crosses also where they hold cells, and small sealed fluid pockets are
  filled with the solid around them; a disconnected-fluid refusal names each region's size and
  place. The lumped plates' search bins triangles by their shadow, so closing a case of 20 000
  triangles takes seconds instead of minutes (results unchanged).
- `results_only_v1`, opt-in `results_only` on `collocated_flow3d`: the run writes its results
  (reports, goals, dust) and no field files (`*.vtu`, `*.pvd`, `thermal.vtu`), a few MiB instead of
  tens, for runs that are added up rather than looked at, such as a climate's conditions.
- `solid_max_temperature` and `solid_mean_temperature` goals on a lumped body read the cells its
  volume lies in, as its component-table row does. They read no cells and gave NaN, which failed
  the run when the goals were written (any study with a goal on a part thinner than a cell).
- `acoustic_kspace2d` (`KSpaceAcoustic2D::initialize_pressure`): the velocity starts half a step
  back, at (Δt/2)·∇p₀/ρ₀ with the k-space gradient, instead of at zero, so the first step is
  second-order like the rest. With the k-space correction a single wave in a uniform medium is
  now exact at any stable step, and a Gaussian pulse matches the 2-D wave's exact solution to
  1e-11 at a Courant number of 0.3 (it was 3 % low).
- `tcad_diode1d` (`SemiconductorDevice1D`): Gummel's Poisson step lets the carriers follow the
  potential at fixed quasi-Fermi levels, solved by damped Newton iterations, instead of holding
  them fixed. Holding them fixed diverged once a device was many Debye lengths long (a junction
  over 2 µm failed with a singular system); any length now converges, equilibrium in two
  iterations. Equilibrium no longer uses `under_relaxation`, and the diode case takes full
  steps (`under_relaxation` 1) to a relative change of 1e-10. A junction's capacitance reads
  the charge between the left contact and the junction rather than the field at the contact,
  which stays near zero behind a neutral region; reverse-bias capacitance now matches the
  depletion formula.
- `phase_field_fracture1d`: the ends of the bar have a zero damage gradient. The damage update
  counted an end cell's own damage as its missing neighbour without counting that neighbour in
  the diagonal, so the ends' damage jumped to 1 at once and the bar's peak force came out 4 to 6 %
  low. A bar with no notch now damages evenly and peaks at the AT2 model's
  σ_c = (3√3/16)·√(E·G_c/ℓ). The bar's strain is held even, so its damage nears 1 only as the
  strain grows without bound; the example's notched bar ends at 0.56.
- 0.18.0: `scaled_momentum_v1`, opt-in `config.scaled_momentum`: momentum components are solved
  with their right-hand side scaled to an rms of 1, so small, slow cases (millimetre cells,
  centimetres per second) no longer stop solving in their first steps under the linear
  solvers' absolute floor.
- 0.17.0: `partial_cells_v1`, opt-in `thermal.partial_cells`: every cell is measured on a lattice
  up to 8 times finer per axis, and the energy equation takes it for what it holds. A part's
  power and heat capacity go by its solid volume, so its total power is exact and its power
  density does not depend on the cells' sizes (before, power went evenly into its cells, so on a
  locally refined grid the small cells got more per volume). A cell holding more than one
  material conducts, along each axis, at the mean of its sub-cells in series columns and in
  series layers. A surface body may be `lumped`: it then may enclose no cell centre, does not
  block the flow, and with partial cells its power goes into the cells its volume lies in, which
  its temperature is read from. The grid faces a lumped body crosses between two fluid cells are its
  walls in the flow, on both sides: a plate thinner than a cell blocks it (`case::partial`,
  `obstacles::plate_faces`, `tests/partial_cells.rs`).
- 0.16.0: `goals_v3`, global flow goals: the fluid's largest and mean speed and its largest,
  smallest and mean static pressure (`tests/goals.rs`).
- 0.15.0: `face_heat_sources_v1`, power released on part of a surface body
  (`thermal.face_sources`), and conjugate heat transfer with closed body face conditions
  (`tests/body_face_conditions.rs`).
- 0.14.0: `cut_cells_v1`, opt-in `cut_cells` for surface bodies: cells keep their fluid part, grid
  faces their open part, and a closing wall face, measured on a finer lattice; small cells merge
  (`case::cut_cells`, `tests/cut_cells.rs`).
- 0.13.0: `body_face_conditions_v1`, boundary patches on parts of surface bodies
  (`face_conditions`), assigned face by face from the nearest body triangle. A face of a body
  inside the domain can then carry an inlet or outlet (`tests/body_face_conditions.rs`).
- 0.12.0: `internal_fans_v1`, internal fans as actuator blocks that follow a pressure-flow
  curve, with the flow measured from face fluxes (`case::internal_fan`). They are exact
  against a fixed back-pressure (`tests/internal_fans.rs`).
- 0.12.0: `balanced_body_force_v1`, opt-in `config.balanced_body_force`. It is a balanced-force
  pressure and body-force coupling with a least-squares face reconstruction, so a force jump
  causes no checkerboarding. The rotating-region solid-body test is now exact. The default is
  unchanged.

- 0.11.0: `rotating_regions_v1`, multiple reference frame rotating regions for
  `collocated_flow3d` (`case::rotating`, `CollocatedIncompressible::set_convective_flux_offset`,
  `convective_flux`). Solid-body rotation to 0.49 % of ΩR on 16² cells, pressure curvature
  to 0.01 %; a rotor drags the fluid both ways symmetrically (`tests/rotating.rs`).
- 0.11.0: `piso_neighbour_update_v1`, opt-in `config.piso_neighbour_update`: PISO correctors
  rebuild H(u)/a_P and the pressure tolerance is relative to the flux scale. Lifts the
  diffusion-number limit of about 0.3 of the C++-parity correctors
  (`tests/piso_neighbour_update.rs`). The default is unchanged.
- 0.11.0: surface-body voxelization evaluates each triangle edge with its endpoints in a fixed
  order. A cell centre on an edge shared by two triangles was counted by both or by neither,
  because the two triangles rounded the edge test differently. That left streaks of wrong
  cells along x: 619 cells against an exact 540 for a prism split through cell centres
  (`tests/body_voxels.rs`, checked against the generalized winding number).

- 0.10.0: `transferred_bc_v1`, per-face boundary profiles (`FaceProfiles`,
  `boundary_*_values_with`, `rhie_chow_face_flux_with`,
  `CollocatedIncompressible::set_face_profiles`) and the case field `transferred`. A child
  channel fed from its parent's run matches the parent to 1.7 % of the inflow speed, against 41 % with a
  uniform inlet (`tests/transferred.rs`).
- 0.9.0: `local_mesh_v1`, explicit rectilinear node coordinates for `collocated_flow3d`
  (`make_rectilinear_hexa_mesh`, `VtuMesh::rectilinear_cells`). Porous zones, surface-body
  voxelization, the body volume report, heat-pipe lengths, the diffusion-number metric and
  `thermal.vtu` follow graded cells. See `tests/local_mesh.rs`.
- 0.8.0: added `thermal_devices_v1` (contact resistance, two-resistor junction, heat pipe,
  thermoelectric cooler on conjugate-heat solids) and `goals_v2` (global, point and equation
  goals). See the README section and `tests/thermal_devices.rs`.
- 0.7.0: added 27 `cfd-solve` case types with embedded examples and the
  `domain_cases_v1` capability: `spice_circuit`, `tcad_diode1d`, `battery_cell`,
  `wire_antenna`, `maxwell3d`, `edge_cavity3d`, `pdn_ir_drop`, `galvanic_corrosion`,
  `elasticity2d`, `bar_modes1d`, `j2_uniaxial`, `phase_field_fracture1d`,
  `cosserat_cantilever`, `dem_granular`, `pic_two_stream1d`, `particle_transport_slab`,
  `pennes_bioheat2d`, `joule_heating2d`, `cahn_hilliard1d`, `dg_advection1d`,
  `landau_damping1d`, `lennard_jones_md1d`, `photonic_waveguide`, `thmc_column1d`,
  `power_network`, `multiphase_box` and `spray_injection`.
  `tests/domain_cases.rs` checks them against closed forms and conservation laws. The
  antenna case uses a Harrington pulse-basis moment method written for it, because the
  ported upstream Pocklington reference gives an unreliable feed reactance. See
  `docs/DOMAIN_CASES.md`.
- Ported the upstream `cfd/multiphysics` group (13 units): field registry with SI unit signatures,
  conservative 1-D remap and face-flux-to-cell-rate transfer, FEM/FVM/structured projections,
  partitioned fixed-point coupling with Aitken relaxation, block-coupled GMRES systems, staged
  pipelines, conjugate interface flux, electrochemical heat, axial optical deformation, lumped
  porous electro-thermal flow, EM/circuit port iteration, Pennes bioheat with SAR averaging and
  feedback, and one-way Joule heating. Also ported `fem/electromagnetics2d`
  (Electrostatics2D, DcConduction2D).
- Ported six FVM reacting/multiphase units: `species_transport` (MultiSpeciesTransport),
  `reacting` (reacting_cell_sources over a kinetics network), `premixed_flame1d` (Fisher-KPP
  progress-variable flame with stability-bounded explicit stepping), `flame_models` (premixed and
  non-premixed interfaces), `soot_radiation` (one-equation soot with optically thin radiation) and
  `vof` (bounded compressive VOF, CSF surface tension, contact-angle wall normal).
- Ported the remaining nine FVM solver units: `particles` (Stokes-drag cloud with two-way source,
  Saffman lift, virtual mass, collision, coalescence, Weber breakup, D^2 evaporation, volume
  fraction), `particle_interactions` (cell-linked deterministic collision/coalescence/breakup),
  `dense_particle_rheology` (hindered drag with regularised mu(I)), `spray` (injected parcels with
  drag, evaporation and latent heat), `euler_euler` (two-fluid transport with interphase drag),
  `projection2d` and `incompressible2d` (periodic staggered projection and Navier-Stokes),
  `thin_film` (capillary lubrication film) and `compressible_vof` (barotropic two-phase VOF).
  The upstream matrix-free CG (`core/conjugate_gradient`) is now `matrix_free_conjugate_gradient`.
- Ported the LBM CPU units: lattice descriptors (D2Q9 in-place, D3Q19, D3Q27), momentum-exchange
  and Darcy-Forchheimer diagnostics, surface voxelization with rigid transforms, regularized /
  cumulant / MRT D2Q9 collisions, D2Q5 passive scalar, 3-D VOF free surface, immersed-boundary
  point particles, visualization writers (legacy VTK, live JSON, PGM, offline HTML viewer,
  vorticity, Q-criterion, streamlines), Esoteric-Pull in-place streaming with solids, local
  forcing and Smagorinsky LES, two-lattice BGK/TRT pull, 16-bit compressed populations (half,
  bfloat16, shifted half, packed int16) and f32/f64 precision-generic pull. `io` gains OBJ and
  ASCII STL triangle-surface readers. The SYCL and distributed LBM variants remain unported.
- Ported the FEM solver group (Brinkman, penalty and mixed Stokes, thermoelastic block, SUPG/DG
  stabilization, Newmark dynamic bar, time-harmonic eddy currents, Darcy, axisymmetric
  elasticity, nonlinear magnetostatics with B-H curves, coils and Maxwell stress, cubic nonlinear
  Poisson), Green-Lagrange kinematics, phase-change enthalpy, the shared material record
  (`physics`), nodal DG (`dg`), Vlasov and Vlasov-Poisson (`kinetic`), 1-D molecular dynamics
  (`atomistics`) and acoustic post-processing.
- Ported the hybrid DAE graph, power flow (two-bus, multi-bus with continuation, swing
  transients, dispatch), the workflow runner, acoustic coupling, porous THMC / Allen-Cahn /
  fractured networks / Cahn-Hilliard with CALPHAD tables, aqueous acid speciation and the
  electrochemistry group (kinetics, corrosion models, corrosion cell, mixed potential, implicit
  electrode cell, 1-D and PolyMesh Nernst-Planck with electroneutral and Poisson potentials).
- Ported the remaining chemistry units (reaction paths, well-stirred reactor networks, the
  monolithic speciation block, NASA-7/Shomate thermodynamics, Pitzer/Davies/SIT activity models,
  binary Gibbs minimization, sorption, and PHREEQC/Cantera-YAML readers) and `fem/adaptivity`
  (residual estimator, Dorfler marking, conforming longest-edge refinement).
- Ported the twelve remaining optics units: spot diagrams and ray fans, 1-D Fraunhofer/PSF/MTF,
  Zernike fitting, birefringence, Kerr polarization, rigid transforms, field/wavelength/aperture
  models, polynomial freeform surfaces, ZMX/SEQ/LEN interchange, JSON serialization, a
  non-sequential plane scene with ghost ranking, and optimization (coordinate descent,
  differential evolution, sensitivities, Monte-Carlo tolerancing). `core::Mt19937_64` and
  `core::StdNormal` reproduce GCC libstdc++ random sequences bit for bit, so seeded runs match
  upstream.
- Library code no longer contains `unwrap`, `expect`, `panic!` or `unreachable!`: dual-number
  division follows IEEE semantics (use `checked_div` for an error), boundary faces without a patch
  and zero-corrector PIMPLE/SIMPLE calls return errors, and `Vec3::component` yields NaN for an
  out-of-range axis.
- Ported the CPU FDTD group: 3-D Cartesian Yee (PEC/PMC, anisotropy) with a byte-identical VTK
  writer, axisymmetric TM and multigrid levels, time/DFT monitors, 1-D wave ports and
  S-parameters, NF2FF, 1 g / 10 g SAR, multiconductor lines and EMC helpers. `physics::apply_to_fdtd`
  completes the material bridge. HDF5/XDMF output reports `Unsupported` because no HDF5 library
  is linked.
- Ported `rf/nport` (N-port Z/S and power-wave conversions, Touchstone SnP I/O, stability,
  gain, noise and load-pull, passivity, causality, adaptive sweeps, rational fitting, mixed mode,
  L-match), `rf/peec` with SPICE export, `rf/conductor_models` and `rf/modal_elements`. An
  upstream defect in the finite-ground Fresnel formula is kept for parity and documented; the
  new `fresnel_ground_reflection` gives the physical coefficients.
- Ported the `cfd/em` group: rectangular waveguide ports, multiconductor cables and shield
  transfer, GSTC metasurfaces, 1-D driven and cavity solves, signal/power integrity (eye, decap
  optimisation, PDN IR drop, pulses), Nedelec edge elements in 2-D and 3-D with ports, Thevenin
  and resonator Q, face-jump adaptivity with conforming Tet4 refinement, and photonic band and
  waveguide modes. `core::erf`/`erfc` add pure-Rust error functions.
- Ported the remaining core runtime units (backend selection, rayon-backed parallel helpers,
  slab decomposition, transfer stats, distributed CSR partitions and owner-routed assembly,
  mixed-precision refinement, profiler, scratch arena, SIMD packs, SoA fields, task graphs, Tri3
  mesh partitioning, distributed reverse AD, AMG adapter, kernel-tuning database) and
  `distributed/repartition`. NUMA placement, aligned allocation and the SYCL CSR facade are
  partial: thread binding and custom alignment need `unsafe`, and SYCL is replaced by a CPU
  reference.
- Ported the remaining CPU fvm units: octree hexahedral AMR with balanced refinement and
  coarsening, conservative remap and an adapt step, ideal-gas mixture thermo, dimensioned
  fields and time histories, rigid/ALE mesh motion, and Morton reordering.
- Ported `io/checkpoint` (binary restart files), the OpenFOAM polyMesh and field reader/writers
  and the XDMF mesh contract. The FVM HDF5 checkpoint validates its inputs and reports
  `Unsupported` because no HDF5 library is linked.
- `battery`: lithium-ion particles, SPM/SPMe with degradation and thermal, drive cycles and EIS; pseudo-2D Doyle-Fuller-Newman; balanced series packs; 3-D voxel conduction with electrothermal pack coupling. Matches upstream values; steps are transactional.
- `rf` MoM and antennas: thin-wire MoM with junctions, ground, loads and multiport S; RWG surface EFIE with far field; dielectric SIE and Helmholtz treecode; physical optics and SBR; dipole, array, polarization, match and optimizer utilities. Matches upstream values.
- `tcad`: 1-D Scharfetter-Gummel drift-diffusion device (equilibrium, DC, IV, transient, small-signal, C-V, Schottky and gate contacts), Fermi-Dirac statistics, MOS capacitor, long-channel MOSFET, diffusion-derived BJT, IGBT, Gummel-Poon, MOS level 2/3, VDMOS, hysteretic core and SPICE-ready static evaluators. Matches upstream values including Gummel iteration counts.
- `mechanics`: Neo-Hookean and J2 constitutive updates, objective finite-strain J2 with calibration audit, total-Lagrangian Tet4/Tri3 elements, nonlinear and peridynamic bars, penalty impact, meshfree neighbor graphs with halos, phase-field fracture and its coupled operator, and stable Cosserat rods (with the exact upstream multibody vector/quaternion helpers). Matches upstream values.
- `multibody`: exact vector/quaternion helpers, rigid bodies, joints and motors, three broad phases, sphere/plane/mesh and GJK/EPA contact, penalty/Hertz-Mindlin/impulse laws, bonded particles, rigid-body and DEM systems, implicit generalized-alpha integration, articulated trees, flexible-body interfaces, resolved/unresolved CFD-DEM coupling and transport-agnostic distributed DEM. Matches upstream values; the BVH also reports pairs upstream drops. MPI/SYCL resident units map to these CPU references.
- `distributed` and LBM decomposition: Cartesian process grids, bricks and neighbors, halo SoA grids, lattice-selective halos, device assignment, an in-process 26-neighbor halo exchange, and brick-decomposed pull LBM with virtual full/selective exchange and checkpoints. MPI and SYCL resident units map to these CPU references (native_partial).
- `workflow`: case configs with unit validation, material database, provenance and the validation catalogue; factorial and Latin-hypercube campaigns with templated case folders, a TSV registry, native/Docker/Apptainer/Slurm command plans, a runtime doctor, local process launching and log parsing; file-based control directives and Slurm parsing; and multi-server deploy, supervision, controller and Docker scaffolds generated byte-identically to upstream. Generation only; nothing runs remotely.
- `circuit`: SPICE-class MNA simulator (linear, controlled, diode/MOS/BJT/JFET/switch, N-port lines, static/dynamic/electrothermal compact devices, behavioral sources) with DC homotopy, sparse GMRES, AC, sweeps, fixed and adaptive transient and noise; a SPICE reader with expressions, .FUNC, subcircuits, .INCLUDE/.LIB and .IC/.NODESET; S-parameter, sensitivity, distortion, Fourier/THD, Monte Carlo, pole/zero and PSS analyses; RAW files; OSDI/OpenVAF/ngspice seams. OSDI modules are inspected without loading them (native_partial).
- Added the `particle` module (pushers, Monte-Carlo collisions, 1-D/2-D/3-D PIC, 3-D domain exchange, nuclear cross sections and depletion, slab Monte Carlo, plasma chemistry, wakefields and condensed-history transport with dose scoring), ported from upstream `cfd/particle` and checked against `parity/goldens-particle.json`.
- Added `python` (safe counterparts of upstream `python/c_api.h`: version string and the triangle-mesh inline XDMF writer) and `io::write_xdmf_inline`, byte-compared with `parity/goldens-python.json`; the C ABI symbols themselves stay unported because they need `unsafe`.
- `tests/multiphysics.rs`, `tests/fvm_reacting.rs`, `tests/fvm_multiphase.rs`,
  `tests/lbm_extended.rs`, `tests/fem_batch.rs`, `tests/small_physics.rs`,
  `tests/power_workflow.rs`, `tests/porous_echem.rs`, `tests/chemistry_advanced.rs`,
  `tests/fem_adaptivity.rs`, `tests/optics_design.rs`, `tests/fdtd_extended.rs`, `tests/rf_network.rs`,
  `tests/em_extended.rs`, `tests/special_functions.rs`, `tests/core_runtime.rs`, `tests/fvm_amr.rs`, `tests/io_formats.rs`, `tests/battery.rs`, `tests/rf_mom.rs`, `tests/tcad.rs`, `tests/mechanics.rs`, `tests/multibody.rs`, `tests/distributed_halo.rs`, `tests/workflow.rs`, `tests/circuit.rs`, `tests/particle.rs` and `tests/python_api.rs` check closed forms, conservation and bounds.
  The `tests/upstream_*_parity.rs` files compare value by value against goldens printed by the
  `parity/oracle_*.cpp` drivers (multiphysics, fvm_reacting, fvm_particles, fvm_flow2d, lbm,
  lbm_pull, fem_batch, small, core_power, porous_echem, chemistry, fem_adaptivity, optics, stdrand, fdtd, rf, em, core_runtime, fvm_amr, io, battery, rf_mom, tcad, mechanics, multibody, distributed, lbm-dist, workflow, circuit, particle, python; the LBM file writers byte for byte), built
  locally against the pinned upstream revision.
- Coverage is now 252 native reference, 33 partial and 0 not ported, out of 285 public units.
  Every upstream `cfd/solvers/fvm` unit now has a native reference. The ported units are recorded
  in `parity/port-map.json`, and `scripts/update_coverage.py` regenerates `parity/status.json` and
  `docs/COVERAGE.md` from it.

## 0.6.0

- `natural_convection_v1`: an optional `thermal.buoyancy` makes the coupling two-way. The energy
  equation takes an implicit Euler step with every flow step, and the Boussinesq acceleration
  `-beta (T - T_ref) g` drives the next one. Solids may declare `density_kg_per_m3` and
  `specific_heat_j_per_kg_k`; without them, the fluid capacity stands in and is reported as pseudo.
- `goals_v1`: monitored goals with a windowed relative-change test and optional early stop.
  Kinds are patch volume flow, patch mean pressure, patch heat out, and solid maximum and mean
  temperature. Outputs are `goals.json` and `goals.csv`.
- `surface_bodies_v1`: closed triangle surfaces become solids by cell-centre winding numbers,
  with a tie rule, after watertightness and orientation checks. The mesh report gives
  represented versus true volume.
- The energy system is row-scaled, so its tolerance is in kelvin.
- The verify suite adds the de Vahl Davis Ra = 1e3 cavity (Nusselt number within 5% at 16x16).
- Flow runs report `max_viscous_diffusion_number`. The collocated PISO path is not reliable above
  about 0.25; keep it near 0.05.
- Example: `flow-electronics-enclosure-natural`. The CHT example now uses goals with early stop.

## 0.5.0

- Added `conjugate_heat_v1`: an optional `thermal` block on `collocated_flow3d` solves one steady energy
  equation on all background cells after the flow run. Fluid cells conduct and advect heat with the
  conservative solver fluxes (first-order upwind). Grid obstacles become solids with per-axis
  conductivity and uniformly distributed power. Interfaces use series conductance. The temperature
  rise above the inflow is the unknown, so a small flow continuity error is not a heat source.
  Outputs are `thermal.vtu`, `thermal_report.json` (energy balance per patch) and
  `thermal_components.csv` (pass/warn/fail against optional limits).
- Added `cfd-solve verify --out DIR`, an offline self-verification suite with six embedded checks.
- Added the `flow-electronics-enclosure-cht` example. Its values are illustrative.

## 0.4.0

- Added `fan_curve_v1`: an optional `fan` on `collocated_flow3d` drives one planar exterior patch from a
  manufacturer pressure-flow curve. The volume flow is not prescribed; after the measured system pressure
  settles, the flow moves to the curve's crossing with the measured resistance line. Static and total
  pressure conventions are explicit. The curve is never extrapolated. `fan_operating_point.json/.csv`
  record the curve, convention, history and final mismatch.
- Added `porous_blocks_v1`: grid-aligned isotropic Darcy-Forchheimer zones (`viscous_resistance_per_m2`,
  `inertial_resistance_per_m`) with an implicit, Rhie-Chow-consistent drag on the momentum diagonal.
  `porous_zones.json` reports cells, superficial speed and dissipated power. The abrupt resistance jump has a
  first-order interface error that the tests show converging under refinement.
- Added `flow-electronics-enclosure-fan`: a shrouded inlet fan, three component blocks and an exhaust filter zone.
  Its fan curve and filter coefficients are illustrative, not characterized products. The flow is isothermal and laminar.

## 0.2.0

- Added native block CSR/Jacobi/GMRES, complex sparse solves, structured stencil and Poisson multigrid methods.
- Added general face-based PolyMesh validation, Cartesian/sheared hexa geometry, Gauss/least-squares/corrected operators, five face schemes and reusable workspaces.
- Added implicit scalar transport and SIMPLE/PISO/PIMPLE with Rhie–Chow flux, non-orthogonal correction, pressure gauge and Euler/BDF2/CN history paths.
- Added explicit fluid heat, implicit solid conduction, material/source callbacks, Boussinesq force, gray/optically thin radiation and enclosure radiosity.
- Added SA, k–ε, SST/DES and six-stress LRR/epsilon transport, plus local Smagorinsky/WALE/mixing-length closures.
- Added flow-derived fields, forces/probes/y+, residual callbacks and step diagnostics.
- Added five JSON case types and ten examples, with actual hexahedral cell VTU/PVD time series. SIMPLE steady convergence is distinct from iteration completion.
- Hardened RMS against overflow and NaN masking, rejected the source's ineffective collocated high-order selector, and made RANS multi-equation commitment atomic.
- Added C++ FVM/core/RANS oracle fixtures, bringing the suite to 78 scenarios / 14,185 numeric values; the Rust suite contains 93 integration tests and 23 executable examples.
- Expanded public-unit coverage from 30 reference / 10 partial / 245 unported to 53 / 11 / 221. Full Rust clone and full backend/application qualification remain unfinished.

## 0.1.0

Native Rust migration baseline with shared numerics, scalar/structural FEM, D2Q9 LBM, 1D Euler/FDTD, RF networks, sequential optics, chemistry batch, k-space acoustics and basic exports. Pinned source inventory, vendored dependencies and isolated C++ numerical fixtures included.
