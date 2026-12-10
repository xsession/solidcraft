# A CT scanner, across the solvers

Fifty-one cases that take one machine, a computed-tomography scanner, through every solver of
this crate: a stress test of the solvers, the graphics-card kernels and the case runner, with
sizes of a real machine. Run them all with

    cfd-solve suite examples/ct-scanner --out OUT

Each case runs in a process of its own into `OUT/<case>/`; `OUT/suite_report.json` lists per
case the solver, where it ran, whether it finished, the time and the most memory held. The
cases with a `gpu` member need a build with the `gpu` feature and a Vulkan card.

| Cases | Part of the scanner | Solvers |
|---|---|---|
| 01–03 | The gantry's air: cooling with heat on a locally refined grid, the rotor turning through the air at 180 rpm, dust with cut cells | `collocated_flow3d` on the card |
| 04–09 | Interference: the inverter's switching edge ringing in the gantry (27 million cells on the card), cabinet resonances, the high-voltage cable as an antenna, the slip ring's data link, the optical link | `maxwell3d`, `edge_cavity3d`, `wire_antenna`, `rf_tem`, `photonic_waveguide`, `maxwell1d` |
| 10–14 | Power: the generator's resonant inverter (its rectifier as a resistance), the hospital feeder during an exposure, the detector electronics' supply, the console's battery, a detector photodiode | `spice_circuit`, `power_network`, `pdn_ir_drop`, `battery_cell`, `tcad_diode1d` |
| 15–18 | X-rays and the patient: dose with depth, skin on the warm table, the positioning laser, the tube's electron beam | `particle_transport_slab`, `pennes_bioheat2d`, `optics_sequential`, `pic_two_stream1d` |
| 19–23 | Heat: the anode's focal track under 80 kW, the tube housing's oil, the slip ring's brush track, the oil cooler's duct, gas bubbles in the oil | `solid_heat3d`, `thermal_transport3d`, `joule_heating2d`, `rans_transport3d`, `multiphase_box` |
| 24–29 | Structure: a detector arm under the rotor's 340 m/s², the tube mount's modes, the main bearing's steel, a coolant hose, an anode crack, the floor slab | `elasticity2d`, `bar_modes1d`, `j2_uniaxial`, `cosserat_cantilever`, `phase_field_fracture1d`, `thmc_column1d` |
| 30 | Sound: the gantry's noise in the scan room, 4.2 million cells on the card | `acoustic_kspace2d` |
| 31–41 | Chemistry, materials and the smaller parts | `chemistry_batch`, `galvanic_corrosion`, `dem_granular`, `cahn_hilliard1d`, `lennard_jones_md1d`, `landau_damping1d`, `euler1d`, `dg_advection1d`, `spray_injection`, `heat2d`, `lbm_d2q9` |
| 42–51 | The remaining solvers, each on a part | `poisson1d/2d/3d`, `poly_scalar_transport3d`, `scalar_diffusion2d`, `diffusion2d`, `collocated_flow3d` on the processor, `rans_transport3d`, `multiphase_box` |

Cases 01–03 are exported from SolidCraft's CT gantry design (housing, rotor disc, tube,
detector, generator, electronics, two coolers, fans). The others start from this crate's
examples with a scanner's dimensions, materials and loads; where a solver's model is far
simpler than the part (the one-dimensional ones above all), the case is a load on the solver,
not a design calculation. None is validated against a measured scanner.
