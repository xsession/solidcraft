# Rust case files

The top-level `solver` selects a typed JSON variant. Unknown solver names and unknown fields fail explicitly. Each `examples/*.json` is runnable with `cfd-solve run FILE --out DIRECTORY`; the same examples are embedded in the executable under the names printed by `--help`.

The output directory must not already contain a completed run's `manifest.json`. Failed numerical calls exit with status 2 and do not write a success manifest. Partial field files from an interrupted run may remain. A run's `execution_completed` means the requested steps completed. `linear_solver_converged` refers only to a reported linear solve. `steady_state_converged` is set only for SIMPLE with explicit velocity-change and continuity tolerances; a completed fixed number of SIMPLE iterations can have `steady_state_converged:false`.

## Case variants

| `solver` | Main fields | Spatial/data output |
| --- | --- | --- |
| `poisson1d` | `elements`, `length`, `source`, `left`, `right` | Nodal potential VTU/CSV |
| `poisson2d` | `mesh`, `diffusivity`, `source`, `boundary` | Triangle nodal potential VTU |
| `poisson3d` | `mesh`, `diffusivity`, `source`, `boundary` | Tetrahedron nodal potential VTU |
| `scalar_diffusion2d` | `mesh`, constant `diffusivity`, `reaction`, `source`, patch `boundaries` | Triangle nodal potential VTU |
| `heat2d` | `mesh`, `config`, `steps`, `output_interval`, `initial`, `boundary`, `source` | Nodal temperature VTU/PVD series |
| `lbm_d2q9` | `config`, `steps`, `initial`, `walls_y`, `top_wall_speed` | Cell-centred density/velocity/solid VTU |
| `maxwell1d` | `config`, `steps`, `center_fraction`, `width_fraction` | Separate E/H staggered VTU/CSV |
| `euler1d` | `config`, `duration`, primitive `left`/`right`, `interface_fraction` | Cell density/momentum/energy/pressure VTU/CSV |
| `diffusion2d` | `config`, `iterations`, `source`, `boundary:[left,right,bottom,top]` | Nodal field VTU |
| `rf_tem` | `line`, `frequencies_hz`, `reference_impedance` | Touchstone S2P and complex S21 CSV |
| `optics_sequential` | `object_space_index`, `surfaces`, `rays`, optional `image_z` | Ray trace JSON and optional RMS spot metric |
| `chemistry_batch` | `species`, `reactions`, `concentrations`, `temperature`, `duration`, `config` | Initial/final concentrations JSON |
| `acoustic_kspace2d` | `config`, `sound_speed`, `density`, `steps`, Gaussian parameters, `sensor_cells` | Cell pressure/velocity VTU and sensor CSV |
| `poly_scalar_transport3d` | `mesh`, `config`, `output`, `initial`, `initial_gradient`, prescribed `velocity`, `source`, `boundaries` | Hexa scalar CellData VTU/PVD and diagnostics |
| `collocated_flow3d` | `mesh`, `config`, `output`, `method:simple/piso/pimple`, initial fields, acceleration, velocity/pressure patches and steady tolerances | Hexa velocity/kinematic-pressure/derived CellData VTU/PVD and solver diagnostics |
| `solid_heat3d` | `mesh`, `config`, `output`, `initial`, `initial_gradient`, volumetric `source`, `boundaries` | Hexa temperature CellData VTU/PVD and energy diagnostics |
| `thermal_transport3d` | `mesh`, `config`, `output`, `initial`, gradient, prescribed `velocity`, heat `source`, `absorption`, `environment_temperature`, `boundaries` | Hexa temperature CellData VTU/PVD and sensible-energy diagnostics |
| `rans_transport3d` | `mesh`, `output`, prescribed `velocity` and row-major `velocity_gradient`, tagged `turbulence` model/initial fields/config/patches | Hexa turbulence/eddy-viscosity/stress CellData VTU/PVD and step diagnostics |

Configuration structures implement `serde(default)` where documented in code: omitted configuration members use upstream-derived defaults. Examples deliberately override small grid sizes. `LinearConfig` also accepts partial controls. Library callbacks support spatially varying functions and richer source/material models than these first JSON forms.

The new FVM cases use `mesh:{"dimensions":[8,6,2],"lengths":{"x":1,"y":0.6,"z":0.1},"xy_shear":0.2}` and `output:{"steps":20,"output_interval":5}`. The shear transforms x to x + shear*y. Patches are `left`, `right`, `bottom`, `top`, `front`, `back`. Scalar conditions use `{"patch":"left","kind":"fixed_value","value":300}` or `zero_gradient`; thermal zero-gradient means adiabatic. Velocity kinds are `fixed_value`, `zero_gradient`, `slip`. Pressure kinds are `fixed_value`, `zero_gradient`. Duplicate patch assignments fail. An omitted patch keeps its solver default, so supply boundary conditions appropriate to the problem.

`collocated_flow3d` also accepts optional `obstacles` (grid_obstacles_v1), `fan` (fan_curve_v1) `porous_blocks` (porous_blocks_v1) and `thermal` (conjugate_heat_v1); 0.12.0 adds `internal_fans` (internal_fans_v1), `face_conditions` (body_face_conditions_v1, 0.13.0), `cut_cells` (cut_cells_v1, 0.14.0), `thermal.face_sources` (face_heat_sources_v1, 0.15.0), global flow goals (goals_v3, 0.16.0), `thermal.partial_cells` and the surface body flag `lumped` (partial_cells_v1, 0.17.0), `config.scaled_momentum` (scaled_momentum_v1, 0.18.0), `dust` (dust_deposition_v1, 0.19.0: `classes` [{`diameter_m`, `concentration_kg_per_m3`}], `gravity_m_per_s2`, `density_kg_per_m3`, `conductivity_w_per_m_k`, `particles_per_class`, `release` inflow|box|volume, `release_box` {`min_m`, `max_m`}, `seed`, `max_time_s`, `brownian`, `thermophoresis`, `temperature_k`, `mean_free_path_m`; writes `dust_deposition.json` and `dust_deposits.csv`), `results_only` (results_only_v1, 0.19.0: no field files), `rotating_regions[].radii` (rotating_rings_v1, 0.19.0: [inner, outer] m from the axis, only those cells turn), `mesh.open_sides` (closed_air_fill_v1, 0.19.0: the sides open to the outside; air reaching none of them is filled with the solid next to it, not with cut cells), `skip_initial_frame` (skip_initial_frame_v1, 0.19.0: no field file for step 0), a grid with solids of up to 2 097 152 cells (large_solid_grids_v1, 0.19.0; 32 768 before), `porous_blocks[].power_w` (porous_heat_v1, 0.19.0: W given to the air in the block's cells by volume, a heat exchanger taken whole; needs `thermal`; in a rotating region the block resists the air's motion relative to the frame) and `config.balanced_body_force` (balanced_body_force_v1), `rotating_regions[].motion` `turning` with `parts` (turning_parts_v1, 0.19.0: the named surface bodies and porous blocks move through the grid each step; not with `thermal` or cut cells), `turbulence` {`model`: smagorinsky|wale|mixing_length} (les_v1, 0.19.0: eddy viscosity each step; writes `eddy_viscosity_m2_per_s`), `config.bounded_convection` (bounded_convection_v1, 0.19.0: bounded second-order momentum convection by deferred correction) and `motion_frames` {`from_step`, `every_steps`, `fields`} (motion_frames_v1, 0.19.0: `flow_motion.json`, 16-bit frames for playback), `config.pressure_preconditioner` `multigrid` (multigrid_pressure_v1, 0.19.0: an aggregation multigrid V-cycle preconditions the pressure solve, falling back to `jacobi` should it not converge), `internal_fans[].rpm` (internal_fan_swirl_v1, 0.19.0: the fan's speed, non-zero, |rpm| ≤ 100 000, positive by the right-hand rule about its direction; the air crossing it is turned by Euler's Δp = ρ ω r c, at most the blade speed); `gpu` {`refine` 1–16, `output_refine`, `device`, `smagorinsky`, `lattice_speed`, `reference_speed_m_per_s`, `duration_s`} (gpu_lattice_flow_v1, built with the `gpu` feature: the flow runs on a graphics card as a lattice Boltzmann method on a lattice of cubes `refine` times smaller than the grid's smallest cell side; the same field files, on the grid or `output_refine` times finer, and `gpu_lattice.json`; with `thermal`, the steady heat is solved afterwards on the grid from the lattice's mean flow through each grid face (gpu_lattice_heat_v1), and with `thermal.buoyancy` the energy equation is instead stepped with the flow, every `config.dt` or 20 lattice steps (whichever is longer), each grid cell's air lifted by its temperature (gpu_lattice_buoyancy_v1; without `gpu.reference_speed_m_per_s` the lattice's speed scale allows for a 30 K rise); `goals` are followed on the case's grid, on the flow averaged between two evaluations (gpu_lattice_goals_v1), and `dust` through the grid's mean flow after the run (gpu_lattice_dust_v1), and with `cut_cells` a lattice cell a body's surface crosses keeps its air and turns back the share of the flow the body fills (gpu_lattice_cut_cells_v1; not with rotating regions), a region's `motion` `turning` turns its `parts` through the lattice, a body filling the share of each lattice cell it has turned over and a porous block resisting the air moving past it (gpu_lattice_turning_v1; bodies with `lumped` turn too; not with `thermal`, `dust` or cut cells), and `motion_frames` keeps its frames at the lattice steps nearest the case's (gpu_lattice_motion_v1), and a `face_conditions` patch with a velocity or a fixed pressure makes inlets or openings of the body's lattice cells behind the face (gpu_lattice_faces_v1; not slip there, and not with `thermal` or cut cells when air passes); not with `mesh.coordinates`); 0.11.0 adds `rotating_regions` (rotating_regions_v1) and `config.piso_neighbour_update` (piso_neighbour_update_v1); 0.10.0 adds per-face `transferred` boundary profiles (transferred_bc_v1); 0.9.0 adds explicit `mesh.coordinates` for locally refined grids (local_mesh_v1); 0.8.0 adds solid devices and thermoelectric coolers (thermal_devices_v1) and global/point/equation goals (goals_v2); see the README. A thermal case writes `thermal.vtu`, `thermal_report.json` and `thermal_components.csv`; temperatures are kelvin (°C also exported). A fan case writes `fan_operating_point.json/.csv`; a porous case writes `porous_zones.json`. Their pressures are in pascals (kinematic pressure times `config.density`). Fan and porous fields use SI units and reject unknown members.

RANS model tags are `spalart_allmaras`, `k_epsilon`, `k_omega_sst`, `reynolds_stress`; see the four `examples/rans-*.json` files. Their velocity is prescribed throughout the run. Each field's boundary list is explicit, e.g. `k_boundaries` and `epsilon_boundaries`. SA/SST wall distance and SST grid scale are user inputs. Configured model constants and temporal schemes are used by the numerical equations.

New FVM fields are cell-centred on real hexahedra. Flow pressure is **kinematic pressure** in m²/s²; multiply by constant density when physical pressure in Pa is needed. SIMPLE PVD coordinates are iteration counts; PISO/PIMPLE and thermal/RANS PVD coordinates are physical seconds. Reynolds stress exports six components in the order stated in its array name. No arbitrary-polyhedron connectivity is fabricated from face centres.

## Meshes and patches

For 2D FEM:

```json
{"type":"rectangle","nx":20,"ny":12,"width":0.1,"height":0.06}
```

An explicit mesh uses `{"type":"explicit","mesh":{...}}` with `nodes:[{"x":...,"y":...}]`, `triangles:[{"node":[0,1,2]}]`, `boundary_edges:[{"node":[0,1],"patch":0}]` and `boundary_node:[true,...]`. Indices are zero based. The mask has one Boolean per node. Validation rejects nonfinite coordinates, invalid indices and degenerate triangles. Explicit meshes must already be generated and consistently tagged; a general CAD mesher/importer is not included.

For 3D FEM use `{"type":"box","nx":4,"ny":4,"nz":4,"width":1,"height":1,"depth":1}` or an explicit mesh with 3D `nodes`, `tetrahedra:[{"node":[0,1,2,3]}]` and the boundary mask.

Rectangular boundary patches are 0=left, 1=right, 2=bottom, 3=top. Scalar mixed conditions use, for example:

```json
{"patch":1,"type":"robin","value":5.0,"alpha":2.0}
```

The scalar operator is `-div(k grad u) + c u = f`; Robin assembly adds `alpha*u` to the boundary matrix and `value` to its load. Omitted patches have natural zero-flux boundary terms. Supply conditions that make the problem well posed; a zero residual alone does not remove a pure-Neumann nullspace.

## Units and representation

Physical API fields use SI units when their names or upstream contracts specify SI. Optical geometric lengths use metres, while optical wavelength/material/thin-film interfaces explicitly use nanometres. Euler examples are nondimensional reference problems. LBM uses lattice units; its exported quantities are named accordingly and no physical-unit conversion is inferred. Maxwell energy is field energy per transverse area, and 2D acoustic energy is per out-of-plane depth.

While a `collocated_flow3d` or poly-mesh time series runs, `progress.json` in the output directory says how far it has come: `{"step", "steps", "time_s", "wall_s", "goals"}`, where `goals` lists each goal's `name`, latest `value`, `unit` and whether it has `converged` (empty for a case without goals). It is rewritten whole at most four times a second (written aside, then renamed), is no artifact, and is removed when the series finishes.

The `manifest.json` records the exact resolved input, port version, source revision, backend, metrics and artifact list. There is no HTTP service, CAD study adapter, arbitrary commercial-project importer or general restart loader in this release.
