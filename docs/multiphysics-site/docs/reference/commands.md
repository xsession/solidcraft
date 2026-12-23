# Commands

Every Multiphysics action is one of these commands. Each has a JSON schema for its input and
its output; `solidcraft-cli commands` lists them with their parameters, and the
[scripting tutorial](../tutorials/scripting.md) shows how to send one.

**Undo**: *one step* changes the design and is undone in one step; *view* changes only what
is shown (not saved); *none* reads or writes files only.

## Studies of the model

| Command | Does | Undo |
|---|---|---|
| `multiphysics.model.create` | A new study of the model: name, internal or external, bodies or a selection, margin, cell size | one step |
| `multiphysics.model.set` | Change its analysis, bodies or selection, margin, cell size, mesh level, cut cells, closed thin walls | one step |
| `multiphysics.model.condition` | Inlet, outlet, wall or symmetry on a face of the model | one step |
| `multiphysics.model.fan` | A fan curve on a face at the domain's boundary | one step |
| `multiphysics.model.heat` | Heat transfer on or off, inflow temperature, fluid properties | one step |
| `multiphysics.model.material` | Conductivity, power and limit of bodies or a selection | one step |
| `multiphysics.model.heat_source` | Power on a face | one step |
| `multiphysics.model.thermal_face` | Temperature, heat flux, convection or adiabatic on a face | one step |
| `multiphysics.model.goal` | A goal on a face, a point, a body or the whole fluid | one step |
| `multiphysics.model.refine` | Finer cells around bodies or faces | one step |
| `multiphysics.model.adapt` | Finer cells where a run's field changes most | one step |
| `multiphysics.model.leave_out_small` | Keep only the study's parts of at least a size | one step |
| `multiphysics.model.build` | Build the case again from the design | one step |
| `multiphysics.model.status` | Is the case built from the design as it is now; the domain | none |
| `multiphysics.model.mesh_study` | Two coarser copies of a study, for a mesh study | one step |
| `multiphysics.model.leak` | The shortest path through the fluid between two faces, if any | none |
| `multiphysics.model.surroundings` | The air around an external study: a breeze, open sides and top, a floor | one step |
| `multiphysics.model.dust` | Dust in the air: concentration, sizes, density, where it is counted from | one step |
| `multiphysics.model.climate` | A year of conditions: air temperature, dew point, breeze, dust, hours | one step |
| `multiphysics.model.climate_studies` | One study per condition of the climate | one step |
| `multiphysics.result.climate` | The year added up: dust per part, humid and wet hours, deposits as CSV | none |

## Parts

| Command | Does | Undo |
|---|---|---|
| `multiphysics.parts.list` | Every part with its tags and attributes, every selection with its parts now | none |
| `multiphysics.parts.tag` | Add or remove tags, set attributes | one step |
| `multiphysics.parts.group` | Tag parts by the kind their reference designators name | one step |
| `multiphysics.parts.selection` | Add, replace or remove a saved or query selection | one step |
| `multiphysics.parts.select` | Set the design's selection to bodies or a selection | view |
| `multiphysics.parts.similar` | Parts alike in exact volume and box; optionally select them | view |
| `multiphysics.parts.find` | Parts meeting rules on setup and results; optionally select them | view |
| `multiphysics.parts.ghost` | Draw parts see-through, or solid again | view |
| `multiphysics.view.save` | Keep a result view by name: camera, colour-by, ghosted parts, cut plot, colour range | one step |
| `multiphysics.view.apply` | Put a saved view back: camera, ghosting and colours; the plot settings for the host | view |
| `multiphysics.view.list` | A study's saved result views | none |
| `multiphysics.view.remove` | Drop a saved view | one step |
| `multiphysics.module.capture` | Keep one copy's setup of a component as a module | one step |
| `multiphysics.module.apply` | Give a module's setup to every copy of its component | one step |
| `multiphysics.module.list` | The design's modules | none |
| `multiphysics.module.remove` | Drop a module | one step |
| `multiphysics.module.export` | Write a module to a new file | none |
| `multiphysics.module.import` | Read a module file into the design | one step |
| `multiphysics.parts.colour` | Colour parts by material, power, tag or verdict, with a legend | view |
| `multiphysics.parts.check` | The checklist of a study | none |
| `multiphysics.parts.table` | The component table, optionally as CSV | none |

## Runs and results

| Command | Does | Undo |
|---|---|---|
| `multiphysics.preflight` | The structural check of a study, and whether a solver is available | none |
| `multiphysics.run.start` | Run a study's committed case | none |
| `multiphysics.run.status` | Runs in flight and finished in this session | none |
| `multiphysics.run.cancel` | Cancel a run | none |
| `multiphysics.run.keep` | Keep a finished run in the design | one step |
| `multiphysics.result.query` | Probe, min/max, line, integral, difference, goals, components, trajectories, isosurface, surface | none |
| `multiphysics.result.inspect` | What a kept VTU or PVD file holds | none |
| `multiphysics.result.convergence` | Grid convergence index of each part over three grids | none |
| `multiphysics.result.compare` | Two runs, of one study or two, part by part: temperatures, change, verdicts | none |
| `multiphysics.result.report` | Batch report over runs: CSV, HTML, pictures | none |
| `multiphysics.result.export` | A run's original files and case, for ParaView, into a new folder | none |
| `multiphysics.case.export` | A study's case as a new JSON file | none |

## Other studies

Sound, light, vibration, radio waves, X-rays, corrosion and ionic wind: see [Other studies](../studies/index.md).
Every `result` command reads a kept run and undoes nothing; `acoustics.wav` writes a file.

| Command | Does | Undo |
|---|---|---|
| `multiphysics.acoustics.create` | A new acoustic study of the model: the air around or inside its bodies | one step |
| `multiphysics.acoustics.set` | Change the run's length, the walls' and bodies' absorption, the rigid sides, the map frequencies | one step |
| `multiphysics.acoustics.source` | Add, change or remove a sound source: point, level, signal | one step |
| `multiphysics.acoustics.microphone` | Add, change or remove a microphone | one step |
| `multiphysics.acoustics.result` | Each microphone's levels, spectrum, bands and peaks; the loudest places | none |
| `multiphysics.acoustics.wav` | A microphone's sound as a WAV file | none |
| `multiphysics.optics.create` | A new optical study of the model | one step |
| `multiphysics.optics.set` | Change the default surface, the test objects, the bounce limit, the fraction that counts as blocked | one step |
| `multiphysics.optics.surface` | A body's surface: absorb, mirror, diffuse, clear, grating, foam | one step |
| `multiphysics.optics.source` | Add, change or remove a light source | one step |
| `multiphysics.optics.receiver` | Add, change or remove a receiver (a photodiode) | one step |
| `multiphysics.optics.detector` | Add, change or remove a detector plane | one step |
| `multiphysics.optics.spectrometer` | Add, change or remove a spectrum meter, at a point or over an area | one step |
| `multiphysics.optics.camera` | Add, change or remove a camera that draws a picture | one step |
| `multiphysics.optics.room_light` | The light around the design, for leaks into a dark box | one step |
| `multiphysics.optics.opening` | An opening to the room: an intake, a fan, a gap | one step |
| `multiphysics.optics.result` | Receivers, detector planes, spectra, pictures, far field, absorbed power | none |
| `multiphysics.vibration.create` | A new vibration study of the model | one step |
| `multiphysics.vibration.set` | Change the cell size, the number of resonances, the damping, the response's range | one step |
| `multiphysics.vibration.material` | A body's Young's modulus, Poisson's ratio and density | one step |
| `multiphysics.vibration.support` | Hold a body, or the material around a point | one step |
| `multiphysics.vibration.force` | A force at a point, for the frequency response | one step |
| `multiphysics.vibration.probe` | A measuring point | one step |
| `multiphysics.vibration.result` | The resonances, their shapes' bodies and masses, the response's peaks | none |
| `multiphysics.antenna.create` | A new antenna study of the model over a band | one step |
| `multiphysics.antenna.set` | Change the band, the air around, the cells, the settling, the field frequencies, the emission points and distance | one step |
| `multiphysics.antenna.material` | A body's radio material: metal or dielectric | one step |
| `multiphysics.antenna.port` | Add, change or remove a port between two points (1 to 8) | one step |
| `multiphysics.antenna.lumped` | Add, change or remove a resistor, coil or capacitor between two points (at most 64) | one step |
| `multiphysics.antenna.probe` | Add, change or remove a field probe | one step |
| `multiphysics.antenna.result` | S-parameters, gain, efficiency, heat per body, field strength, and the Touchstone file's text | none |
| `multiphysics.scintillator.create` | A new study of X-rays in a detector's scintillator | one step |
| `multiphysics.scintillator.set` | Change the beam, the crystal pixels, the light in the crystal | one step |
| `multiphysics.scintillator.room_light` | Take the leaked room light of an optical study's run as the detector's stray light | one step |
| `multiphysics.scintillator.result` | Spectrum, absorbed energy, collected light, crosstalk, efficiency, signal and noise | none |
| `multiphysics.xray_tube.create` | A new study of magnets steering an X-ray tube's beam | one step |
| `multiphysics.xray_tube.set` | Change the tube, the opening, the detector, a background field, the time to change the current over | one step |
| `multiphysics.xray_tube.coil` | Add, change or remove an electromagnet | one step |
| `multiphysics.xray_tube.current` | Keep one current for a coil | one step |
| `multiphysics.xray_tube.result` | For each current the focal spot's shift and size, the beam's turn, the fields, the coils' data | none |
| `multiphysics.xray_anode.create` | A new study of the heat in an X-ray tube's anode | one step |
| `multiphysics.xray_anode.set` | Change the anode, the focal spot, the housing, the room, the limits, the repeats | one step |
| `multiphysics.xray_anode.exposure` | Add, change or remove an exposure: kV, mA, seconds, pause | one step |
| `multiphysics.xray_anode.result` | Temperatures and heat held over time, limits passed, the rating chart, the cross-section | none |
| `multiphysics.corrosion.create` | A new study of corroding contacts | one step |
| `multiphysics.corrosion.set` | Change the years, the contact, other vapours | one step |
| `multiphysics.corrosion.period` | Add, change or remove a period of air and use | one step |
| `multiphysics.corrosion.surface` | Add, change or remove a surface and its coatings | one step |
| `multiphysics.corrosion.result` | Films, metal lost, the contact's resistance, each period's class | none |
| `multiphysics.model.ion_wind` | Ionic wind in an airflow study of the model: emitters, collectors, grounded sides | one step |

## Studies in general

| Command | Does | Undo |
|---|---|---|
| `multiphysics.catalog` | Profiles, templates, and whether a solver is available | none |
| `multiphysics.study.list` | Every study with its revision and runs | none |
| `multiphysics.study.create` | A study from a template | one step |
| `multiphysics.study.update` | Apply a study's edited case | one step |
| `multiphysics.study.clone` | Copy a study's committed case and setup (not its runs) | one step |
| `multiphysics.study.remove` | Remove a study | one step |
| `multiphysics.study.compare` | Each study's latest run's metrics side by side | none |
| `multiphysics.study.sweep` | One checked study per value (1 to 16) of a case setting; nothing runs | one step |
| `multiphysics.wizard.enclosure` | A study of an electronics enclosure from its size, cooling and components; nothing runs | one step |
| `multiphysics.cad.bodies` | The design's bodies, for bringing into a case | none |
| `multiphysics.case.component.import` | Design bodies made into parts of a case, returned as a draft to apply | none |
| `multiphysics.case.feature.prepare` | A case feature (fan, porous block, material, goal, device) added to a draft case | none |
| `multiphysics.surface.inspect` | Connectivity report of a triangle surface | none |
