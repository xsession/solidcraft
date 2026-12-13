# Optional numerical companion

`cfd-solvers-rs` is a separate MIT-licensed Cargo project, excluded from the
SolidCraft workspace. It is launched as a child process, not linked into CAD.
Its vendored dependencies and licence files are included for reproducible builds.

From the repository root, run `sh scripts/run-multiphysics.sh` on Linux, or
`scripts\run-multiphysics.bat` on Windows. These build the companion, set
`SOLIDCRAFT_CFD_SOLVE` to its explicit executable path, and build/run SolidCraft.
The normal Rust toolchain and operating-system linker/GUI development requirements
of both projects still apply. SolidCraft requires Rust 1.95 or newer; the companion
retains its own toolchain declaration. These scripts do not install system tools.

In the application select Multiphysics and the `flow-electronics-enclosure`
template. Run, Keep result, then select a VTU artifact in Results and Inspect.
That example uses discretized grid-aligned obstacles and prescribed isothermal
airflow. The `flow-electronics-enclosure-fan` template replaces the prescribed
inlet with a fan pressure-flow curve and adds an exhaust filter as a porous zone.
The solver finds the operating point from the measured system resistance.
These templates are typed cases; a *study of the model* (Model study on the ribbon) builds its case from
the design's own bodies instead, with conjugate heat and optional natural convection.
`flow-electronics-enclosure-cht` adds conjugate heat transfer: powered, conducting
component blocks (orthotropic PCB) cooled by the computed airflow, with an energy
balance and a pass/warn/fail component table. Run `cfd-solve verify --out DIR` for the
offline self-check suite. `flow-electronics-enclosure-natural` is a sealed box cooled by natural convection.
The bundled companion is 0.19.0. Each release adds capabilities (from `grid_obstacles_v1` in 0.3.0 to
`dust_deposition_v1` in 0.19.0); `cfd-solvers-rs/README.md` lists them, and
`docs/multiphysics-workspace.md` says which version each kind of case needs.
Nothing in it uses the network. Older companions cannot silently admit a case that needs a
capability they lack.

## Several graphics cards and servers

`cfd-grid` is a second optional program: it takes the solver's commands and runs each case on
the best free card or processor of the machines you name, over gRPC. See
`cfd-grid/README.md`.
