# Troubleshooting

The messages below are the ones SolidCraft shows when a run cannot start or does not finish.
Find yours in the first column.

For a window that does not open or a design that does not load, see the SolidCraft manual's
own troubleshooting chapter.

## The run does not start

| Message | Why | Fix |
|---|---|---|
| `Configure SOLIDCRAFT_CFD_SOLVE with a compatible cfd-solvers-rs companion; …` | SolidCraft found no solver: the variable is not set and no `cfd-solve` is on `PATH` | Build the companion and set `SOLIDCRAFT_CFD_SOLVE` to its full path before starting SolidCraft, or start with `scripts/run-multiphysics.sh` ([Getting started](getting-started.md)) |
| `cannot start cfd-solve (PATH): …` | the variable names a file that does not exist or cannot be run; the text after the colon is the system's own error | Correct the path. Use an absolute path. Restart SolidCraft: the variable is read at start |
| `Wait for the running study or cancel it; at most two numerical workers run at once` | two runs are already going | Wait, or stop one in **Monitor** |
| `frozen case exceeds the 2 MiB authoring limit` | the case is too large to send | Use fewer bodies or a coarser grid |

!!! note "The browser version"
    The browser version of SolidCraft prepares and checks studies. It cannot start a local
    program, so it cannot run them.

## The run starts but fails

| Message | Why | Fix |
|---|---|---|
| `cfd-solve failed with STATUS: …` | the solver refused the case or stopped; its own words follow the colon | Read the text after the colon. Run **Tools › Check** on the study and correct what it reports |
| `cfd-solve exceeded the N-second runtime limit (SOLIDCRAFT_CFD_TIMEOUT_S sets another)` | the run took longer than the limit, two hours by default | Set `SOLIDCRAFT_CFD_TIMEOUT_S` to more seconds (at most a week) and restart, or make the case smaller |
| `unsupported companion: …` | the result came from a solver SolidCraft does not accept for this case: another version, or one without a capability the case needs (such as `cut_cells_v1`) | Build the companion that ships in `companion/cfd-solvers-rs` and point `SOLIDCRAFT_CFD_SOLVE` at it |
| `companion result exceeds the 16 MiB output limit` or `companion produced more than 128 files` | the run wrote more than SolidCraft takes back | Coarsen the grid or ask for fewer outputs |
| `companion evidence was refused: …` | the result does not match the case that was frozen when the run started | Run again without changing the study while it runs |

## The run finishes, but the numbers look wrong

- **A part has no temperature of its own, or its power is missing.** The part is smaller than
  a cell. Open **Tools › Check**: it lists each part's cells and warns below two cells of
  thickness. Refine around the part, or leave tiny parts out
  ([From design to case](theory/design-to-case.md)).
- **The check refuses the study.** A powered part with no cell, or an inlet with no outlet
  behind it, stops a run before it starts. The checklist names the part or the opening.
- **The cells are larger than you asked for.** The solver accepts at most 32 768 cells. When
  your cell size needs more, the cells grow until the grid fits, and the build says which gap
  or wall got fewer cells than it wanted.
- **A kept run is marked historical.** The study changed after the run. The run keeps its own
  input case, so its numbers still mean what they meant. Run again for the design as it is now.
- **The result disappeared after closing SolidCraft.** Only runs stored with **Keep result**
  are saved in the design, and only when you save the `.sc` file.
- **Temperatures seem too high or too low.** Read [What it does not do](theory/limits.md): the
  flow is laminar, there is no radiation, and a coarse grid is only a first answer.

## Check the solver by itself

The companion can test itself without SolidCraft and without a network:

```sh
cfd-solve verify --out verify-results
```

It prints `PASS` or `FAIL` with the name of each check, writes `verification.json` into the
folder you name, and exits with status 2 when a check fails.
