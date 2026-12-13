# cfd-grid

Runs `cfd-solve` cases on several graphics cards and several machines, over gRPC. MIT-licensed and
a Cargo project of its own: `cfd-solve` itself still uses no network.

Each machine that computes runs a server. It offers *slots*: each discrete graphics card, and
shares of the processor. `cfd-grid` takes the same commands as `cfd-solve`, so SolidCraft can use
it as its solver. It sends each run to the largest free card that suits the case (a case with
`gpu` settings needs a card; any other needs a processor slot), waits when all are busy, shows
the run's progress and brings its files back. If a server goes away during a run, the run starts
again on another.

## How work is shared out

- **Many runs** are spread over all cards, processors and machines. Each server measures its
  cards when it starts, for airflow and for sound, and the client learns how long each slot
  really takes. A slow slot is left idle when the faster ones would be done with everything
  that waits before it finished one run.
- **One large airflow study** (16 million lattice cells or more, or one whose `gpu.devices` lists
  cards) gets every free card of one machine when nothing else of the client waits. The solver
  cuts the lattice into slabs, one per card, sized by each card's speed on that very lattice. It
  goes on timing them, moves layers when the balance shifts, and leaves out a card too slow to
  help. Cards may so hold a lattice together that is too
  large for one; that is not tried yet.
- **One run never spans machines.** Slabs trade their edge layers every step, some megabytes
  thousands of times; a network between machines makes that slower than one card alone. Sound
  studies, whose every step needs the whole field, stay on one card.

How much a second card shortens one study depends on how its speed compares: a Tesla V100 with a
GTX 1050 Ti, a seventh of its speed, took 7% less time than alone for 16 million cells. Cards closer
in speed should gain more; that is not measured.

## Set up

1. Build `cfd-solve` with graphics card support, and `cfd-grid`, on every machine:

   ```sh
   (cd companion/cfd-solvers-rs && cargo build --release --features gpu,parallel)
   (cd companion/cfd-grid && cargo build --release)
   ```

2. Make the secret the machines share, once, and copy the file it names
   (`~/.config/cfd-grid/token`) to the same place on every machine, readable by you only:

   ```sh
   cfd-grid token
   ```

3. On each machine that computes, listening on its private address:

   ```sh
   CFD_GRID_SOLVER=/path/to/cfd-solve cfd-grid serve --listen 100.64.0.3:50071
   ```

   `--card NAME` offers only the cards with that in their name (repeat it for more), `--cpu N`
   offers N processor slots (1 unless given), `--integrated` offers integrated graphics too. All slots
   work at the same time. Integrated graphics are several times slower than most cards, so a
   study sent there when the others are busy can be the last of a batch to finish.
   Without `--listen` the server is reachable from its own machine only.

4. On the machine you work at, which may run a server as well:

   ```sh
   export CFD_GRID_SERVERS=127.0.0.1:50071,100.64.0.3:50071
   cfd-grid status
   export SOLIDCRAFT_CFD_SOLVE=/path/to/cfd-grid
   ```

`cfd-grid suite DIRECTORY --out DIRECTORY` runs every case file of a folder, as many at once as
there are suitable slots, and writes `suite_report.json` with where each ran. SolidCraft itself
starts at most two runs at a time.

## Safety

Servers refuse calls without the token, run only the solver they were started with, and keep
each run in a folder of its own that is removed afterwards. Traffic, the token included, is
**not encrypted**: listen on a private network or a VPN such as WireGuard or Tailscale, never on
the open internet. Anyone with the token can use the machine's cards and processor.

Use the same `cfd-solve` version everywhere. Two cards may round differently, so repeat a
comparison on the same card when the last digits matter (`"gpu": {"device": "V100"}` in a case
picks it).
