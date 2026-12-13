# cfd-grid

Runs `cfd-solve` cases on several graphics cards and several machines, over gRPC. MIT-licensed and
a Cargo project of its own: `cfd-solve` itself still uses no network.

Each machine that computes runs a server. It offers *slots*: each discrete graphics card, and
shares of the processor. `cfd-grid` takes the same commands as `cfd-solve`, so SolidCraft can use
it as its solver. It sends each run to the largest free card that suits the case (a case with
`gpu` settings needs a card; any other needs a processor slot), waits when all are busy, shows
the run's progress and brings its files back. If a server goes away during a run, the run starts
again on another.

**One run uses one card.** Several cards and servers shorten many runs (variants, climate
conditions, a system's separate studies), not a single one, and a grid must still fit one card.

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
