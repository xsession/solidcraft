# Several graphics cards and servers

`cfd-grid` runs studies on several graphics cards and machines.

1. Make the secret the machines share, once, with `cfd-grid token`, and copy the file it names
   to the same place on every machine.
2. Start the server on each machine that computes:
   `CFD_GRID_SOLVER=/path/to/cfd-solve cfd-grid serve --listen ADDRESS:50071`.
3. On the machine you work at, set `CFD_GRID_SERVERS` to the servers' addresses and
   `SOLIDCRAFT_CFD_SOLVE` to the `cfd-grid` program, then run studies as usual.

```sh
export CFD_GRID_SERVERS=127.0.0.1:50071,192.0.2.10:50071
export SOLIDCRAFT_CFD_SOLVE=/absolute/path/to/cfd-grid
cfd-grid status
solidcraft
```

Each run goes to the largest free card that suits it, or to a free share of a processor. Its
progress and results come back as from a local run. A large airflow study (16 million lattice
cells or more) is shared between all free cards of one machine, each with a part that suits its
speed. Other studies use one card each. SolidCraft starts at most two runs at a time.

`cfd-grid status` lists the servers with their cards and what is free.

!!! warning "Keep it on a private network"
    Servers refuse calls without the token, but the traffic, the token included, is **not
    encrypted**. Listen on a private network or a VPN, never on the open internet. Anyone with the
    token can use the machine's cards and processor. Use the same `cfd-solve` version on every
    machine. The full notes are in `companion/cfd-grid/README.md`.
