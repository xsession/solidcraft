# Quick start

This page takes you from a fresh checkout to a part you built, in six steps. Every file it
uses ships in the repository. Run every command from the repository root.

You need [rustup](https://rustup.rs/) and the usual linker and GUI development libraries of
your system. The first `cargo` command downloads the pinned Rust (1.99.1) and compiles
SolidCraft. That first build takes a while; later runs start at once.

!!! note "Installed SolidCraft instead of building it?"
    Then type `solidcraft` where this page says `cargo run --release -p solidcraft --`, and
    `solidcraft-cli` where it says `cargo run --release -p solidcraft-cli --`.

## 1. Open the sample part

```sh
cargo run --release -p solidcraft -- --sample
```

**You should see** the SolidCraft window with a sample part in the middle and its features in
the timeline. Change something: it is an ordinary design. Close the window when you have looked
around. [A tour of the window](book/src/guide/ui-tour.md) names every area of the screen.

## 2. Read a command script

Everything SolidCraft does is a *command* with JSON parameters. A *script* is a list of
commands. Open `examples/bracket.json` in a text editor. It has twelve steps:

| Steps | What they do |
|---|---|
| `parameters.change` (twice) | set the parameters `width` to 60 mm and `thickness` to 6 mm |
| `sketch.create`, `sketch.line`, `sketch.finish` | draw a closed L-shaped outline, 40 mm by 30 mm, on the XZ plane |
| `solid.extrude` | pull the outline into a solid body named *Bracket*, as deep as `width` |
| `solid.fillet` | round one edge with a 2 mm radius |
| `sketch.create`, `sketch.circle.center` (twice), `sketch.finish` | draw two 8 mm circles on the XY plane |
| `solid.extrude` with `"operation": "cut"` | cut the two holes, as deep as `thickness` |

These are the same commands the toolbar buttons run.

## 3. Build the bracket without a window

```sh
cargo run --release -p solidcraft-cli -- run examples/bracket.json --out bracket.step --save bracket.sc
```

**You should see** two new files: `bracket.step`, which any CAD program opens, and
`bracket.sc`, the SolidCraft design with its timeline and parameters.

If a step fails, the run stops there, exits with 1 and writes nothing.
[scripts.md](scripts.md#a-step-that-fails) explains how to read the error.

## 4. Measure it and take a picture

```sh
cargo run --release -p solidcraft-cli -- eval bracket.sc
cargo run --release -p solidcraft-cli -- snapshot bracket.sc --out bracket.png
```

**You should see** a JSON report of the design's bodies from `eval`, and a picture
`bracket.png` of the bracket from the iso view. Add `--view top` for another view, or
`--no-grid --no-axes` for the part alone.

## 5. Change a parameter

The design is parametric: change `width` and everything built on it follows. Try a wider
bracket without touching the file:

```sh
cargo run --release -p solidcraft-cli -- snapshot bracket.sc --out wide.png --param "width=90 mm"
```

**You should see** a longer bracket in `wide.png`. `bracket.sc` itself is unchanged.

Now do the same by hand. Open the design in the app:

```sh
cargo run --release -p solidcraft -- bracket.sc
```

Find `width` in **Parameters**, type a new value, and watch the model rebuild.
[Parameters and expressions](book/src/guide/parameters.md) explains what an expression may
hold.

## 6. Look at a finished airflow study

The Multiphysics example is a circuit board in an air duct. It already holds two solver runs,
so you can read results without building the solver.

1. In the app choose **File › Open** and open
   `docs/multiphysics-site/docs/examples/board-in-duct.sc`.
2. Choose **Multiphysics** in the workspace menu at the top left.
3. Pick **Parts** in the analysis tree on the left.

**You should see** the component table: each part with its power, its temperatures, its limit
and a verdict (pass, warn or fail).

The same from the command line, without a window:

```sh
cargo run --release -p solidcraft-cli -- exec --in docs/multiphysics-site/docs/examples/board-in-duct.sc multiphysics.study.list
```

To run studies yourself you need the solver companion. One script builds it and starts the app
with its path set:

```sh
sh scripts/run-multiphysics.sh
```

## Where to go next

| You want to | Read |
|---|---|
| draw your own first sketch | [Sketching and constraints](book/src/guide/sketching.md) |
| turn it into a solid | [Solid features](book/src/guide/features.md) |
| build the airflow study from nothing | [Tutorial 1: a board in a duct](multiphysics-site/docs/tutorials/board-in-duct.md) |
| write scripts | [scripts.md](scripts.md), and `solidcraft-cli commands` for the command list |
| let an AI agent model | [mcp.md](mcp.md) |
| see every page in order | [the documentation index](README.md) |
