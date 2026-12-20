# POSPE Hexa + METISSE

This is my cleaned-up student version of POSPE with the hexadecapole terms and a METISSE stellar-evolution option added.

The short version: you can run the usual triple dynamics, but now the evolving stars can use either the original SSE backend or METISSE/MIST tracks. This is useful when we want to compare how updated stellar evolution changes the same triple.

If anything breaks, start from the smallest example below and change one thing at a time. That is genuinely the fastest way to debug this code.

## What Is In Here

- `octupole`: the compiled executable after you build the code.
- `HTI.printRestart.c`, `octupole.c`, `octupole_hex.c`: the main POSPE/hexa source files.
- `SSE/`: the minimal SSE helper source needed to build `SSE/sse_cl`.
- `METISSE_bridge/`: the METISSE helper. It mimics the old `SSE/sse_cl <mass>` interface so the C code can switch between SSE and METISSE cleanly.
- `examples/`: a few small input folders with `triple.in1` files.
- `scripts/`: wrappers for running examples, plotting outputs, comparing SSE vs METISSE, and building many `triple.in` files from a CSV table.
- `notebooks/read_and_plot_example_output.ipynb`: a simple notebook for reading POSPE output into pandas and making quick plots.
- `notebooks/sse_2msun_wd_example.ipynb`: a short 2 Msun WD mass-loss example.

I intentionally did not include giant track grids, old analysis folders, paper figures, or my local run outputs. Those should not live in this repo.

## Setup

From the repo root:

```bash
make CC=clang
cd SSE
make -B sse_cl
cd ../METISSE_bridge
make
cd ..
```

On my Mac, the METISSE bridge uses the MESA SDK `gfortran`. If this command fails:

```bash
/Applications/mesasdk/bin/gfortran --version
```

then fix the MESA SDK setup first.

## METISSE Tracks

The MIST/METISSE tracks are not stored in git because they are large. Put the track folder somewhere on your machine and point the code to it:

```bash
export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_v1_multiZ/Hydrogen
```

On the lab Mac, keep the full MIST grid library on the external SSD:

```bash
export METISSE_BRIDGE_HYDROGEN_DIR="/Volumes/Crucial X9/POSPE_hexa_METISSE_grids/MIST_v1_multiZ/Hydrogen"
```

To download/recreate the hydrogen grid directory from the official MIST v1.2
tarballs, including the two super-solar grids:

```bash
scripts/setup_mist_hydrogen_grids.sh "$METISSE_BRIDGE_HYDROGEN_DIR"
```

The currently configured MIST hydrogen metallicities are:

- `Z=0.00451753`, `[Fe/H]=-0.50`
- `Z=0.00803343`, `[Fe/H]=-0.25`
- `Z=0.0142857`, `[Fe/H]=0.00`
- `Z=0.0254039`, `[Fe/H]=+0.25`
- `Z=0.0451753`, `[Fe/H]=+0.50`

For these examples, helium tracks are optional. If you have them, you can also set:

```bash
export METISSE_BRIDGE_HELIUM_DIR=/path/to/MIST_v1_multiZ/Helium
```

If you do not set the hydrogen-track directory, METISSE runs will stop with a clear error.

## First Run

Start with the no-stellar-evolution example. This checks that the dynamics code builds and runs:

```bash
./scripts/run_case.sh examples/minimal_non_sse 1
```

This reads:

```text
examples/minimal_non_sse/triple.in1
```

and writes:

```text
examples/minimal_non_sse/output_1.txt
examples/minimal_non_sse/diagnostics_1.txt
```

Make a quick plot:

```bash
python3 scripts/plot_output.py \
  examples/minimal_non_sse/output_1.txt \
  --out examples/minimal_non_sse/quick_plot
```

## Run The Same Triple With SSE Or METISSE

SSE:

```bash
OSPE_STELLAR_ENGINE=SSE \
OSPE_STELLAR_Z=0.0142857 \
  ./scripts/run_case.sh examples/coupled_sse_2msun_wd 1
```

METISSE:

```bash
export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_v1_multiZ/Hydrogen

OSPE_STELLAR_ENGINE=METISSE \
OSPE_STELLAR_Z=0.0142857 \
  ./scripts/run_case.sh examples/coupled_sse_2msun_wd 1
```

The folder name still says `coupled_sse` because it came from the original SSE setup, but the runtime environment variable chooses the backend.

## Useful Example Folders

- `examples/minimal_non_sse`: fastest dynamics-only smoke test.
- `examples/minimal_sse`: shortest stellar-evolution smoke test.
- `examples/dynamics_compare`: same initial condition with different dynamical orders.
- `examples/coupled_sse_2msun_wd`: late-time 2 Msun example evolved to a WD.
- `examples/coupled_sse_2msun_hexa_wide_safe`: a 2 Msun evolving star in a wide triple.
- `examples/coupled_sse_5msun_hexa_wide_safe`: a 5 Msun evolving star.
- `examples/coupled_sse_10msun_hexa_wide_safe`: a 10 Msun evolving star.
- `examples/coupled_sse_5plus2msun_inner_hexa_wide_safe`: both inner stars evolve.
- `examples/coupled_sse_70msun_hexa`: a short massive-star/BH-formation style example.

## Compare SSE And METISSE For Single Stars

This makes comparison plots for `1, 5, 20, 40, 70, 100 Msun` at solar and metal-poor metallicity:

```bash
export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_v1_multiZ/Hydrogen
python3 scripts/run_metisse_student_grid.py
```

Include the super-solar MIST grids with:

```bash
python3 scripts/run_metisse_student_grid.py --include-super-solar
```

By default it writes to:

```text
/Volumes/Crucial X9/POSPE_hexa_METISSE_student_examples/
```

if the external SSD is mounted, otherwise `outputs/metisse_student_grid/`. Keep generated plots and outputs out of the repo history.

For a quick test:

```bash
python3 scripts/run_metisse_student_grid.py \
  --mass 1 --mass 20 \
  --outdir outputs/smoke_metisse_grid
```

## Compare SSE And METISSE In A Full Triple

```bash
python3 scripts/compare_triple_configs.py \
  --case-dir examples/coupled_sse_5msun_hexa_wide_safe \
  --case-num 1 \
  --config sse_solar,SSE,0.0142857 \
  --config metisse_solar,METISSE,0.0142857 \
  --metisse-hydrogen-dir "$METISSE_BRIDGE_HYDROGEN_DIR" \
  --outdir outputs/compare_5msun_triple \
  --stem five_msun_sse_vs_metisse
```

## Making Your Own `triple.in`

The easiest way is to copy an example folder:

```bash
cp -r examples/coupled_sse_5msun_hexa_wide_safe my_test
```

Then edit:

```text
my_test/triple.in1
```

The main parameter line is:

```text
m1 m2 m3 R1 R2 spin1 spin2 beta beta2 gamma gamma2 a1 a2 e1 e2 g1 g2 i t_i age_Myr idum
```

Units:

- `m1, m2, m3`: solar masses.
- `R1, R2`: solar radii in the input file.
- `spin1, spin2`: spin periods in days.
- `a1, a2`: AU.
- `e1, e2`: eccentricities.
- angles: degrees.
- `t_i`: years.
- `age_Myr`: final integration time in Myr.

Important convention:

```text
0 = yes/on
1 = no/off
```

So `HEXADECAPOLE = 0` means the hexadecapole terms are on.

## Making Many `triple.in` Files

For a population or parameter grid, write a CSV table and run:

```bash
python3 scripts/build_triple_inputs.py \
  examples/input_tables/minimal_cases.csv \
  outputs/population_ics \
  --flat
```

This creates:

```text
outputs/population_ics/triple.in1
outputs/population_ics/triple.in2
outputs/population_ics/manifest.csv
```

Then run one system with:

```bash
OSPE_STELLAR_ENGINE=METISSE \
OSPE_STELLAR_Z=0.0142857 \
  ./octupole outputs/population_ics/ 1 > outputs/output_1.txt 2> outputs/diagnostics_1.txt
```

The CSV columns are shown directly in `examples/input_tables/minimal_cases.csv`.

## Plotting And Reading Output

For a quick script plot:

```bash
python3 scripts/plot_system_timeseries.py \
  1 \
  --output-dir examples/minimal_non_sse \
  --savebase outputs/minimal_non_sse_timeseries
```

For notebook-style analysis, open:

```text
notebooks/read_and_plot_example_output.ipynb
notebooks/sse_2msun_wd_example.ipynb
```

These notebooks are intentionally basic. They are there so you can copy the dataframe/plotting pattern into your own analysis.

## Restarting A Run

To restart a system, make a new `triple.inN` from the last row of the old
`output_N.txt`.

Use the last output row for the current orbit, spin, radii, and current time:

- set `t_i` to the last output time in years.
- set `age_Myr` to the new final time you want to integrate to.
- set `R1` and `R2` from the last output row, converted from AU to solar radii.
- set `a1`, `a2`, `e1`, `e2`, inclinations, spin periods, and arguments from the last output row.

Important METISSE/SSE convention: if a star is still actively evolved
(`SSE1`, `SSE2`, or `SSE3` is `0`), keep that star's input mass equal to the
original track mass from the first `triple.in`, not the current evolved mass in
the output file. The code uses that mass to reconstruct the same stellar track
after restart. The current radius is still read from the restart input and is
preserved at the restart boundary.

The plotting script can stitch multiple output directories together:

```bash
python3 scripts/plot_system_timeseries.py \
  1 \
  --output-dir original_run \
  --output-dir restart_run \
  --savebase outputs/restarted_system
```

## Common Problems

- `./octupole` is missing: run `make CC=clang`.
- `SSE/sse_cl` is missing: run `cd SSE && make -B sse_cl`.
- `METISSE_bridge/sse_cl_metisse` is missing: run `cd METISSE_bridge && make`.
- METISSE says it cannot find tracks: set `METISSE_BRIDGE_HYDROGEN_DIR`.
- A run stops at Roche/contact: that can be physical. Check the diagnostics file before assuming it crashed.

## Git Hygiene

Please do not commit:

- output files
- diagnostics files
- generated plots
- MIST/METISSE track grids
- notebooks with huge embedded outputs

Put generated material under `outputs/`, which is ignored by git.
