# METISSE Bridge

This folder is the small layer that lets OSPE use METISSE while keeping the old
SSE-style interface.

OSPE already knows how to call a helper program, read a stellar-evolution table,
and interpolate mass, radius, stellar type, spin, and luminosity as the triple
evolves. The bridge keeps that same contract, but the helper is built from
METISSE/BSE-METISSE source instead of the original SSE helper.

## What You Need

You need:

- the root OSPE executable, `octupole`
- the METISSE helper, `METISSE_bridge/sse_cl_metisse`
- a METISSE-compatible Hydrogen track directory

The track directory is not stored in git because it is large. Before running
METISSE, set:

```bash
export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_v1_multiZ/Hydrogen
```

For helium-star tracks, you can also set:

```bash
export METISSE_BRIDGE_HELIUM_DIR=/path/to/MIST_v1_multiZ/Helium
```

If the helium directory is not set, METISSE can fall back to SSE-style helium
star formulae. For most first tests, the Hydrogen directory is the important
one.

## Build

From this directory, with `gfortran` available on `PATH`:

```bash
make clean
make
```

The compiler can also be selected through the environment or on the command
line:

```bash
FC=/path/to/gfortran make clean all
make clean all FC=/path/to/gfortran
```

Always run `make clean` after changing compilers. Fortran `.mod` files are
compiler-specific, and Make cannot detect a compiler change by itself.

On a module-based cluster such as Hoffman2, a clean GCC 11.3 build is:

```bash
module load gcc/11.3.0
which gfortran
gfortran --version
make clean
make FC="$(command -v gfortran)"
```

Use the locally available GCC module name if it differs. On macOS, the runtime
library directory defaults to `/Applications/mesasdk/lib`; override
`MESA_LIB_DIR` if the selected compiler uses another runtime directory.

## Quick Test

After the helper builds, try:

```bash
export OSPE_STELLAR_Z=0.0142857
export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_v1_multiZ/Hydrogen

./run_sse_cl_metisse.sh 1
```

You should see an SSE-style table printed to the terminal. The first column is
time in Myr. Radius and luminosity are printed in log units, as expected by
OSPE.

## How OSPE Uses It

From the root repo, switch from SSE to METISSE with:

```bash
export OSPE_STELLAR_ENGINE=METISSE
export OSPE_STELLAR_Z=0.0142857
export METISSE_BRIDGE_HYDROGEN_DIR=/path/to/MIST_v1_multiZ/Hydrogen

./octupole examples/coupled_sse_5msun_hexa_wide_safe/ 1
```

If `OSPE_STELLAR_ENGINE` is not set, OSPE uses the original SSE path. That makes
it easy to compare the two without changing the input files.

## Unit Contract

This is the important part to not break.

The helper prints:

- times in `Myr`
- masses in `Msun`
- `log10(L/Lsun)`
- `log10(R/Rsun)`
- `log10(Teff/K)`
- BSE/Hurley stellar type codes
- spin in `rad/yr`

OSPE then converts the times to years internally and converts radii from
`Rsun` to AU only when needed.

The `triple.in` files still use:

- masses in `Msun`
- semimajor axes in `AU`
- radii in `Rsun`
- spin periods in `days`
- integration times in `yr`
- stellar age in `Myr`

## Notes

The `vendor/` folder contains the source files needed to build this helper. It
is intentionally kept small: source code yes, old notes and generated figures
no.

Generated outputs should go in `outputs/`, not inside this bridge folder.
