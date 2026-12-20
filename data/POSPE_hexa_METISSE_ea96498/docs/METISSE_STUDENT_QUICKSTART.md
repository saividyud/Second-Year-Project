# POSPE+METISSE Student Quickstart

Build from the repo root:

```bash
make CC=clang
cd SSE && make -B sse_cl
cd ../METISSE_bridge && make
cd ..
```

Keep MIST tracks outside git. On the lab Mac, use:

```bash
export METISSE_BRIDGE_HYDROGEN_DIR="/Volumes/Crucial X9/POSPE_hexa_METISSE_grids/MIST_v1_multiZ/Hydrogen"
scripts/setup_mist_hydrogen_grids.sh "$METISSE_BRIDGE_HYDROGEN_DIR"
```

Available hydrogen-grid metallicities:

- `Z=0.00451753`, `[Fe/H]=-0.50`
- `Z=0.00803343`, `[Fe/H]=-0.25`
- `Z=0.0142857`, `[Fe/H]=0.00`
- `Z=0.0254039`, `[Fe/H]=+0.25`
- `Z=0.0451753`, `[Fe/H]=+0.50`

Run a single METISSE helper track:

```bash
OSPE_STELLAR_Z=0.0254039 METISSE_BRIDGE_HYDROGEN_DIR="$METISSE_BRIDGE_HYDROGEN_DIR" \
  METISSE_bridge/run_sse_cl_metisse.sh 20
```

Generate the 1-100 Msun SSE/METISSE comparison plots:

```bash
python3 scripts/run_metisse_student_grid.py --include-super-solar
```

Run a full triple comparison:

```bash
python3 scripts/compare_triple_configs.py \
  --case-dir examples/coupled_sse_70msun_hexa \
  --case-num 1 \
  --config sse_solar,SSE,0.0142857 \
  --config metisse_solar,METISSE,0.0142857 \
  --config sse_supersolar_Z0p0254039,SSE,0.0254039 \
  --config metisse_supersolar_Z0p0254039,METISSE,0.0254039 \
  --metisse-hydrogen-dir "$METISSE_BRIDGE_HYDROGEN_DIR" \
  --outdir "/Volumes/Crucial X9/POSPE_hexa_METISSE_student_examples/triple_70Msun_supersolar"
```

If the METISSE helper fails with a missing track directory, set
`METISSE_BRIDGE_HYDROGEN_DIR` to the folder containing `format_mist.dat` and the
`Z*_MIST_metallicity.in` files. Helium tracks are optional in these examples;
without `METISSE_BRIDGE_HELIUM_DIR`, METISSE falls back to SSE formulae for
helium-star phases.
