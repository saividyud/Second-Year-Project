Determining populations of systems that can be detected and characterized using photonic lantern spectroastrometry.

## Repository layout

| Folder | Contents |
| --- | --- |
| `src/plsa/` | The library: `PhotonicLanternDevice`, `PhotonicLanternFitting`, `PhotonicLanternNoise`, `PSFCalibration`, `functions` |
| `notebooks/` | Testing and analysis notebooks that use the current library |
| `scripts/` | Python scripts run on Hoffman2 |
| `configs/` | Configuration files for the scripts |
| `slurm/` | SLURM job scripts (logs in `slurm/logs/`, tracked for now) |
| `environment/` | Pinned requirements for the laptop and for Hoffman2 |
| `figures/` | Final plots and animations |
| `archive/` | Outdated notebooks and scripts (run them from the `pre-restructure` git tag) |
| `data/` | Input data for simulations |
| `outputs/` | Simulation results |
| `cache/` | Jitter cache for simulations (not tracked) |

## Setup

From the repository root, after installing the requirements:

    pip install -e .

Then, from any folder:

    from plsa import PhotonicLanternDevice, PhotonicLanternNoise, PSFCalibration, functions
