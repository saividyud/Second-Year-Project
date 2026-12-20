#!/bin/bash
# Run this script upon login and shifting into the project directory to set up the environment for running scripts on Hoffman2.
module purge
module load miniforge/26.5.3-0
conda activate .venv
