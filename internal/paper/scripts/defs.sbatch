#!/bin/bash
#SBATCH -J paper-defs
#SBATCH -p batch
#SBATCH -n 1 -c 2
#SBATCH --mem=16G
#SBATCH -t 00:40:00
#SBATCH --exclude=node2356,node2410,node2411
#SBATCH -o /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor/internal/paper/scripts/figs_%j.out
cd /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor/internal/paper/scripts
uv run --project /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor python fig_definitions.py light
