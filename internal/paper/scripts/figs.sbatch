#!/bin/bash
#SBATCH -J paper-figs
#SBATCH -p batch
#SBATCH -n 1 -c 2
#SBATCH --mem=8G
#SBATCH -t 00:30:00
#SBATCH --exclude=node2356,node2410,node2411
#SBATCH -o /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor/internal/paper/scripts/figs_%j.out
cd /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor/internal/paper/scripts
for f in fig_anatomy.py fig_cost_curves.py fig_transfer.py fig_definitions_paper.py; do
  echo "== $f"; uv run --project /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor python $f || echo "FAILED $f"
done
