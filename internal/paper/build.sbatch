#!/bin/bash
#SBATCH -J paper-tex
#SBATCH -p batch
#SBATCH -n 1 -c 1
#SBATCH --mem=2G
#SBATCH -t 00:15:00
#SBATCH --exclude=node2356,node2410,node2411
#SBATCH -o /oscar/data/dharri15/eaguerov/Github/multi-fidelity-bioreactor/internal/paper/build_%j.out
module load texlive/20240312-xnyd
cd /oscar/data/dharri15/eaguerov/Github/bioreactor-paper-overleaf
latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
grep -E 'Warning.*(undefined|Citation)' main.log | sort -u
