# Paper draft: where the compute goes (rocking-bioreactor scale-up)

Unpruned draft, first reader the PI. MASTER = Overleaf (project 6b1aaf3f1c1c13ec32d2a897). Working copy:
`/oscar/data/dharri15/eaguerov/Github/bioreactor-paper-overleaf` (git pull before editing; git push after; the push uses
`core.askPass` = ~/.local/bin/overleaf-askpass.sh, which reads OVERLEAF_TOKEN from ~/.zshrc and never prints it).
This folder holds only the tooling: `sbatch build.sbatch` compiles the working copy; `sbatch scripts/figs.sbatch`
(edit the loop) writes figures into the working copy from current data; nothing is hand-edited.

Rules of this draft (user decisions 2026-12-10): bioprocess-journal framing (scale-up design); all methods in, prune
later; no performance numbers in the text (adjectives only); failures and negative results in the SI only; gaps marked
`[TBD]` and costed in `experiment_plan.md`; margin notes (`\pinote`) for the PI.

## Evidence behind each adjective (diary = multi-fidelity-bioreactor/internal/diary.md)

| Claim in main.tex | Evidence |
|---|---|
| Capillary limit sets dt at fine levels | diary 2026-11-14 (sigma/4: dt x2.00 at L8, L9; not at L6); 2026-11-23 H1 |
| Zero-field diffusion gate, bitwise equal | 2026-11-23 "zero-field diffusion gate"; 40/40 guards |
| Sampler, bitwise equal, reductions "fell sharply" | 2026-11-23 sampler verdict; reductions/period 559170 -> 34890 (pre-registered bar missed: bar set wrong) |
| Node type "markedly fewer core-hours" | 2026-11-15 21:10 scaling matrix (Genoa vs Cascade) |
| L10 cost per cell is a level effect, not bandwidth | 2026-11-23 packed vs spread (H6 refuted) |
| Restart ramp-from-rest bug, found by guard suite | 2026-11-13; 2026-11-15 70 L8 reruns; 49 L9 reruns |
| Oscillating QoIs settle fast; streaming does not | 2026-11-21 X9 graded; figure warm (this repo) |
| Warm run matched cold scalars after long settling (one condition) | 2026-11-21 03:20 cross-check at (32.5, 7) |
| Replay: rebuilt flux leaks, hold breaks oxygen, stored flux = DNS | 2026-10-29 pre-registered ladder, T4 grid repeat; Kim solver same pattern |
| Long-loop replay changes no chain conclusion | 2026-10-31 (L8, protocols as published) |
| Replay fails at 37.5 rpm, longer window does not fix | 2026-11-20 R9; 2026-11-21 K=8 |
| MF: shear saves; EDR not at fixed cheap set; scalars worse with few L9 | figure cost_curves (r3_cost_2d_A.json, job 9171547, fixed n7=all, n8=20) |
| Best subset in hindsight misses all-L9 for both scalars | 2026-11-16 r3_subsets (oracle dtmix 22.8 vs 16.0; kLa 14.4 vs 11.6) |
| Rank information L8 -> L9 | figure transfer; 2026-11-16 transfer tells (spearman tau 0.98, EDR 0.86, dtmix 0.73, kLa -0.05) |
| Nonlinear transfer recovers no scalar saving | 2026-11-16 (b) nonlinear grid |
| Diffusivity scan inconclusive | CURRENT STATE, test K |
| Deterministic steep scalar structure at L8 | tests P, R (CURRENT STATE) |
| Measurement faults | 2026-09-15 bag mask (archive); 2026-10-29 seed rule and liquid sums; mixing bias constant factor |
