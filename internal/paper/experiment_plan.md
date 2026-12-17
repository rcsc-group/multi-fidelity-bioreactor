# Experiment plan for the paper draft (for approval; nothing is submitted)

Each item closes one `\tbd{}` in `main.tex`. Costs are estimates from measured sacct medians
(diary 2026-11-04 cost audit; 2026-11-08 measured costs): L9 cold run about 500 core-h, L9 warm run about 350,
L9 coupled cycle about 3 core-h, L10 full cold run about 4,500, L10 30-cycle continuation about 1,800. Uncertainty of
each estimate: about +-50 % (rpm changes the cost per cycle about 4x across the window).

| ID | Closes | What | Runs | Core-h (est.) | Power / what would falsify |
|---|---|---|---|---|---|
| E1a | MF headline is selected on the test set | k-fold cross-validation over the pooled L9 runs (20 design + 33 test), same chain, same cheap runs; fixed fold seed written before the run | 0 (refits only) | ~5 (CPU) | Shear saving falsified if the chain is not better than L9-only in most folds |
| E1b | Fresh test set | 16 new L9 runs on a space-filling design that no model has seen; warm start from L8 with the streaming settling rule | 16 L9 | ~6,000-8,000 | Same as E1a on data no one has seen; the decisive test |
| E2 | Mechanism (numerical diffusion sets the scalar error) | Diffusivity scan x1 / x10 at L9 and L10, two conditions, same release protocol; positive control on a resolved case first | 4 L9 + 4 L10 continuations | ~9,000 | Hypothesis falsified if L10 scalars move with D as theory predicts and L9 does not, or neither moves |
| E3 | Replay limits | L9 record + replay at a second periodic condition, and a seam test (state at loop end vs start, flux continuity) at the aperiodic 37.5 rpm | 4 record + 4 replay | ~600 | Replay rule (check period scatter first) falsified if a low-scatter flow drifts |
| E4 | Scalar warm-up bias of the production L9 set | Re-release the drifted L9 runs (about 15 of 50) after the streaming flow settles; or all 53 | 15 (or 53) continuations | ~1,700 (or ~6,000) | Decides whether the MF scalar result changes with settled data |
| E5 | Cost saved per warm start | From sacct and the X9 pairs; no new runs | 0 | 0 | - |
| E6 | Grid convergence | Cold L10 at two conditions; optional L11 at one | 2 L10 (+1 L11) | ~9,000 (+~50,000) | Convergence order identifiable or not; L11 needed for a numerical-uncertainty bound |
| E7 | Scalar scatter at fine level | Fine rpm grid at L9, angle 7, 21 points, plus 3 L10 pairs | 21 L9 + 3 L10 | ~16,000 | Scatter shrinks with level -> numerical; persists -> physical structure |
| E8 | Measurement check | Confirm the definition of the dissipation quantity (edr_max_t) in postprocess.py | 0 | 0 | - |

Totals: zero-compute items E1a, E5, E8. Core set (E1a, E1b, E3, E4 partial): ~8,000-10,000 core-h.
Mechanism + convergence (E2, E6 without L11, E7): ~34,000 core-h. L11: ~50,000 more.

Suggested order: E8, E1a, E5 (free) -> E3, E4 (cheap) -> E1b -> E2 -> E6/E7.
All runs: sbatch only, Genoa nodes for L9, exclude node2356/2410/2411, never mbessa-condo.
