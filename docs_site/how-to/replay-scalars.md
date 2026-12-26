# How to get kLa and mixing time from a recorded flow

Oxygen and the tracer do not change the density or the viscosity, so they do not change the flow. When a developed
flow exists already, you can record a few rocking periods of it, compress that record, and solve only the volume
fraction and the scalars on it, repeated until the run is long enough.

## Run it

```bash
make build-mpi-record build-mpi-replay                                   # once per source change
uv run python scripts/replay.py submit runs/my_developed_run --id my_case --dry   # what will be submitted
uv run python scripts/replay.py submit runs/my_developed_run --id my_case
# results: runs/my_case_replay/results.json  (kLa_1T_10, kLa_1T_25, kLa_1T_50, dtmix_0.50)
uv run python scripts/replay.py clean my_case                             # delete the compressed record when done
```

The source run is a finished coupled run with a `checkpoint.dump`. Its flow must be developed. The oxygen and the
tracer are released one period after the checkpoint.

The command submits three jobs, each after the one before:

1. **record**: a coupled run of one period plus 4 recorded periods. It stores the face velocities of every time step.
2. **pack**: a POD of the record (32 phase bins of the period, 32 modes each). It deletes the full record when the
   compressed one is complete (at level 8, about 11 GB becomes 1.1 GB).
3. **replay**: the volume fraction and the scalars only, on the compressed record, repeated. It takes up to 2 recorded
   time steps as one (`--merge`), and fewer where the sum would pass a VOF CFL number of 0.5.

With `--releases 4` the third step is four replays, with the oxygen and the tracer released 0, 1, 2 and 3 periods
after the start, and a small fourth job writes their mean to `runs/my_case_replay/results.json`. kLa and mixing time
depend on the moment of release, so the mean is better than one release (see below).

The replay length comes from the oxygen curve of the source run (1.25 times the periods it took to reach C* = 0.5,
plus 5). If the source run has no such curve, give `--cycles N`.

## When it saves compute

Measured at level 8, mean over 40 operating conditions (15 to 37.5 rpm; 4, 5.5, 7 and 9 degrees), core-hours per
condition:

| Start | Coupled run | Record + pack + replay | Gain |
|---|---|---|---|
| developed flow exists | 11.6 | 4.6 | 2.5x |
| fluid at rest (80 periods of flow development first) | about 32 | about 25 | 1.3x |

The second row is an estimate from the cost of a 230-period run.

## How accurate it is

The coupled solver itself does not repeat to 5 % when the release moves by a few periods, most of all for kLa at
C* = 0.50. So the reference is the mean of five other coupled releases. Sites with all four values within 5 % of it,
of 40: 24 for this method, 25 for one coupled run, and 28 with `--releases 4`. Four releases cost about 11.9
core-hours per condition, the same as one coupled run.

Without the CFL limit, a merge of 4 steps passes only 12 sites and some runs blow up. Keep the default merge of 2.
At the fastest conditions the solver can still warn that the VOF CFL number is above 0.5: those are recorded time
steps that were above it in the coupled run.

At level 9, 12 operating conditions (15 to 37.5 rpm, 2 to 7 degrees) were compared with one coupled run each. Within
5 %: kLa at C* = 0.10 at 8 of 12, kLa at 0.25 at 7 of 11, mixing time at 4 of 6. No coupled run there reaches C* = 0.50.
The coupled result itself moves with the release time, by up to 49 % for kLa at 0.25. So the four conditions with the
largest errors were run again, coupled, with the same release time as the replay. There the method is within 1.2 % for
kLa at 0.10 and 0.25 and within 0.5 % for the mixing time, except at 36.38 rpm and 2 degrees, where kLa at 0.25 is 26 %
low (21 % low with 16 recorded periods: that replay follows the coupled run through its first pass of the record and
drifts after the loop restarts). The other eight conditions have no matched run. Level 10 is not tested. Cost at level 9: 48 core-hours per condition
against 146 for the coupled run, both from a developed flow.

## What is in the record

The full record is one file per MPI rank, `flux_rec.<pid>.bin`. The compressed one is `flux_rom.coef` plus one
`flux_rom.<pid>.bin` per rank. Both layouts are in `src/replay.h`, and `scripts/rom_pack.py` writes the compressed
one. A record is tied to its rank count: replay with the same `--ntasks`.

Each time the record restarts, the replay puts the volume fraction back to its first value and keeps the amount of
each scalar in the liquid (`-DREPLAY_RESET_F=0` turns this off).
