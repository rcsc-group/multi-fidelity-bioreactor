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

## Where it is valid

**Selection rule. Use the replay if both are true; else run the coupled solver.**

1. You need more than about 7 rocking periods. The speed-up is about N / (5 + N / 3.3) for N periods (4 recorded and 1
   before the release at full cost, then 3.3 times cheaper per period at level 9).
2. The rocking angle is 2.38 degrees or more (up to 7 degrees, 15 to 37.5 rpm).

`replay.py submit` warns below 2.38 degrees. The angle limit is fitted to the runs below: it fails on none of them, and
no independent run has tested it.

This comes from level 9, at 12 operating conditions. A *matched* coupled run starts from the same checkpoint and
releases the scalars at the same time as the replay.

| Compared with | Conditions | Result |
|---|---|---|
| matched coupled run | the 6 that failed the first comparison | 5 within 1.2 % for kLa at C* = 0.10 and 0.25 and 0.7 % for the mixing time |
| one coupled run with another release time | the other 6 | all available values within 5 % |

The sixth matched condition is 36.38 rpm and 2 degrees: kLa at 0.25 is 26 % low there (21 % with 16 recorded periods,
22 % without the reset of the volume fraction, 26 % without compression). One pass over a 42-period record, with no
restart, equals the coupled run: repeating a short record causes the error.

Optional check where you doubt it: replay a 4-period and a 16-period record and compare kLa at C* = 0.25. They differed
by 6.8 % at the failing condition and by 1.8 % at two passing ones (37.5 rpm, 4.55 degrees; level 8, 36.38 rpm, 2
degrees). Three cases only, and the check costs about as much as the coupled run at 42 periods.

Limits of this evidence:

- No angle between 2 and 2.38 degrees was tested, and only one condition at 2 degrees.
- The 6 conditions that passed the first comparison have no matched run.
- kLa at C* = 0.50 is not verified at level 9: no coupled run there reaches it.
- Level 10 is not tested.
- The coupled result itself moves with the release time, by up to 49 % for kLa at 0.25 (37.5 rpm, 4.55 degrees).

Cost at level 9: 48 core-hours per condition against 146 for the coupled run, both from a developed flow.

## What is in the record

The full record is one file per MPI rank, `flux_rec.<pid>.bin`. The compressed one is `flux_rom.coef` plus one
`flux_rom.<pid>.bin` per rank. Both layouts are in `src/replay.h`, and `scripts/rom_pack.py` writes the compressed
one. A record is tied to its rank count: replay with the same `--ntasks`.

Each time the record restarts, the replay puts the volume fraction back to its first value and keeps the amount of
each scalar in the liquid (`-DREPLAY_RESET_F=0` turns this off).
