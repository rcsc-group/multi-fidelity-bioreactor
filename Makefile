# ────────────────────────────────────────────────────────────────────────────────
#  Rocking Bioreactor 2D  ◇  Unified Makefile
# ────────────────────────────────────────────────────────────────────────────────
#
#  QUICK START ────────────────────────────────────────────────────────────────
#    $ make                    # build the simulation executable
#    $ make run PARAMS=runs/my_run/params.json   # run one configuration
#
#  COMMON TASKS ────────────────────────────────────────────────────────────────
#  1) Build the simulation binary
#       $ make build
#
#     with custom compile-time flags:
#       $ make build LEVEL=7 DEBUG=1
#
#  2) Build and run with a params.json
#       $ make run PARAMS=runs/my_run/params.json
#
#  3) Submit a SLURM job for one params.json
#       $ make submit PARAMS=runs/my_run/params.json
#       $ make submit PARAMS=runs/my_run/params.json DRYRUN=1   # dry-run only
#
#  NOTEBOOK HOOK ──────────────────────────────────────────────────────────────
#       $ make hooks        # install pre-commit check for internal/diary.md and internal/BACKLOG.md
#
#  HOUSE-KEEPING ───────────────────────────────────────────────────────────────
#       $ make clean        # remove build artifacts
#       $ make deepclean    # nuke build/, patched headers, logs
#
#  OVERRIDABLE VARIABLES ───────────────────────────────────────────────────────
#       LEVEL       mesh refinement level (default 8; use 4–5 for quick tests)
#       DEBUG=1     add -g -O0
#       DRYRUN=1    print sbatch command without submitting
#       PARAMS      path to params.json (required for 'run' and 'submit')
#
#  ENVIRONMENT ─────────────────────────────────────────────────────────────────
#       BASILISK    Basilisk's src/ folder; qcc is $BASILISK/qcc. Default: the
#                   OSCAR build (scripts/paths.py). Else qcc from PATH.
#
#  Maintainer: Elvis Aguero    │   Last update: <2026-05-04>
# ────────────────────────────────────────────────────────────────────────────────


# ==========================================================
#  Locate qcc
#  Prefer the persistent-storage-built qcc over any spack module because
#  the spack-installed qcc on OSCAR has a hardcoded dead build-
#  time path (/tmp/yliu385/spack-stage/…) and cannot find its
#  own headers.  This build uses the real $BASILISK path.
#  NOTE: previously built under ~/scratch/basilisk, but /oscar/scratch is
#  purged of files not modified within ~30 days -- Basilisk itself is only
#  ever read from (compiled against), never modified after install, so it
#  silently looked "stale" and got swept. Rebuilt 2026-07-14 under the
#  persistent /oscar/data/dharri15 allocation instead.
# ==========================================================
BASILISK ?= /oscar/data/dharri15/eaguerov/basilisk/src
ifneq ($(wildcard $(BASILISK)/qcc),)
  QCC := $(BASILISK)/qcc
else
  QCC := $(shell command -v qcc 2>/dev/null)
  ifeq ($(QCC),)
    $(error "qcc not found. Set BASILISK to Basilisk's src/ folder, or put qcc on PATH.")
  endif
  # qcc from PATH: its folder is Basilisk's src/
  BASILISK := $(patsubst %/,%,$(dir $(QCC)))
endif
# qcc reads BASILISK to find Basilisk's headers
export BASILISK


# ==========================================================
#  Compiler flags
# ==========================================================
DEBUG ?= 0
ifeq ($(DEBUG),1)
  CFLAGS = -g -O0
else
  CFLAGS = -O2
endif
# -lm deliberately NOT here: CFLAGS is placed before the source file on the
# link line, so a linker that resolves libs strictly left-to-right (modern
# binutils) sees -lm before anything references it and leaves math symbols
# (sqrt, pow, sincos, ...) unresolved. -lm must come last -- see LDFLAGS.
CFLAGS += -w -fopenmp -Wall -autolink

UNAME_S := $(shell uname -s)
ifeq ($(UNAME_S),Darwin)
  OPENGLIBS = -lfb_tiny -framework OpenGL
else
  OPENGLIBS = -lfb_tiny -lGL
endif
LDFLAGS = -L$(BASILISK)/gl -lglutils $(OPENGLIBS) -lm


# ==========================================================
#  Paths
# ==========================================================
SRC_DIR    = src
BUILD_DIR  = build

SIM_SRC    := $(SRC_DIR)/BioReactor.c
EXECUTABLE := $(BUILD_DIR)/BioReactor

SRC_HEADERS := $(wildcard $(SRC_DIR)/*.h)


# ==========================================================
#  Build targets
# ==========================================================
.PHONY: all build
all: build

build: $(EXECUTABLE)

$(EXECUTABLE): $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(QCC) $(CFLAGS) $< -o $@ $(LDFLAGS)

# Cross-level warm-start binary: restores a checkpoint written at a COARSER
# fidelity and refine()s it onto this run's finer grid (diary.md 2026-09-10,
# and 2026-09-14 for the fs ordering bug that made it silently wrong until
# then). Serial; used by tests/verification/test_cross_level_warmstart.py.
.PHONY: build-crosslevel
build-crosslevel: $(BUILD_DIR)/BioReactor-crosslevel

$(BUILD_DIR)/BioReactor-crosslevel: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(QCC) $(CFLAGS) -DCROSS_LEVEL_WARMSTART=1 $< -o $@ $(LDFLAGS)

# Health-check binary: identical to production but compiled with DIAGNOSTICS=1.
# Writes pressure_diag.dat per run; not for production use.
.PHONY: build-health
build-health: $(BUILD_DIR)/BioReactor-health

$(BUILD_DIR)/BioReactor-health: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(QCC) $(CFLAGS) -DDIAGNOSTICS=1 $< -o $@ $(LDFLAGS)

# Video binary: compiled with VIDEOS=1. Produces mp4s in the run directory.
# Requires a display/OpenGL context; use the SLURM video template (offscreen via Mesa).
.PHONY: build-video
build-video: $(BUILD_DIR)/BioReactor-video

$(BUILD_DIR)/BioReactor-video: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	$(QCC) $(CFLAGS) -DVIDEOS=1 $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm


# MPI binary: compiled with _MPI=1 using mpicc as the CC99 backend.
# Requires OpenMPI to be loaded: module load openmpi
# Submit via slurm_mpi_template.sh (uses srun --mpi=pmix).
# Do NOT use OMP_NUM_THREADS with this binary; parallelism is MPI-only.
.PHONY: build-mpi
build-mpi: $(BUILD_DIR)/BioReactor-mpi

$(BUILD_DIR)/BioReactor-mpi: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	if command -v mpicc >/dev/null 2>&1; then :; \
	elif command -v module >/dev/null 2>&1; then module load openmpi; fi && \
	CC99='mpicc -std=c99 -D_XOPEN_SOURCE=700 -D_GNU_SOURCE=1' \
	$(QCC) $(CFLAGS) -D_MPI=1 $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm

# Lean sweep binary: MPI, one tracer. The mixing and kLa sweeps read only c2
# (dtmix) and oxy (kLa); c, c1 and c3 each cost two VOF-advected fields and a
# multigrid diffusion solve every timestep. Dropping them is worth ~41%
# (fc70305). EXTRA_TRACERS defaults to 1 in the source and no target passed 0
# until now, so that saving was documented in a comment and never built.
.PHONY: build-mpi-lean
build-mpi-lean: $(BUILD_DIR)/BioReactor-mpi-lean

$(BUILD_DIR)/BioReactor-mpi-lean: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	if command -v mpicc >/dev/null 2>&1; then :; \
	elif command -v module >/dev/null 2>&1; then module load openmpi; fi && \
	CC99='mpicc -std=c99 -D_XOPEN_SOURCE=700 -D_GNU_SOURCE=1' \
	$(QCC) $(CFLAGS) -D_MPI=1 -DEXTRA_TRACERS=0 $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm

# Record/replay pair (scripts/replay.py): store the flux of a developed flow once, then solve only f, oxygen and
# the tracer on it. See docs_site/how-to/replay-scalars.md.
.PHONY: build-mpi-record build-mpi-replay
build-mpi-record: $(BUILD_DIR)/BioReactor-mpi-record
build-mpi-replay: $(BUILD_DIR)/BioReactor-mpi-replay

$(BUILD_DIR)/BioReactor-mpi-record: FLUX_FLAG = -DRECORD_FLUX=1
$(BUILD_DIR)/BioReactor-mpi-replay: FLUX_FLAG = -DREPLAY_FLUX=1
$(BUILD_DIR)/BioReactor-mpi-record $(BUILD_DIR)/BioReactor-mpi-replay: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	if command -v mpicc >/dev/null 2>&1; then :; \
	elif command -v module >/dev/null 2>&1; then module load openmpi; fi && \
	CC99='mpicc -std=c99 -D_XOPEN_SOURCE=700 -D_GNU_SOURCE=1' \
	$(QCC) $(CFLAGS) -D_MPI=1 -DEXTRA_TRACERS=0 $(FLUX_FLAG) $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm

# 3D binary: MPI, octree grid. Kim's Fig. A.18 compares 2D against 3D to
# justify running the study in 2D, so reproducing that justification needs a
# 3D build. The source needs no changes -- the embedded bag is a function of
# x and y only, so it extrudes into a slab and the liquid volume comes out
# identical (0.286 at both dimensionalities, measured 2026-09-16).
.PHONY: build-mpi-3d
build-mpi-3d: $(BUILD_DIR)/BioReactor-mpi-3d

$(BUILD_DIR)/BioReactor-mpi-3d: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	if command -v mpicc >/dev/null 2>&1; then :; \
	elif command -v module >/dev/null 2>&1; then module load openmpi; fi && \
	CC99='mpicc -std=c99 -D_XOPEN_SOURCE=700 -D_GNU_SOURCE=1' \
	$(QCC) -grid=octree $(CFLAGS) -D_MPI=1 -DEXTRA_TRACERS=0 $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm

# Figure-set binary: MPI, all four initial tracer configurations. Kim's Figs. 5
# and 6 compare top half / left half / circle / line, which are four soluble
# tracers advected by the same flow -- one run rather than four.
.PHONY: build-mpi-figset
build-mpi-figset: $(BUILD_DIR)/BioReactor-mpi-figset

$(BUILD_DIR)/BioReactor-mpi-figset: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	if command -v mpicc >/dev/null 2>&1; then :; \
	elif command -v module >/dev/null 2>&1; then module load openmpi; fi && \
	CC99='mpicc -std=c99 -D_XOPEN_SOURCE=700 -D_GNU_SOURCE=1' \
	$(QCC) $(CFLAGS) -D_MPI=1 -DEXTRA_TRACERS=1 $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm

# Gold-standard production binary: MPI parallelism + inline video generation.
# This is the default binary for all sweeps and SLURM submissions.
.PHONY: build-mpi-video
build-mpi-video: $(BUILD_DIR)/BioReactor-mpi-video

$(BUILD_DIR)/BioReactor-mpi-video: $(SIM_SRC) $(SRC_HEADERS)
	@mkdir -p $(BUILD_DIR)
	if command -v mpicc >/dev/null 2>&1; then :; \
	elif command -v module >/dev/null 2>&1; then module load openmpi; fi && \
	CC99='mpicc -std=c99 -D_XOPEN_SOURCE=700 -D_GNU_SOURCE=1' \
	$(QCC) $(CFLAGS) -D_MPI=1 -DVIDEOS=1 $< -o $@ -L$(BASILISK)/gl -lglutils -lfb_tiny -lm


# ==========================================================
#  Run / submit targets
# ==========================================================
PARAMS ?=

.PHONY: run
run: $(EXECUTABLE)
ifndef PARAMS
	$(error PARAMS is not set. Usage: make run PARAMS=runs/my_run/params.json)
endif
	cd $(dir $(PARAMS)) && $(abspath $(EXECUTABLE)) $(notdir $(PARAMS))

.PHONY: submit
submit:
ifndef PARAMS
	$(error PARAMS is not set. Usage: make submit PARAMS=runs/my_run/params.json)
endif
	@# Through simulate.py: it refuses a run that already exists with the same key (scripts/run_key.py).
	@RUNS_ROOT=$$(dirname $$(dirname $(PARAMS))); \
	if [ "$(DRYRUN)" = "1" ]; then \
	    echo "[DRYRUN] uv run python scripts/simulate.py $(PARAMS) --slurm --template config/slurm_template.sh --runs-root $$RUNS_ROOT"; \
	else \
	    uv run python scripts/simulate.py $(PARAMS) --slurm --template config/slurm_template.sh --runs-root $$RUNS_ROOT; \
	fi


# ==========================================================
#  Clean targets
# ==========================================================
.PHONY: clean deepclean
clean:
	rm -rf $(BUILD_DIR)

deepclean: clean
	rm -rf logs runs/*/Data_all runs/*/*.dat


# ==========================================================
#  Figure targets  (cheap postprocessing — no simulation)
#
#  Usage:
#    make figures                    — regenerate everything
#    make heatmaps                   — all 4 sweep heatmaps
#    make convergence                — all 4 convergence PDFs
#    make overlay                    — Kim Fig 13(a) tau overlay
#
#    make heatmap-theta-l8           — one sweep at a time
#    make convergence-fill-l7
#
#  Notes:
#    Each heatmap target passes --sweep-type so the theta sweep
#    only writes the theta heatmap and the fill sweep only writes
#    the fill heatmap (avoids near-empty figures with white stripes).
#
#    Convergence plots read run_ids from _sweep_metadata.json.
#    The L7-theta metadata was backfilled from input.csv (Jun 2026).
#
#    All figures read results.json files from runs/ — re-run
#    postprocessing first if KPI values change.
# ==========================================================

UV     = uv run python
SC     = scripts
EXP    = experiments

THETA_FILL ?= 0.5
FILL_THETA ?= 7.0

.PHONY: figures heatmaps convergence overlay \
        heatmap-theta-l8 heatmap-fill-l8 heatmap-theta-l7 heatmap-fill-l7 \
        convergence-theta-l8 convergence-fill-l8 convergence-theta-l7 convergence-fill-l7

figures: heatmaps convergence overlay

# ── heatmaps ──────────────────────────────────────────────────────────────────
heatmaps: heatmap-theta-l8 heatmap-fill-l8 heatmap-theta-l7 heatmap-fill-l7

heatmap-theta-l8:
	$(UV) $(SC)/plot_heatmaps.py --fidelity 8 --exp-suffix theta_l8_mpi_ckpt \
	    --sweep-type theta --theta-fill $(THETA_FILL) --fill-theta $(FILL_THETA)

heatmap-fill-l8:
	$(UV) $(SC)/plot_heatmaps.py --fidelity 8 --exp-suffix fill_l8_mpi_ckpt \
	    --sweep-type fill --theta-fill $(THETA_FILL) --fill-theta $(FILL_THETA)

heatmap-theta-l7:
	$(UV) $(SC)/plot_heatmaps.py --fidelity 7 --exp-suffix theta_l7_mpi_ckpt \
	    --sweep-type theta --theta-fill $(THETA_FILL) --fill-theta $(FILL_THETA)

heatmap-fill-l7:
	$(UV) $(SC)/plot_heatmaps.py --fidelity 7 --exp-suffix fill_l7_mpi_ckpt \
	    --sweep-type fill --theta-fill $(THETA_FILL) --fill-theta $(FILL_THETA)

# ── convergence ───────────────────────────────────────────────────────────────
convergence: convergence-theta-l8 convergence-fill-l8 convergence-theta-l7 convergence-fill-l7

convergence-theta-l8:
	$(UV) $(SC)/plot_convergence.py \
	    --experiment $(EXP)/sweep_fb_theta_l8_mpi_ckpt \
	    --out $(EXP)/sweep_fb_theta_l8_mpi_ckpt/figures/convergence_sweep_fb_theta_l8_mpi_ckpt.pdf

convergence-fill-l8:
	$(UV) $(SC)/plot_convergence.py \
	    --experiment $(EXP)/sweep_fb_fill_l8_mpi_ckpt \
	    --out $(EXP)/sweep_fb_fill_l8_mpi_ckpt/figures/convergence_sweep_fb_fill_l8_mpi_ckpt.pdf

convergence-theta-l7:
	$(UV) $(SC)/plot_convergence.py \
	    --experiment $(EXP)/sweep_fb_theta_l7_mpi_ckpt \
	    --out $(EXP)/sweep_fb_theta_l7_mpi_ckpt/figures/convergence_sweep_fb_theta_l7_mpi_ckpt.pdf

convergence-fill-l7:
	$(UV) $(SC)/plot_convergence.py \
	    --experiment $(EXP)/sweep_fb_fill_l7_mpi_ckpt \
	    --out $(EXP)/sweep_fb_fill_l7_mpi_ckpt/figures/convergence_sweep_fb_fill_l7_mpi_ckpt.pdf

# ── overlay ───────────────────────────────────────────────────────────────────
overlay:
	$(UV) $(SC)/plot_kim_overlay_tau.py


# ==========================================================
#  Git hooks
#  Copies the tracked hook into .git/hooks (no git config change). Re-run
#  after editing scripts/hooks/pre-commit.
# ==========================================================
.PHONY: hooks
hooks:
	install -m 755 scripts/hooks/pre-commit $$(git rev-parse --git-path hooks)/pre-commit
	@echo "installed pre-commit (internal/diary.md, internal/BACKLOG.md freshness)"
