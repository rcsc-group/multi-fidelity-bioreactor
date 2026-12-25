// JSON parameter reader for BioReactor.c.
// Wraps jsmn (MIT, Serge Zaitsev) to parse params.json into a flat C struct.
// All physics parameters live here; BioReactor.c reads only from BioreactorParams.
//
// Canonical params.json schema (see design spec):
//   fidelity, omega_b, n_harmonics,
//   theta_max[3], phi_angular[3],
//   omega_h, amplitude_h[3], phi_horizontal[3],
//   geometry.{a, b, n}, fill_level
//
// phi_angular[0] is forced to 0.0 at read time (time-origin reference, not a free parameter).

#ifndef PARAMS_READ_H
#define PARAMS_READ_H

#define JSMN_STATIC
#include "jsmn.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N_MAX 3  // maximum number of harmonics; vectors always padded to this length

typedef struct {
  int    fidelity;
  double omega_b;
  int    n_harmonics;
  double theta_max[N_MAX];
  double phi_angular[N_MAX];    // [0] always 0
  double omega_h;
  double amplitude_h[N_MAX];
  double phi_horizontal[N_MAX];
  double geometry_a;
  double geometry_b;
  double geometry_n;
  double fill_level;
  double t_end;                 // simulation end time [non-dim]; default 250.0
  int    n_mix_cycles;          // rocking cycles before oxygen/tracer start; default 80
  int    frames_per_period;     // video-frame cadence (VIDEOS builds only); default 13, 0 means unset.
                                // NOTE: the actual interval is T_per/(N+0.618), deliberately NOT a
                                // divisor of the period -- see BioReactor.c (2026-09-15) for why.
  int    remove_drop;           // droplet/bubble removal (upstream REMOVE_DROP); default 0, matches upstream's own runs
  // Field snapshots (fields/snap_*.bin): u, vorticity, f, tracers and oxygen on
  // a uniform grid, on the video cadence, between these two ABSOLUTE cycle
  // counts. Kim's Figs. 3, 6 and 7 are fields at particular instants -- the
  // phases of one rocking cycle, the instant chi reaches 0.5, the instants
  // C* reaches 0.10/0.25/0.50 -- and none of those instants is known in
  // advance. Recording a window and letting the analysis pick the frame keeps
  // every threshold out of the solver. Both 0 (default) disables the writer.
  double tracer_D_scale;
  double oxy_D_scale;
  double sigma_scale;     // surface tension multiplier (1 = water-air, 0.0728 N/m)
  double snap_start_cycle;
  double snap_end_cycle;
  // Checkpoint restart fields (set by chain.py for restart segments; 0 for fresh runs)
  // restart_continue distinguishes the TWO things a restart can mean:
  //   0 (default) NEW EXPERIMENT. The restored state is a warm start for a
  //               DIFFERENT condition (chain.py's parameter sweeps). Soluble
  //               tracers are zeroed and re-injected n_mix_cycles later, so
  //               each segment runs its own tracer/oxygen experiment.
  //   1           CONTINUATION. The segment continues ONE experiment across a
  //               walltime boundary: tracers keep their restored values and
  //               are NOT re-injected. Required for any mixing-time (Fig 9/10)
  //               or kLa (Fig 11/12) run too long for a single job.
  // Default 0 preserves the existing sweep behaviour exactly.
  int    restart_continue;
  double t_checkpoint;               // absolute non-dim time of the restored checkpoint
  double omega_b_prev;               // omega_b of the segment that wrote the checkpoint
  // Smooth-step motion interpolation: prev values for all sweepable motion params.
  // C code interpolates from *_prev → current over N_RAMP_CYCLES via smooth-step.
  // For fresh runs these stay 0, reproducing the original cold-start amplitude ramp.
  double theta_max_prev[N_MAX];
  double phi_angular_prev[N_MAX];
  double amplitude_h_prev[N_MAX];
  double phi_horizontal_prev[N_MAX];
  double omega_h_prev;
  int    has_prev_keys;   // 1 if params.json sets any *_prev key (only allowed with an old label; forcing_state.h)
  // Flux record/replay (compile-time -DRECORD_FLUX / -DREPLAY_FLUX; see BioReactor.c). Ignored by the
  // default build. t_rec0 < 0 means "unset": the record starts at the release time t_mix.
  double t_rec0;                     // absolute non-dim time at which recording starts
  int    n_rec_periods;              // RECORD: periods recorded after t_rec0. REPLAY: periods of the record used (0 = all)
  int    replay_loop;                // REPLAY: 1 = wrap to the first recorded step when the record ends
  int    replay_scalar_level;        // REPLAY: level of the grid the scalars (and f) live on; 0 or <= fidelity = the flow level
  int    replay_project_flux;        // REPLAY: project the prolonged flux on the fine grid (project())
  double replay_project_tol;         // tolerance of that projection (divergence residual); default 1e-10
  int    replay_diag;                // REPLAY: write replay_diag.txt (divergence of the prolonged flux)
  int    replay_merge;               // REPLAY: > 1 = take that many recorded steps as one, with the time-mean flux
  int    replay_release;             // REPLAY: 1 = drop the dumped scalars, release n_mix_cycles periods after the start
  double replay_cfl;                 // REPLAY: > 0 = a merged step stops before its VOF CFL number passes this
  int    replay_hold;                // REPLAY: > 0 = load the flux only at replay_hold snapshots per period, hold it between (0 = every step)
  char   rec_dir[512];               // directory holding flux_rec.<pid>.bin
} BioreactorParams;

// ── helpers ──────────────────────────────────────────────────────────────────

static int jsoneq(const char *json, jsmntok_t *tok, const char *s) {
  return tok->type == JSMN_STRING
      && (int)strlen(s) == tok->end - tok->start
      && strncmp(json + tok->start, s, tok->end - tok->start) == 0;
}

static double tok_double(const char *json, jsmntok_t *t) {
  char buf[64];
  int len = t->end - t->start;
  if (len >= (int)sizeof(buf)) len = (int)sizeof(buf) - 1;
  memcpy(buf, json + t->start, len);
  buf[len] = '\0';
  return atof(buf);
}

static int tok_int(const char *json, jsmntok_t *t) {
  return (int)tok_double(json, t);
}

// Read a JSON array of up to N_MAX doubles; remaining entries stay at 0.
static void tok_array(const char *json, jsmntok_t *tokens, int arr_idx,
                      double *out, int n_max) {
  jsmntok_t *arr = &tokens[arr_idx];
  int count = arr->size < n_max ? arr->size : n_max;
  for (int i = 0; i < count; i++)
    out[i] = tok_double(json, &tokens[arr_idx + 1 + i]);
}

// ── public API ───────────────────────────────────────────────────────────────

static BioreactorParams params_read(const char *path) {
  BioreactorParams p = {0};  // zero-initialise; pads harmonic vectors to 0
  p.n_harmonics   = 1;         // default: single sinusoid (pure rocking)
  p.t_end         = 250.0;    // default if not present in params.json
  p.n_mix_cycles  = 80;       // default: 80 rocking cycles (upstream hardcoded value)
  p.frames_per_period = 13;   // ~Kim et al.'s cadence; interval is offset off-period (see BioReactor.c)
  p.tracer_D_scale    = 1.0;  // liquid-phase tracer diffusivity multiplier
  p.oxy_D_scale       = 1.0;  // liquid-phase oxygen diffusivity multiplier
  p.sigma_scale       = 1.0;  // surface tension multiplier
  p.snap_start_cycle  = 0.0;  // field snapshots off unless a window is given
  p.snap_end_cycle    = 0.0;
  p.t_rec0            = -1.0; // record start unset: BioReactor.c falls back to t_mix
  strcpy(p.rec_dir, ".");

  FILE *fp = fopen(path, "r");
  if (!fp) {
    fprintf(stderr, "params_read: cannot open '%s'\n", path);
    exit(1);
  }
  fseek(fp, 0, SEEK_END);
  long sz = ftell(fp);
  rewind(fp);
  char *json = (char *)malloc(sz + 1);
  fread(json, 1, sz, fp);
  fclose(fp);
  json[sz] = '\0';

  jsmn_parser parser;
  jsmn_init(&parser);
  // count tokens first
  int ntok = jsmn_parse(&parser, json, sz, NULL, 0);
  if (ntok < 0) {
    fprintf(stderr, "params_read: jsmn_parse failed (%d) on '%s'\n", ntok, path);
    exit(1);
  }
  jsmntok_t *tokens = (jsmntok_t *)malloc(ntok * sizeof(jsmntok_t));
  jsmn_init(&parser);
  jsmn_parse(&parser, json, sz, tokens, ntok);

  // top-level object
  for (int i = 1; i < ntok; i++) {
    if (jsoneq(json, &tokens[i], "fidelity"))
      p.fidelity = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "omega_b"))
      p.omega_b = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "n_harmonics"))
      p.n_harmonics = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "omega_h"))
      p.omega_h = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "fill_level"))
      p.fill_level = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "t_end"))
      p.t_end = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "n_mix_cycles"))
      p.n_mix_cycles = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "frames_per_period"))
      p.frames_per_period = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "remove_drop"))
      p.remove_drop = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "tracer_D_scale"))
      p.tracer_D_scale = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "oxy_D_scale"))
      p.oxy_D_scale = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "sigma_scale"))
      p.sigma_scale = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "snap_start_cycle"))
      p.snap_start_cycle = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "snap_end_cycle"))
      p.snap_end_cycle = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "t_rec0"))
      p.t_rec0 = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "n_rec_periods"))
      p.n_rec_periods = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_loop"))
      p.replay_loop = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_scalar_level"))
      p.replay_scalar_level = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_project_flux"))
      p.replay_project_flux = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_project_tol"))
      p.replay_project_tol = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_diag"))
      p.replay_diag = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_merge"))
      p.replay_merge = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_release"))
      p.replay_release = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_cfl"))
      p.replay_cfl = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "replay_hold"))
      p.replay_hold = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "rec_dir")) {
      jsmntok_t *v = &tokens[++i];
      int len = v->end - v->start;
      if (len >= (int)sizeof(p.rec_dir)) len = (int)sizeof(p.rec_dir) - 1;
      memcpy(p.rec_dir, json + v->start, len);
      p.rec_dir[len] = '\0';
    }
    else if (jsoneq(json, &tokens[i], "theta_max")) {
      tok_array(json, tokens, ++i, p.theta_max, N_MAX);
      i += tokens[i].size;
    }
    else if (jsoneq(json, &tokens[i], "phi_angular")) {
      tok_array(json, tokens, ++i, p.phi_angular, N_MAX);
      i += tokens[i].size;
    }
    else if (jsoneq(json, &tokens[i], "amplitude_h")) {
      tok_array(json, tokens, ++i, p.amplitude_h, N_MAX);
      i += tokens[i].size;
    }
    else if (jsoneq(json, &tokens[i], "phi_horizontal")) {
      tok_array(json, tokens, ++i, p.phi_horizontal, N_MAX);
      i += tokens[i].size;
    }
    else if (jsoneq(json, &tokens[i], "restart_continue"))
      p.restart_continue = tok_int(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "t_checkpoint"))
      p.t_checkpoint = tok_double(json, &tokens[++i]);
    else if (jsoneq(json, &tokens[i], "omega_b_prev")) {
      p.omega_b_prev = tok_double(json, &tokens[++i]);
      p.has_prev_keys = 1;
    }
    else if (jsoneq(json, &tokens[i], "theta_max_prev")) {
      tok_array(json, tokens, ++i, p.theta_max_prev, N_MAX);
      i += tokens[i].size;
      p.has_prev_keys = 1;
    }
    else if (jsoneq(json, &tokens[i], "phi_angular_prev")) {
      tok_array(json, tokens, ++i, p.phi_angular_prev, N_MAX);
      i += tokens[i].size;
      p.has_prev_keys = 1;
    }
    else if (jsoneq(json, &tokens[i], "amplitude_h_prev")) {
      tok_array(json, tokens, ++i, p.amplitude_h_prev, N_MAX);
      i += tokens[i].size;
      p.has_prev_keys = 1;
    }
    else if (jsoneq(json, &tokens[i], "phi_horizontal_prev")) {
      tok_array(json, tokens, ++i, p.phi_horizontal_prev, N_MAX);
      i += tokens[i].size;
      p.has_prev_keys = 1;
    }
    else if (jsoneq(json, &tokens[i], "omega_h_prev")) {
      p.omega_h_prev = tok_double(json, &tokens[++i]);
      p.has_prev_keys = 1;
    }
    else if (jsoneq(json, &tokens[i], "geometry")) {
      // geometry is a nested object; walk its key-value pairs
      i++;  // move to the object token
      int geo_size = tokens[i].size;
      for (int g = 0; g < geo_size; g++) {
        i++;
        if (jsoneq(json, &tokens[i], "a"))
          p.geometry_a = tok_double(json, &tokens[++i]);
        else if (jsoneq(json, &tokens[i], "b"))
          p.geometry_b = tok_double(json, &tokens[++i]);
        else if (jsoneq(json, &tokens[i], "n"))
          p.geometry_n = tok_double(json, &tokens[++i]);
        else
          i++;  // skip unknown geometry keys
      }
    }
  }

  // phi_angular[0] is the time-origin reference — always 0, not a free parameter
  p.phi_angular[0] = 0.0;

  free(tokens);
  free(json);
  return p;
}

#endif // PARAMS_READ_H
