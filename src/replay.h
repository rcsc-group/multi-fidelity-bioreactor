// replay.h -- Flux record/replay: file format, write (-DRECORD_FLUX) and read (-DREPLAY_FLUX).
// Part of BioReactor.c: included at one fixed place; the place sets the event order.

#if RECORD_FLUX || REPLAY_FLUX
#if REPLAY_FLUX && (VIDEOS || CROSS_LEVEL_WARMSTART)
#error "REPLAY_FLUX has no velocity field: VIDEOS and CROSS_LEVEL_WARMSTART are not available"
#endif

// Record format, one file per rank (<rec_dir>/flux_rec.<pid>.bin), read by scripts/replay_gate.py:
//   file header: char magic[8], int pid, int npe
//   per step   : int i, double t, double dt, long long n, then n*REC_NPC doubles: for each leaf cell and
//                each axis, the left and the right face value of uf (x: uf.x[], uf.x[1]; y: uf.y[], uf.y[0,1]).
// The right/top faces are stored too: on the domain edge they live in a ghost cell, which a leaf-only
// traversal would not reach.
#define REC_NPC (2*dimension)
// The cells a record is made of. Recording: the leaves of the flow grid. Replaying: the cells of the flow
// level params.fidelity, which are the leaves too unless the scalars live on a finer grid
// (params.replay_scalar_level > params.fidelity), where they are the parents of the leaves.
#if REPLAY_FLUX
#define REC_AT_CELL (level == params.fidelity)
#else
#define REC_AT_CELL is_leaf(cell)
#endif
#ifndef REPLAY_PROLONG
#define REPLAY_PROLONG 0
#endif
#define REC_EPS 1e-9                        // relative tolerance when comparing times
// -DREC_KIM_FLUX=1 (with -DRECORD_FLUX; default 0): store ufk = fm*face_value(u) instead of uf. It emulates
// an offline solver that rebuilds the advecting face velocity from the stored cell-centred velocity (not
// divergence-free), to measure the error of that approach. Same record format; uf, u and the run are untouched.
// -DREC_KIM_MASK=1: also set ufk = 0 on faces with fs = 0, as Kim et al.'s Field_define does.
#ifndef REC_KIM_MASK
#define REC_KIM_MASK 0
#endif
#ifndef REC_KIM_FLUX
#define REC_KIM_FLUX 0
#endif
#if REC_KIM_FLUX && !RECORD_FLUX
#error "REC_KIM_FLUX needs RECORD_FLUX"
#endif
#if REC_KIM_FLUX && dimension != 2
#error "REC_KIM_FLUX is 2D only"
#endif
#if REC_KIM_FLUX
face vector ufk[];                          // declared once at file scope
#endif
static const char rec_magic[8] = {'F','L','X','R','E','C','0','1'};
static double t_rec0 = -1., t_rec_end = 1e30;   // record window; set in set_run_window()
static FILE * fp_rec = NULL;

// Leaf cells owned by this rank. foreach_cell() is serial, so the gather/scatter order is the traversal
// order and identical in the recording and the replaying run (same restored tree).
static long long rec_leaf_count (void)
{
  long long n = 0;
  foreach_cell() {
    if (REC_AT_CELL) {
      if (is_local(cell))
        n++;
      continue;
    }
  }
  return n;
}

static void rec_file_name (char * name, size_t len)
{
  snprintf (name, len, "%s/flux_rec.%d.bin", params.rec_dir, pid());
}

static void rec_gather (double * buf)
{
  double * w = buf;
  foreach_cell() {
    if (REC_AT_CELL) {
      if (is_local(cell))
        foreach_dimension() {
#if REC_KIM_FLUX
          *w++ = ufk.x[];
          *w++ = ufk.x[1];
#else
          *w++ = uf.x[];
          *w++ = uf.x[1];
#endif
        }
      continue;
    }
  }
}

static void rec_scatter (const double * buf)
{
  const double * r = buf;
  foreach_cell() {
    if (REC_AT_CELL) {
      if (is_local(cell))
        foreach_dimension() {
          uf.x[]  = *r++;
          uf.x[1] = *r++;
        }
      continue;
    }
  }
}

// -DREC_CHECKSUM=1: weighted sums of f, uf, c2 and oxy at the same point of the step (before the VOF
// advection, after uf is in place) in both modes, into rec_checksum.txt, to find the first step at which a
// replay leaves the recorded run.
#ifndef REC_CHECKSUM
#define REC_CHECKSUM 0
#endif
#if REC_CHECKSUM
static void rec_checksum_to (const char * file)
{
  double cf = 0., cu = 0., cc2 = 0., co = 0., cog = 0., cogn = 0., nz = 0., ntiny = 0., nneg = 0., cf2 = 0.,
    mc2 = 0., mo = 0., mf = 0.;
  foreach (reduction(+:cf) reduction(+:cu) reduction(+:cc2) reduction(+:co) reduction(+:cog) reduction(+:cogn)
           reduction(+:nz) reduction(+:ntiny) reduction(+:nneg) reduction(+:cf2) reduction(+:mc2) reduction(+:mo)
           reduction(+:mf)) {
    // total (liquid + gas) mass of c2 and oxy: the transported variable c = phi1 + phi2 integrates to it
    mc2 += dv()*c2[];
    mo  += dv()*oxy[];
    mf  += dv()*f[];
    cf2 += f[]*f[];
    nz += (f[] == 0.);
    ntiny += (f[] != 0. && fabs (f[]) < 1e-9);
    nneg += (f[] < 0.);
    double w = 1. + 0.37*x + 0.71*y;
    cf  += f[]*w;
    cu  += (uf.x[] + 2.*uf.y[])*w;
    cc2 += c2[]*w;
    co  += oxy[]*w;
    if (f[] == 0.) {              // pure gas cells, and how many of them
      cog  += oxy[]*w;
      cogn += cs[];
    }
  }
  static FILE * fps[2] = {NULL, NULL};
  FILE ** pf_ = file[12] == '_' ? &fps[1] : &fps[0];   // "rec_checksum_norm.txt" vs "rec_checksum.txt"
  FILE * fp = *pf_;
  if (!fp && pid() == 0)
    fp = *pf_ = fopen (file, "w");
  if (fp) {
    fprintf (fp, "%d %.17g %.17g %.17g %.17g %.17g %.17g %.17g %g %g %g %.17g %.17g %.17g %.17g\n", iter, t, cf, cu, cc2, co, cog, cogn, nz, ntiny, nneg, cf2, mc2, mo, mf);
    fflush (fp);
  }
}
static void rec_checksum (void) { rec_checksum_to ("rec_checksum.txt"); }
// where the largest |oxy| is (serial only): position, f, cs, oxy
static void rec_where_max (void)
{
  double big = 0., bx = 0., by = 0., bf = 0., bcs = 0., bo = 0.;
  foreach (serial) {
    if (fabs (oxy[]) > big) {
      big = fabs (oxy[]); bx = x; by = y; bf = f[]; bcs = cs[]; bo = oxy[];
    }
  }
  fprintf (stderr, "where_max i=%d x=%g y=%g f=%g cs=%g oxy=%g\n", iter, bx, by, bf, bcs, bo);
}
#endif
#endif // RECORD_FLUX || REPLAY_FLUX

#if RECORD_FLUX
// Called from event rec_checkpoint at the START of the step that lands on t_rec0, after the release events
// of that step (user events run before the vof/diffusion/projection events of the same step). The dump is
// the state that step starts from, and that step is the first recorded one.
// restore() ends by marking every event of the restored iteration as done, so a restart resumes at the
// NEXT iteration. To resume AT this step the dump is written with iter - 1 in its header (same t).
// p and pf are forced into the dump as in event dump_checkpoint, so that restore() of it is the ordinary
// restart.
static void rec_start (void)
{
  p.nodump = pf.nodump = false;
  iter--;
  dump (file = "replay_start.dump");
  iter++;
  p.nodump = pf.nodump = true;
  if (pid() == 0)
    fprintf (ferr, "record: replay_start.dump written at i=%d t=%.17g\n", iter, t);
  char name[600];
  rec_file_name (name, sizeof name);
  fp_rec = fopen (name, "wb");
  if (!fp_rec) {
    perror (name);
    exit (1);
  }
  int rank = pid(), np = npe();
  fwrite (rec_magic, 1, 8, fp_rec);
  fwrite (&rank, sizeof(int), 1, fp_rec);
  fwrite (&np, sizeof(int), 1, fp_rec);
}

static void rec_write_step (void)
{
  static int first = 1;
  if (first && pid() == 0)
    fprintf (ferr, "record: first step i=%d t=%.17g dt=%.17g\n", iter, t, dt);
  first = 0;
  long long n = rec_leaf_count();
  double * buf = (double *) malloc (n*REC_NPC*sizeof(double));
#if REC_KIM_FLUX
  // foreach_face() also visits the face on the upper domain edge (it lives in a ghost cell), computed from
  // the ghost value of u; boundary() then fills the faces that sit in the halos of the other ranks and of
  // coarser neighbours, so that ufk.x[1] is defined the same way uf.x[1] is.
  // noauto (hence the explicit 2D order x, y): without it qcc calls boundary() on u first, which refreshes
  // the ghost and halo cells of u and changes the coupled run (measured: i = 200 on, L6, 2 ranks). With it,
  // u is only read, as the solver holds it; the faces that reach a ghost or halo cell of u (~0.5 % of them
  // at the first recorded step) use the value u has there.
  foreach_face (x, y, noauto)
    ufk.x[] = (REC_KIM_MASK && !fs.x[]) ? 0. : fm.x[]*face_value (u.x, 0);   // mask: Kim TracerTest_test.c:930
  boundary ((scalar *){ufk});
#endif
  rec_gather (buf);
  int hi = iter;
  double ht = t, hdt = dt;
  fwrite (&hi, sizeof(int), 1, fp_rec);
  fwrite (&ht, sizeof(double), 1, fp_rec);
  fwrite (&hdt, sizeof(double), 1, fp_rec);
  fwrite (&n, sizeof(long long), 1, fp_rec);
  fwrite (buf, sizeof(double), n*REC_NPC, fp_rec);
  fflush (fp_rec);
  free (buf);
}

static int rec_state = 0;   // 0 before the window, 1 recording, 2 window closed

// Empty events: they only make dtnext() land a step exactly on both ends of the window, so that the
// checkpoint is at t_rec0 and the last recorded step ends at t_rec_end (n_rec_periods periods later; the
// step that starts at t_rec_end is not run, event dump_checkpoint stops the run first).
// So a record run that goes on past t_rec_end takes other time steps than a default build from there on:
// compare a record build with a default build only up to t_rec_end. Pitfall "record-landing".
event rec_land_start (t = t_rec0) {}
event rec_land_end   (t = t_rec_end) {}
#endif // RECORD_FLUX

#if REPLAY_FLUX
static long rec_nuse = 0;       // records of the file that belong to the replay
static long rec_lap = 0;        // steps of one pass over the record (one fewer than rec_nuse when looping)
static long rec_k = 0;          // next step of the current pass
static long rec_pos0 = 0;       // file offset of the first step
static int  rec_pass = 0;       // number of completed passes
static int  replay_stop = 0;    // the last step of a non-looping record has been read

// -DREPLAY_RESET_F=1: a looped replay puts f back to its value at the first recorded step each time the record
// restarts. The flux of a pass belongs to that interface; f advected on from the end of the previous pass does not
// match it, and the mismatch accumulates as interface debris (interface length +46 % after 40 periods, median of 40
// L8 sites; see internal/diary.md). The scalar fields are left as they are. On by default; a replay that does not
// loop (params.replay_loop = 0) is not affected. -DREPLAY_RESET_F=0 gives the loop without the reset.
#ifndef REPLAY_RESET_F
#define REPLAY_RESET_F 1
#endif
#if REPLAY_RESET_F
static double * rec_f0 = NULL;  // f of this rank's leaf cells at the first recorded step

static void rec_f_save (void)
{
  rec_f0 = (double *) malloc (rec_leaf_count()*sizeof(double));
  double * w = rec_f0;
  foreach (serial)
    *w++ = f[];
}

// f goes back to the saved field; the dissolved amount of every scalar in the liquid does not change. A cell holds
// one activity a = c/(f alpha + 1 - f) for both phases (henry_oxy2.h), and pure gas cells of oxy hold a = 1: a gas
// cell that turns liquid here would add saturated liquid. Such cells take the mean liquid activity instead, and the
// activity of all cells with liquid is then scaled so that the liquid amount sum(dv f alpha a) is the one before.
static void rec_f_reset (void)
{
  scalar fold[];
  double * r = rec_f0;
  foreach (serial) {
    fold[] = f[];
    f[] = *r++;
  }
  for (scalar c in stracers) {
    double m = 0., v = 0.;
    foreach (reduction(+:m) reduction(+:v)) {
      m += dv()*fold[]*c.alpha*c[]/(fold[]*c.alpha + (1. - fold[]));
      v += dv()*fold[]*c.alpha;
    }
    double abar = v > 0. ? m/v : 0., mnew = 0.;
    foreach (reduction(+:mnew)) {
      // any liquid after and none before: the old activity is the gas one, and times alpha = 1e30 (tracers)
      // even a trace of liquid would turn it into an enormous amount
      double act = fold[] <= 1e-6 && f[] > 0. ? abar : c[]/(fold[]*c.alpha + (1. - fold[]));
      c[] = act*(f[]*c.alpha + (1. - f[]));
      mnew += dv()*f[]*c.alpha*act;
    }
    double k = mnew > 0. ? m/mnew : 1.;
    foreach()
      if (f[] > 1e-6)
        c[] *= k;
  }
  boundary ({f});
  boundary (stracers);
}
#endif

// Compact record (ROM). A directory with flux_rom.coef is replayed from modes and coefficients instead of
// flux_rec.<pid>.bin (written by scripts/rom_pack.py):
//   flux_rom.coef (shared):   char magic[8]="FLXROM02", int r, long long nsteps, int nbin, then nsteps x (int i,
//                             double t, double dt) packed (20 bytes), nsteps x int (basis bin b_k of the step),
//                             nsteps x r doubles (coefficients a_k)
//   flux_rom.<pid>.bin:       char magic[8]="FLXMOD02", int pid, int npe, int nbin*r, long long width, then nbin x r x
//                             width floats (bin, then mode, row-major); width = leaf cells of the rank x REC_NPC
// One step is rebuilt as q = sum_m a_k[m] * mode_{b_k,m}, in the layout of a record step (see rec_scatter).
// The packer bins the steps by the phase inside the rocking period (nbin = 1: one basis for the whole record).
static int    rom_r = 0, rom_nbin = 0;  // modes per bin (0 = full-size record), bins
static long   rom_nsteps = 0, rom_idx = 0, rom_coef_pos = 0;
static long long rom_width = 0;
static float  * rom_modes = NULL;
static int    * rom_hi = NULL, * rom_bin = NULL;
static double * rom_ht = NULL, * rom_hdt = NULL, * rom_a = NULL;
static FILE   * fp_coef = NULL;

static void rom_fail (const char * name, const char * why)
{
  fprintf (stderr, "ERROR: replay: %s %s (rank %d of %d)\n", name, why, pid(), npe());
  exit (1);
}

static int rom_open (void)
{
  char name[600];
  snprintf (name, sizeof name, "%s/flux_rom.coef", params.rec_dir);
  fp_coef = fopen (name, "rb");
  if (!fp_coef)
    return 0;
  char magic[8];
  long long ns;
  if (fread (magic, 1, 8, fp_coef) != 8 || memcmp (magic, "FLXROM02", 8) || fread (&rom_r, sizeof(int), 1, fp_coef) != 1 ||
      fread (&ns, sizeof(long long), 1, fp_coef) != 1 || fread (&rom_nbin, sizeof(int), 1, fp_coef) != 1 ||
      rom_r < 1 || ns < 1 || rom_nbin < 1)
    rom_fail (name, "is not a ROM coefficient file");
  rom_nsteps = (long) ns;
  rom_hi = (int *) malloc (ns*sizeof(int));
  rom_ht = (double *) malloc (ns*sizeof(double));
  rom_hdt = (double *) malloc (ns*sizeof(double));
  rom_bin = (int *) malloc (ns*sizeof(int));
  for (long k = 0; k < ns; k++)
    if (fread (&rom_hi[k], sizeof(int), 1, fp_coef) != 1 || fread (&rom_ht[k], sizeof(double), 1, fp_coef) != 1 ||
        fread (&rom_hdt[k], sizeof(double), 1, fp_coef) != 1)
      rom_fail (name, "ends inside the step headers");
  if (fread (rom_bin, sizeof(int), ns, fp_coef) != (size_t) ns)
    rom_fail (name, "ends inside the bin indices");
  for (long k = 0; k < ns; k++)
    if (rom_bin[k] < 0 || rom_bin[k] >= rom_nbin)
      rom_fail (name, "has a bin index out of range");
  rom_coef_pos = ftell (fp_coef);
  snprintf (name, sizeof name, "%s/flux_rom.%d.bin", params.rec_dir, pid());
  FILE * fm = fopen (name, "rb");
  int rank = -1, np = -1, nm = -1;
  if (!fm || fread (magic, 1, 8, fm) != 8 || memcmp (magic, "FLXMOD02", 8) || fread (&rank, sizeof(int), 1, fm) != 1 ||
      fread (&np, sizeof(int), 1, fm) != 1 || fread (&nm, sizeof(int), 1, fm) != 1 ||
      fread (&rom_width, sizeof(long long), 1, fm) != 1 || rank != pid() || np != npe() || nm != rom_nbin*rom_r)
    rom_fail (name, "is not the mode file of this run");
  size_t size = (size_t) nm*rom_width;
  rom_modes = (float *) malloc (size*sizeof(float));
  if (!rom_modes || fread (rom_modes, sizeof(float), size, fm) != size)
    rom_fail (name, "is truncated or does not fit in memory");
  fclose (fm);
  rom_a = (double *) malloc (rom_r*sizeof(double));
  return 1;
}

// q = sum_m a[m] * mode_{bin,m}, for the step rom_idx; four modes per pass over buf
static void rom_step (double * buf)
{
  if (fseek (fp_coef, rom_coef_pos + (long) rom_idx*rom_r*(long) sizeof(double), SEEK_SET) ||
      fread (rom_a, sizeof(double), rom_r, fp_coef) != (size_t) rom_r)
    rom_fail ("flux_rom.coef", "ends inside the coefficients");
  const float * base = rom_modes + (size_t) rom_bin[rom_idx]*rom_r*rom_width;
  for (long long j = 0; j < rom_width; j++)
    buf[j] = 0.;
  int m = 0;
  for (; m + 4 <= rom_r; m += 4) {
    const float * m0 = base + (size_t) m*rom_width, * m1 = m0 + rom_width,
                * m2 = m1 + rom_width, * m3 = m2 + rom_width;
    double a0 = rom_a[m], a1 = rom_a[m + 1], a2 = rom_a[m + 2], a3 = rom_a[m + 3];
    for (long long j = 0; j < rom_width; j++)
      buf[j] += a0*m0[j] + a1*m1[j] + a2*m2[j] + a3*m3[j];
  }
  for (; m < rom_r; m++) {
    const float * mode = base + (size_t) m*rom_width;
    for (long long j = 0; j < rom_width; j++)
      buf[j] += rom_a[m]*mode[j];
  }
}

static int rec_read_head (int * hi, double * ht, double * hdt, long long * hn)
{
  if (rom_r > 0) {
    if (rom_idx >= rom_nsteps)
      return 0;
    *hi = rom_hi[rom_idx], *ht = rom_ht[rom_idx], *hdt = rom_hdt[rom_idx], *hn = rom_width/REC_NPC;
    return 1;                     // rom_idx moves with the payload (scan loop, replay_load_step)
  }
  return fread (hi, sizeof(int), 1, fp_rec) == 1 && fread (ht, sizeof(double), 1, fp_rec) == 1 &&
         fread (hdt, sizeof(double), 1, fp_rec) == 1 && fread (hn, sizeof(long long), 1, fp_rec) == 1;
}

// Called from event init once the checkpoint is restored: opens the record, indexes it and checks that it
// starts where the checkpoint is (the dump header carries iter - 1, see rec_start). It also sets the time of
// the first step, which the restored run does not know (centered.h does this with event("stability")).
// The records of one pass add up to exactly the window length when its last step landed on the window end.
static void replay_open (void)
{
  if (!REPLAY_PROLONG && params.replay_scalar_level > params.fidelity) {
    fprintf (stderr, "ERROR: replay: replay_scalar_level > fidelity needs a -DREPLAY_PROLONG=1 build\n");
    exit (1);
  }
  char name[600];
  rec_file_name (name, sizeof name);
  if (!rom_open()) {
    fp_rec = fopen (name, "rb");
    if (!fp_rec) {
      fprintf (stderr, "ERROR: replay: cannot open %s\n", name);
      exit (1);
    }
    char magic[8];
    int rank = -1, np = -1;
    if (fread (magic, 1, 8, fp_rec) != 8 || memcmp (magic, rec_magic, 8) ||
        fread (&rank, sizeof(int), 1, fp_rec) != 1 || fread (&np, sizeof(int), 1, fp_rec) != 1 ||
        rank != pid() || np != npe()) {
      fprintf (stderr, "ERROR: replay: %s is not a flux record for rank %d of %d\n", name, pid(), npe());
      exit (1);
    }
    rec_pos0 = ftell (fp_rec);
  }
  long long ncell = rec_leaf_count(), hn;
  int hi, i_first = -1;
  double ht, hdt, t_first = 0.;
  long nall = 0;
  rec_nuse = 0;
  while (rec_read_head (&hi, &ht, &hdt, &hn)) {
    if (hn != ncell) {
      fprintf (stderr, "ERROR: replay: record has %lld leaf cells per step, the restored grid has %lld\n",
               hn, ncell);
      exit (1);
    }
    if (nall == 0)
      i_first = hi, t_first = ht;
    if (params.n_rec_periods <= 0 ||
        ht < t_first + params.n_rec_periods*T_per_st - REC_EPS*(1. + fabs (ht)))
      rec_nuse++;
    nall++;
    if (rom_r > 0)
      rom_idx++;
    else
      fseek (fp_rec, (long) (hn*REC_NPC*sizeof(double)), SEEK_CUR);
  }
  rec_lap = rec_nuse;
  if (rec_lap < 1) {
    fprintf (stderr, "ERROR: replay: %ld usable records in %s is too few\n", rec_nuse, name);
    exit (1);
  }
  if (i_first != iter + 1 || fabs (t_first - t) > REC_EPS*(1. + fabs (t))) {
    fprintf (stderr, "ERROR: replay: record starts at i=%d t=%.17g but the checkpoint resumes at i=%d t=%.17g\n",
             i_first, t_first, iter + 1, t);
    exit (1);
  }
  tnext = t_first;
#if REPLAY_RESET_F
  if (params.replay_loop)
    rec_f_save();
#endif
  if (rom_r > 0)
    rom_idx = 0;
  else
    fseek (fp_rec, rec_pos0, SEEK_SET);
  rec_k = 0;
  if (pid() == 0)
    fprintf (ferr, "replay: %ld records (%ld in file), pass of %ld steps, loop %d, from i=%d t=%.17g%s\n",
             rec_nuse, nall, rec_lap, params.replay_loop, i_first, t_first, rom_r > 0 ? ", ROM record" : "");
  if (pid() == 0 && rom_r > 0)
    fprintf (ferr, "replay: ROM record with %d modes in each of %d bins\n", rom_r, rom_nbin);
}

// Scalars on a finer grid than the flow: the record holds uf at the flow level; the faces of the finer
// levels come from Basilisk's own solenoidal face refinement, refine_face_solenoidal() of
// grid/tree-common.h (Popinet 2009, sec. 3.3: linear interpolation plus a local projection that keeps the
// divergence of the children equal to that of the parent), applied level by level. That function is written
// for the moment a cell is refined: it writes the faces shared with a neighbour only when the neighbour is
// not refined yet (is_refined()). The tree is already refined, so the cells of the level being
// prolonged are marked as leaves for the duration of the call, which is the state refine_cell() sees.
//
// Off by default (-DREPLAY_PROLONG=1 turns it on): the direct call makes qcc emit stencil code that uses an
// undeclared fine_r(), which a recent gcc rejects. The replay of scripts/replay.py never refines.
#if REPLAY_PROLONG
static void rec_prolong (void)
{
  for (int l = params.fidelity; l < params.replay_scalar_level; l++) {
    foreach_cell() {
      if (level == l) {
        cell.flags |= leaf;
        continue;
      }
    }
    foreach_level(l)
      refine_face_solenoidal (point, uf.x);
    foreach_cell() {
      if (level == l) {
        cell.flags &= ~leaf;
        continue;
      }
    }
  }
  // The solenoidal refinement knows nothing of the embedded boundary, so it puts flux on faces the wall
  // closes (fs = 0). vof.h divides by fm (un = uf*dt/(Delta*fm + SEPS)), so such a flux gives un ~ 1e30 and
  // the scalars diverge in the first step (measured). The coupled run clears them every step in event adapt
  // of centered.h, and so does this: the same line. It is the only place the prolonged flux is changed
  // after the canonical routine, and it is what makes the divergence at wall cells nonzero (reported).
  foreach_face()
    if (uf.x[] && !fs.x[])
      uf.x[] = 0.;
  // params.replay_project_flux = 1: make the prolonged flux divergence-free on the fine grid with Basilisk's
  // own project() (poisson.h), called as centered.h's event projection calls it (alpha = fm, here with
  // dt = 1: only the divergence-free flux is wanted, and project() scales its tolerance by dt^2). The
  // tolerance is TOLERANCE/sq(dt) on the divergence residual, so it is set to replay_project_tol for the
  // call and put back for the scalar solves. fm = 0 on closed faces, so they stay zero.
  if (params.replay_project_flux) {
    scalar pp[];
    foreach()
      pp[] = 0.;
    double tol0 = TOLERANCE;
    TOLERANCE = params.replay_project_tol > 0. ? params.replay_project_tol : 1e-10;
    mgstats mp = project (uf, pp, fm, 1., 4);
    TOLERANCE = tol0;
    static FILE * fpm = NULL;
    if (!fpm && pid() == 0)
      fpm = fopen ("replay_project.txt", "w");
    if (fpm) {
      fprintf (fpm, "%d %d %g %g\n", iter, mp.i, mp.resb, mp.resa);
      fflush (fpm);
    }
  }
}
#endif // REPLAY_PROLONG

// params.replay_diag = 1: per step, into replay_diag.txt, max |div uf|*Delta/max|uf| on the leaf grid, over
// the cells away from the wall (cs = 1 and the four faces open) and over all cells.
static void replay_diag (void)
{
  double dfar = 0., dall = 0., umax = 0.;
  foreach (reduction(max:dfar) reduction(max:dall) reduction(max:umax)) {
    double d = 0.;
    foreach_dimension() {
      d += uf.x[1] - uf.x[];
      if (fabs (uf.x[]) > umax)
        umax = fabs (uf.x[]);
    }
    d = fabs (d);
    if (d > dall)
      dall = d;
    if (cs[] == 1. && fs.x[] == 1. && fs.x[1] == 1. && fs.y[] == 1. && fs.y[0,1] == 1. && d > dfar)
      dfar = d;
  }
  static FILE * fp = NULL;
  if (!fp && pid() == 0)
    fp = fopen ("replay_diag.txt", "w");
  if (fp) {
    fprintf (fp, "%d %.17g %.17g %.17g %.17g\n", iter, t, dfar, dall, umax);
    fflush (fp);
  }
}

// The VOF step warns and can blow up when |uf| dt/(Delta cm) > 0.5 on a full cell (vof.h). On a full cell cm = 1,
// so this is |uf| dt/Delta, read directly from a record step: one weight per record value, 1/Delta on full cells.
static double * rec_w = NULL;

static double rec_cfl (const double * sum, double dt_sum, const double * add, double dt_add, long long n)
{
  if (!rec_w) {
    rec_w = (double *) malloc (n*sizeof(double));
    double * w = rec_w;
    foreach_cell() {
      if (REC_AT_CELL) {
        if (is_local(cell))
          for (int m = 0; m < REC_NPC; m++)
            *w++ = cs[] >= 1. ? 1./Delta : 0.;
        continue;
      }
    }
  }
  double c = 0.;
  for (long long j = 0; j < n; j++) {
    double v = fabs (dt_sum*sum[j] + dt_add*add[j])*rec_w[j];
    if (v > c)
      c = v;
  }
#if _MPI
  mpi_all_reduce (c, MPI_DOUBLE, MPI_MAX);
#endif
  return c;
}

// Called from event vof at the start of every step: takes the place of stability + the Navier-Stokes
// solve. Sets dt and the time of the next step, and loads the flux that step advects with.
// With scalars on a grid finer than the flow by k levels, the recorded dt violates the CFL limit of the VOF
// step (it was set for the flow grid: measured, CFL 0.5 -> 0.91 at one level, and the scalar solves blow
// up). Each recorded step is therefore taken as n = 2^k substeps of dt/n with the same flux, the flux being
// constant over a recorded step in the coupled run too. Substeps are iterations, so `i` advances n times
// per record and the i check is dropped (the time check stays).
static int rec_sub = 0;         // substeps of the current record already taken
static double rec_hdt = 0.;     // dt of the current record

static void replay_load_step (void)
{
  int nsub = 1;
  if (params.replay_scalar_level > params.fidelity)
    nsub = 1 << (params.replay_scalar_level - params.fidelity);
  if (rec_sub == 0) {
    if (rec_k >= rec_lap) {     // end of the pass: time goes on, the flow restarts from its first step
      if (rom_r > 0)
        rom_idx = 0;
      else
        fseek (fp_rec, rec_pos0, SEEK_SET);
      rec_k = 0;
      rec_pass++;
#if REPLAY_RESET_F
      rec_f_reset();
#endif
    }
    // params.replay_merge = k > 1: the next k recorded steps (fewer at the end of a pass) become one step of
    // their summed length, with the time-mean flux, which is as divergence-free as the recorded ones (fewer
    // when params.replay_cfl stops the sum). The recorded
    // step of a developed flow at L8 and L9 is set by surface tension, which a replay does not solve.
    int merge = params.replay_merge > 1 && nsub == 1 ? params.replay_merge : 1;
    if (merge > rec_lap - rec_k)
      merge = rec_lap - rec_k;
    int hi;
    double ht;
    long long hn;
    if (!rec_read_head (&hi, &ht, &rec_hdt, &hn)) {
      fprintf (stderr, "ERROR: replay: record ends early at step %ld of the pass\n", rec_k);
      exit (1);
    }
    if (rec_pass == 0 && ((nsub == 1 && hi != iter && params.replay_merge <= 1) || fabs (ht - t) > REC_EPS*(1. + fabs (t)))) {
      fprintf (stderr, "ERROR: replay: out of step with the record: i=%d t=%.17g, record has i=%d t=%.17g\n",
               iter, t, hi, ht);
      exit (1);
    }
    double * buf = (double *) malloc (hn*REC_NPC*sizeof(double));
    if (rom_r > 0) {
      rom_step (buf);
      rom_idx++;
    }
    else if (fread (buf, sizeof(double), hn*REC_NPC, fp_rec) != (size_t) (hn*REC_NPC)) {
      fprintf (stderr, "ERROR: replay: truncated record at step %ld\n", rec_k);
      exit (1);
    }
    if (merge > 1) {
      double * one = (double *) malloc (hn*REC_NPC*sizeof(double)), sum = rec_hdt;
      double scale = rec_hdt;     // buf*scale = sum of flux*dt; buf stays as recorded until a step is added
      int m = 1;
      for (; m < merge; m++) {
        int mi;
        double mt, mdt;
        long long mn;
        long pos = rom_r > 0 ? 0 : ftell (fp_rec);
        int ok = rec_read_head (&mi, &mt, &mdt, &mn);
        if (ok && rom_r > 0) {
          rom_step (one);
          rom_idx++;
        }
        else if (ok)
          ok = fread (one, sizeof(double), hn*REC_NPC, fp_rec) == (size_t) (hn*REC_NPC);
        if (!ok) {
          fprintf (stderr, "ERROR: replay: record ends inside a merged step at step %ld of the pass\n", rec_k);
          exit (1);
        }
        if (params.replay_cfl > 0. && rec_cfl (buf, scale, one, mdt, hn*REC_NPC) > params.replay_cfl) {
          if (rom_r > 0)        // this step opens the next merged one
            rom_idx--;
          else
            fseek (fp_rec, pos, SEEK_SET);
          break;
        }
        for (long long j = 0; j < hn*REC_NPC; j++)
          buf[j] = scale*buf[j] + mdt*one[j];
        scale = 1.;
        sum += mdt;
      }
      if (m > 1)
        for (long long j = 0; j < hn*REC_NPC; j++)
          buf[j] /= sum;
      rec_hdt = sum;
      free (one);
      rec_k += m - 1;           // the last of them is counted below
    }
    // params.replay_hold = n > 0 emulates an offline solver that stores n snapshots per period: the flux is
    // loaded at the first step of each snapshot interval (time from the first record) and held over the rest.
    static double rec_t_first = 0.;
    static long rec_snap = -1;
    if (rec_pass == 0 && rec_k == 0)
      rec_t_first = ht;
    long snap = params.replay_hold > 0 ?
      (long) floor ((ht - rec_t_first)/(T_per_st/params.replay_hold) + REC_EPS) : -2;
    if (snap != rec_snap || params.replay_hold <= 0)
      rec_scatter (buf);
    rec_snap = snap;
    free (buf);
#if REPLAY_PROLONG
    if (params.replay_scalar_level > params.fidelity)
      rec_prolong();
#endif
    if (params.replay_diag)
      replay_diag();
  }
#if REC_CHECKSUM
  rec_checksum();
#endif
#if REC_CHECKSUM
  rec_where_max();
#endif
  dt = rec_hdt/nsub;
  tnext = t + dt;               // dt already lands on every event time of the recorded run
  if (++rec_sub == nsub) {
    rec_sub = 0;
    rec_k++;
    if (!params.replay_loop && rec_k == rec_lap)
      replay_stop = 1;
  }
}

// The Basilisk time events `t += dt_out` are dropped when t steps over their time, and a looped replay
// does not land on the lattice of output times. So replay outputs at the first step whose time is at or
// after the next lattice point. In the first pass the steps do land on it, so the times agree with the
// recorded run.
static int out_due (double * t_next, double dt_out)
{
  if (*t_next < 0.)
    *t_next = dt_out*ceil (t/dt_out - REC_EPS);
  if (t < *t_next - REC_EPS*(1. + fabs (t)))
    return 0;
  *t_next = dt_out*(floor (t/dt_out + REC_EPS) + 1.);
  return 1;
}
#endif // REPLAY_FLUX
