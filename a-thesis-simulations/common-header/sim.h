#ifndef GK_THESIS_POA_SIM_H
#define GK_THESIS_POA_SIM_H

#include <float.h>
#include <math.h>
#include <time.h>

#include <gkyl_alloc.h>
#include <gkyl_array_rio.h>
#include <gkyl_const.h>
#include <gkyl_eqn_type.h>
#include <gkyl_fem_poisson_bctype.h>
#include <gkyl_gyrokinetic.h>
#include <gkyl_math.h>

#include <rt_arg_parse.h>
#include "poa_restart.h"

#ifndef GK_POA_DYNAMIC_OAP_LOSS_CONE
#define GK_POA_DYNAMIC_OAP_LOSS_CONE 1
#endif

// State of the pseudo orbit-averaged integrator.
enum gk_poa_state {
  GK_POA_NONE = 0, // Haven't started.
  GK_POA_OAP, // Orbit averaged phase.
  GK_POA_FDP, // Full dynamics phase.
  GK_POA_COMPLETED, // Finished simulation.
};

// Phase settings for one evolved species. Boltzmann runs configure only ion.
struct gk_poa_species_params {
  double alpha; // Scale factor for the collisionless operator.
  struct gkyl_gyrokinetic_fdot_multiplier fdot;
  struct gkyl_gyrokinetic_positivity positivity;
};

struct gk_poa_phase_params {
  enum gk_poa_state phase;
  int num_frames;
  double duration;
  bool is_static_field;
  struct gk_poa_species_params ion, elc;
  enum gkyl_gyrokinetic_damping_type damping_type;
  double damping_rate_const;
  double cfl_frac_omegaH;
#ifdef GK_POA_ENABLE_ORBIT_AVERAGE
  struct gkyl_gyrokinetic_orbit_average orbit_average;
#endif
};

// Define the context of the simulation. This is basically all the globals
struct gk_mirror_ctx
{
  int cdim, vdim; // Dimensionality.
  // Plasma parameters
  double mi;
  double qi;
  double me;
  double qe;
  double Te0;
  double n0;
  double B_p; // Hardcoded magnetic field at midplane 0.53 for double lorentzian
  double Bmag_midp; // Magnetic field magnitude at midplane (Z=0)
  double beta;
  double tau;
  double Ti0;
  double nuFrac;
  // Ion-ion collision freq.
  double logLambdaIon;
  double nuIon;
  double vti, vte;
  double RatZeq0; // Radius of the field line at Z=0.
  double kperp; // Perpendicular wavenumber for ES gyrokinetics.
  // Axial coordinate Z extents. Endure that Z=0 is not on
  double z_min;
  double z_max;
  double psi_eval;
  double psi_max;
  double psi_min;
  double theta_eval;
  double theta_min;
  double theta_max;
  // Physics parameters at mirror throat
  double vpar_max_ion;
  double mu_max_ion;
  double vpar_max_elc;
  double mu_max_elc;

  int Npsi;
  int Ntheta;
  int Nz;
  int Nvpar;
  int Nmu;
  int Nvpar_elc;
  int Nmu_elc;
  int cells[GKYL_MAX_DIM]; // Number of cells in all directions.
  int poly_order;

  // Source parameters
  double ion_source_amplitude;
  double ion_source_sigma;
  double ion_source_temp;

  double t_end; // End time.
  int num_frames; // Number of output frames.
  int num_phases; // Number of phases.
  struct gk_poa_phase_params *poa_phases; // Phases to run.
  double write_phase_freq; // Frequency of writing phase-space diagnostics (as a fraction of num_frames).
  double int_diag_calc_freq; // Frequency of calculating integrated diagnostics (as a factor of num_frames).
  double dt_failure_tol; // Minimum allowable fraction of initial time-step.
  int num_failures_max; // Maximum allowable number of consecutive small time-steps.

  // Geometry parameters for Lorentzian mirror
  double mcB;     // Magnetic field parameter
  double mcB_inner; // Magnetic field parameter for inner mirror
  double mcB_outer; // Magnetic field parameter for outer mirror
  double gamma;   // Width parameter for Lorentzian profile
  double gamma_inner; // Width parameter for Lorentzian profile for inner mirror
  double gamma_outer; // Width parameter for Lorentzian profile for outer mirror
  double Z_m;     // Mirror throat location
  double L_center; // Length of central region
  double L_plugs; // Length of plugs
  double Z_min;   // Minimum Z coordinate
  double Z_max;   // Maximum Z coordinate
  double psi_in;  // Working variable for psi integration
  double z_in;    // Working variable for z integration
};

static inline const char*
fdot_multiplier_type_to_str(enum gkyl_gyrokinetic_fdot_multiplier_type type)
{
  switch (type) {
    case GKYL_GK_FDOT_MULTIPLIER_NONE:
      return "None";
    case GKYL_GK_FDOT_MULTIPLIER_USER_INPUT:
      return "User input";
    case GKYL_GK_FDOT_MULTIPLIER_LOSS_CONE:
      return "Loss cone";
    case GKYL_GK_FDOT_MULTIPLIER_CONSTANT:
      return "Constant";
    case GKYL_GK_FDOT_MULTIPLIER_FIXED_DT:
      return "Fixed dt";
    case GKYL_GK_FDOT_MULTIPLIER_FIXED_FACTOR_TIMES_OMEGA_MAX:
      return "Fixed factor times omega max";
    case GKYL_GK_FDOT_MULTIPLIER_FIXED_DT_OMEGAH:
      return "Fixed dt omega_H";
    case GKYL_GK_FDOT_MULTIPLIER_DT_SET_BY_SPECIES:
      return "dt set by species";
    case GKYL_GK_FDOT_MULTIPLIER_MASK_F_THRESHOLD:
      return "Mask f threshold";
    case GKYL_GK_FDOT_MULTIPLIER_MASK_F_FRAC_LOCAL:
      return "Mask f frac local";
    case GKYL_GK_FDOT_MULTIPLIER_MASK_F_FRAC_GLOBAL:
      return "Mask f frac global";
    default:
      return "Unknown";
  }
}

void
print_ctx(struct gk_mirror_ctx *ctx)
{
  printf("Plasma parameters:\n");
  printf("  Ion mass (mi) = %g\n", ctx->mi);
  printf("  Ion charge (qi) = %g\n", ctx->qi);
  printf("  Electron mass (me) = %g\n", ctx->me);
  printf("  Electron charge (qe) = %g\n", ctx->qe);
  printf("  Electron temperature (Te0) = %g eV\n", ctx->Te0/GKYL_ELEMENTARY_CHARGE);
  printf("  Ion temperature (Ti0) = %g eV\n", ctx->Ti0/GKYL_ELEMENTARY_CHARGE);
  printf("  Density (n0) = %g m^-3\n", ctx->n0);
  printf("  Ion thermal speed (vti) = %g m/s\n", ctx->vti);
  printf("  Electron thermal speed (vte) = %g m/s\n", ctx->vte);
  printf("  Magnetic field (B_p) = %g T\n", ctx->B_p);
  printf("  Beta = %g\n", ctx->beta);
  printf("  Tau = Ti0/Te0 = %g\n", ctx->tau);
  printf("  Ion-ion collision frequency factor (nuFrac) = %g\n", ctx->nuFrac);
  printf("  Ion-ion Coulomb logarithm (logLambdaIon) = %g\n", ctx->logLambdaIon);
  printf("  Ion-ion collision frequency (nuIon) = %g Hz\n", ctx->nuIon);
  printf("  Magnetic field magnitude at midplane (Bmag_midp) = %g T\n", ctx->Bmag_midp);
  printf("  Perpendicular wavenumber (kperp) = %g 1/m\n", ctx->kperp);

  printf("\nGeometry parameters:\n");
  printf("  Mirror throat radius (RatZeq0) = %g m\n", ctx->RatZeq0);
  printf("  Psi evaluated (psi_eval) = %g Wb\n", ctx->psi_eval);
  printf("  Psi extents: [%g, %g] Wb\n", ctx->psi_min, ctx->psi_max);
  printf("  Z extents: [%g, %g] m\n", ctx->Z_min, ctx->Z_max);
  printf("  z extents: [%g, %g] m\n", ctx->z_min, ctx->z_max);
  printf("  Theta extents: [%g, %g] rad\n", ctx->theta_min, ctx->theta_max);
  printf("  Mirror throat Z location (Z_m) = %g m\n", ctx->Z_m);
  printf("  Magnetic field parameter (mcB) = %g\n", ctx->mcB);
  printf("  Lorentzian width parameter (gamma) = %g\n", ctx->gamma);
  printf("  Tandem center length (L_center) = %g m\n", ctx->L_center);
  printf("  Tandem plug length (L_plugs) = %g m\n", ctx->L_plugs);
  printf("  Tandem inner mcB = %g\n", ctx->mcB_inner);
  printf("  Tandem outer mcB = %g\n", ctx->mcB_outer);
  printf("  Tandem inner gamma = %g\n", ctx->gamma_inner);
  printf("  Tandem outer gamma = %g\n", ctx->gamma_outer);

  printf("\nGrid parameters:\n");
  printf("  Configuration space dimensions (cdim) = %d\n", ctx->cdim);
  printf("  Velocity space dimensions (vdim) = %d\n", ctx->vdim);
  printf("  Number of cells (Npsi, Ntheta, Nz, Nvpar, Nmu) = (%d, %d, %d, %d, %d)\n", ctx->Npsi, ctx->Ntheta, ctx->Nz, ctx->Nvpar, ctx->Nmu);
  printf("  Number of cells for electrons (Nvpar_elc, Nmu_elc) = (%d, %d)\n", ctx->Nvpar_elc, ctx->Nmu_elc);
  printf("  Polynomial order = %d\n", ctx->poly_order);
  printf("  Max ion parallel velocity (vpar_max_ion) = %g m/s (%.2f vti)\n",
         ctx->vpar_max_ion, ctx->vpar_max_ion/ctx->vti);
  printf("  Max ion magnetic moment (mu_max_ion) = %g J/T\n", ctx->mu_max_ion);
  printf("  Max electron parallel velocity (vpar_max_elc) = %g m/s (%.2f vte)\n",
         ctx->vpar_max_elc, ctx->vpar_max_elc/ctx->vte);
  printf("  Max electron magnetic moment (mu_max_elc) = %g J/T\n", ctx->mu_max_elc);


  printf("\nSource parameters:\n");
  printf("  Ion source amplitude = %g m^-3/s\n", ctx->ion_source_amplitude);
  printf("  Ion source sigma = %g\n", ctx->ion_source_sigma);
  printf("  Ion source temperature = %g eV\n", ctx->ion_source_temp/GKYL_ELEMENTARY_CHARGE);

  printf("\nSimulation parameters:\n");
  printf("  Total simulation time (t_end) = %g s\n", ctx->t_end);
  printf("  Total number of frames = %d\n", ctx->num_frames);
  printf("  Number of POA phases = %d\n", ctx->num_phases);
  printf("  Write phase-space frequency = %g\n", ctx->write_phase_freq);
  printf("  Integrated diagnostics calc frequency = %g\n", ctx->int_diag_calc_freq);
  printf("  Time-step failure tolerance = %g\n", ctx->dt_failure_tol);
  printf("  Maximum consecutive failures = %d\n", ctx->num_failures_max);

  int oap_count = 0, fdp_count = 0;
  double total_oap_time = 0.0, total_fdp_time = 0.0;
  for (int i = 0; i < ctx->num_phases; i++) {
    struct gk_poa_phase_params *p = &ctx->poa_phases[i];
    if (p->phase == GK_POA_OAP) {
      oap_count++;
      total_oap_time += p->duration;
    } else if (p->phase == GK_POA_FDP) {
      fdp_count++;
      total_fdp_time += p->duration;
    }
  }
  printf("\nPOA Summary:\n");
  printf("  Total OAP phases: %d (total time: %.3e s, %.1f%%)\n",
         oap_count, total_oap_time, 100.0*total_oap_time/ctx->t_end);
  printf("  Total FDP phases: %d (total time: %.3e s, %.1f%%)\n",
         fdp_count, total_fdp_time, 100.0*total_fdp_time/ctx->t_end);
  printf("  OAP/FDP time ratio: %.2f\n", total_oap_time/total_fdp_time);
  printf("\n");
}

void
calc_integrated_diagnostics(struct gkyl_tm_trigger* iot, gkyl_gyrokinetic_app* app,
  double t_curr, bool force_calc, double dt)
{
  if (gkyl_tm_trigger_check_and_bump(iot, t_curr) || force_calc) {
    gkyl_gyrokinetic_app_calc_field_energy(app, t_curr);
    gkyl_gyrokinetic_app_calc_integrated_mom(app, t_curr, dt);

    if ( !(dt < 0.0) )
      gkyl_gyrokinetic_app_save_dt(app, t_curr, dt);
  }
}

struct poa_position {
  int phase_idx;
  int start_frame;
  double start_time;
};

static void
next_phase(struct poa_position *pos, const struct gk_poa_phase_params *phase)
{
  pos->phase_idx++;
  pos->start_frame += phase->num_frames;
  pos->start_time += phase->duration;
}

// Use both coordinates. Older drivers could overwrite a boundary frame with
// the first accepted step of the following phase under the same frame number.
static bool
locate_checkpoint(const struct gk_mirror_ctx *ctx, int frame, double time,
  struct poa_position *pos, bool *at_end)
{
  const double tol = 64.0 * DBL_EPSILON * fmax(1.0, fabs(ctx->t_end));
  *pos = (struct poa_position){0};
  while (pos->phase_idx < ctx->num_phases) {
    const struct gk_poa_phase_params *p = &ctx->poa_phases[pos->phase_idx];
    double end_time = pos->start_time + p->duration;
    int end_frame = pos->start_frame + p->num_frames;
    *at_end = frame == end_frame && fabs(time - end_time) <= tol;
    if (*at_end || (frame >= pos->start_frame && frame < end_frame &&
        time >= pos->start_time - tol && time < end_time))
      return true;
    next_phase(pos, p);
  }
  return false;
}

// The reader's choice of loading fbar depends on the damping operator already
// installed on the app. Read just the ion header to identify its writer first.
static bool
checkpoint_time(gkyl_gyrokinetic_app *app, const char *name, int frame, double *time)
{
  char path[256]; // App name is at most 127 characters.
  snprintf(path, sizeof path, "%s-ion_%d.gkyl", name, frame);
  struct gkyl_rect_grid grid;
  struct gkyl_array_header_info hdr = {0};
  enum gkyl_array_rio_status status = gkyl_grid_sub_array_header_read(&grid, &hdr, path);
  if (status != GKYL_ARRAY_RIO_SUCCESS || hdr.meta_size == 0) {
    gkyl_gyrokinetic_app_cout(app, stderr, "Cannot read checkpoint header %s (%s)\n",
      path, gkyl_array_rio_status_msg(status));
    return false;
  }
  struct gkyl_msgpack_data meta = {.meta = hdr.meta, .meta_sz = hdr.meta_size};
  struct gkyl_msgpack_map_elem fields[] = {
    {.key = "frame", .elem_type = GKYL_MP_UNSIGNED_INT},
    {.key = "time", .elem_type = GKYL_MP_DOUBLE},
  };
  gkyl_msgpack_to_map_elem_list(&meta, 2, fields);
  gkyl_array_header_info_release(&hdr);
  if (frame < 0 || fields[0].uval != (unsigned)frame) {
    gkyl_gyrokinetic_app_cout(app, stderr, "Unexpected checkpoint frame in %s\n", path);
    return false;
  }
  *time = fields[1].dval;
  return true;
}

static struct gkyl_gyrokinetic_damping
phase_damping(const struct gk_poa_phase_params *phase, bool keep_fbar)
{
  return (struct gkyl_gyrokinetic_damping) {
    .type = phase->damping_type, .rate_const = phase->damping_rate_const,
    .write_rate = true, .write_fbar = true, .cellwise_const = false,
    .do_not_reset_fbar = keep_fbar,
  };
}

static void
configure_phase(gkyl_gyrokinetic_app *app, const struct gk_poa_phase_params *phase,
  bool is_kinetic_elc, double time, bool keep_fbar)
{
  const char *names[] = {"ion", "elc"};
  const struct gk_poa_species_params *species[] = {&phase->ion, &phase->elc};
  for (int s = 0; s < (is_kinetic_elc ? 2 : 1); ++s) {
    const struct gk_poa_species_params *p = species[s];
    struct gkyl_gyrokinetic_collisionless collisionless = {
      .type = GKYL_GK_COLLISIONLESS_ES, .scale_factor = p->alpha,
    };
#ifdef GK_POA_ENABLE_ORBIT_AVERAGE
    if (s == 0 && phase->orbit_average.enabled)
      collisionless.type = GKYL_GK_COLLISIONLESS_NONE;
#endif
    gkyl_gyrokinetic_app_reset_species_collisionless(app, time, names[s], collisionless);
    struct gkyl_gyrokinetic_fdot_multiplier fdot = p->fdot;
    for (int i = 0; i < fdot.num_multipliers; ++i) {
      struct gkyl_gyrokinetic_fdot_multiplier_comp *component = &fdot.multiplier[i];
      component->is_static = !(GK_POA_DYNAMIC_OAP_LOSS_CONE && phase->phase == GK_POA_OAP &&
        component->type == GKYL_GK_FDOT_MULTIPLIER_LOSS_CONE);
      gkyl_gyrokinetic_app_cout(app, stdout, "  %s fdot multiplier %d: %s (%s)\n",
        names[s], i+1, fdot_multiplier_type_to_str(component->type),
        component->is_static ? "static" : "dynamic");
    }
    gkyl_gyrokinetic_app_reset_species_fdot_multiplier(app, time, names[s], fdot);
    gkyl_gyrokinetic_app_reset_species_positivity(app, time, names[s], p->positivity);
    gkyl_gyrokinetic_app_reset_species_damping(app, time, names[s], phase_damping(phase, keep_fbar));
  }
  if (is_kinetic_elc)
    gkyl_gyrokinetic_app_reset_cfl_frac_omegaH(app, time, phase->cfl_frac_omegaH);
  // The initial app input defines the field model and its boundary conditions.
  struct gkyl_gyrokinetic_field field = {.is_static = phase->is_static_field};
  gkyl_gyrokinetic_app_reset_field(app, time, field);
#ifdef GK_POA_ENABLE_ORBIT_AVERAGE
  gkyl_gyrokinetic_app_reset_species_orbit_average(app, "ion", phase->orbit_average);
#endif
}

static bool
continues_filter(const struct gk_mirror_ctx *ctx, int idx)
{
  return idx > 0 && ctx->poa_phases[idx-1].damping_type == GKYL_GK_DAMPING_LOW_PASS_FILTER &&
    ctx->poa_phases[idx].damping_type == GKYL_GK_DAMPING_LOW_PASS_FILTER;
}

static void
write_conf(gkyl_gyrokinetic_app *app, double time, int frame)
{
  gkyl_gyrokinetic_app_write_conf(app, time, frame);
  gkyl_gyrokinetic_app_write_field_energy(app);
  gkyl_gyrokinetic_app_write_integrated_mom(app);
  gkyl_gyrokinetic_app_write_dt(app);
}

// Anchor all diagnostics to the phase schedule, including after restart. The
// checkpoint at start_time belongs to the preceding phase and is already on disk.
static struct gkyl_tm_trigger
next_trigger(double dt, double start_time, double time)
{
  int slot = (int)floor((time-start_time)/dt) + 1;
  return (struct gkyl_tm_trigger){.dt = dt, .tcurr = start_time + slot * dt};
}

static bool
run_phase(gkyl_gyrokinetic_app *app, const struct gk_mirror_ctx *ctx,
  struct poa_position pos, int frame, double time, long num_steps)
{
  const struct gk_poa_phase_params *phase = &ctx->poa_phases[pos.phase_idx];
  const int end_frame = pos.start_frame + phase->num_frames;
  const double end_time = pos.start_time + phase->duration;
  const double frame_dt = phase->duration / phase->num_frames;
  struct gkyl_tm_trigger phase_write = next_trigger(frame_dt / ctx->write_phase_freq, pos.start_time, time);
  struct gkyl_tm_trigger diag = next_trigger(frame_dt / fmax(1.0, ctx->int_diag_calc_freq), pos.start_time, time);
  double dt_init = -1.0;
  int failures = 0;
  struct timespec started;
  clock_gettime(CLOCK_MONOTONIC, &started);
  double restart_time = time;
  for (long step = 1; time < end_time && step <= num_steps; ++step) {
    struct gkyl_update_status st = gkyl_gyrokinetic_update(app, end_time-time);
    if (!st.success || !(st.dt_actual > 0.0)) {
      gkyl_gyrokinetic_app_cout(app, stderr, "Update method failed at t = %.16g\n", time);
      return false;
    }
    time += st.dt_actual;
    if (step == 1 || step % 1000 == 0) {
      struct timespec now;
      clock_gettime(CLOCK_MONOTONIC, &now);
      double elapsed = (now.tv_sec-started.tv_sec) + (now.tv_nsec-started.tv_nsec)*1e-9;
      double eta = elapsed * fmax(0.0, end_time-time) / (time-restart_time);
      long eta_seconds = lrint(eta);
      gkyl_gyrokinetic_app_cout(app, stdout,
        "Step %ld at t = %g, dt = %g (phase %.1f%% complete, %ldh %ldm %lds remaining)\n",
        step, time, st.dt_actual, 100.0*(time-pos.start_time)/phase->duration,
        eta_seconds / 3600, eta_seconds / 60 % 60, eta_seconds % 60);
    }
    if (dt_init < 0.0) dt_init = st.dt_actual;
    failures = st.dt_actual < ctx->dt_failure_tol * dt_init ? failures+1 : 0;
    bool failed = failures > 0 && failures >= ctx->num_failures_max;
    bool end = time >= end_time;
    calc_integrated_diagnostics(&diag, app, time, end || failed, st.dt_actual);
    // A step can cross several output times. Give its snapshot the matching
    // frame number and keep the last frame reserved for the exact phase end.
    int slot = (int)floor((time-pos.start_time)/frame_dt);
    int due_frame = end ? end_frame : GKYL_MIN2(pos.start_frame+slot, end_frame-1);
    if (failed && due_frame <= frame && frame+1 < end_frame)
      due_frame = frame+1;
    if (due_frame > frame) {
      frame = due_frame;
      write_conf(app, time, frame);
      if (ctx->write_phase_freq == 1.0 || gkyl_tm_trigger_check_and_bump(&phase_write, time) || end || failed)
        gkyl_gyrokinetic_app_write_phase(app, time, frame);
    }
    if (failed) {
      gkyl_gyrokinetic_app_cout(app, stderr, "Time-step was below the threshold for %d consecutive steps at t = %g. Aborting simulation.\n",
        failures, time);
      return false;
    }
  }
  return true;
}

// Gkeyll writes an evolving field every frame. When the field is held fixed,
// its last written value is at the start of that block of static phases.
static int
frozen_field_frame(const struct gk_mirror_ctx *ctx, struct poa_position pos)
{
  if (!ctx->poa_phases[pos.phase_idx].is_static_field)
    return -1;
  int frame = pos.start_frame;
  for (int i = pos.phase_idx-1; i >= 0 && ctx->poa_phases[i].is_static_field; --i)
    frame -= ctx->poa_phases[i].num_frames;
  return frame;
}

static bool
load_phase_checkpoint(gkyl_gyrokinetic_app *app, const struct gk_mirror_ctx *ctx,
  bool is_kinetic_elc, struct poa_position producer, int frame, double time)
{
  // At t=0 fbar is seeded from f. This also accepts ICs written before the
  // first low-pass operator was installed by earlier versions of the inputs.
  const struct gk_poa_phase_params *phase = &ctx->poa_phases[producer.phase_idx];
  struct gkyl_gyrokinetic_damping damp = phase_damping(phase, false);
  if (time == 0.0 && frame == 0)
    damp.type = GKYL_GK_DAMPING_NONE;
  gkyl_gyrokinetic_app_reset_species_damping(app, time, "ion", damp);
  if (is_kinetic_elc)
    gkyl_gyrokinetic_app_reset_species_damping(app, time, "elc", damp);
  struct gkyl_gyrokinetic_field field = {.is_static = phase->is_static_field};
  gkyl_gyrokinetic_app_reset_field(app, time, field);
  return poa_read_checkpoint(app, frame, time, frozen_field_frame(ctx, producer));
}

static bool
restore_simulation(gkyl_gyrokinetic_app *app, const struct gk_mirror_ctx *ctx,
  bool is_kinetic_elc, const char *name, int frame, struct poa_position *pos,
  double *time, bool *phase_configured)
{
  bool at_end = false;
  if (!checkpoint_time(app, name, frame, time))
    return false;
  if (!locate_checkpoint(ctx, frame, *time, pos, &at_end)) {
    gkyl_gyrokinetic_app_cout(app, stderr,
      "Restart frame %d at t = %.16g is outside the configured phase schedule.\n", frame, *time);
    return false;
  }
  const struct gk_poa_phase_params *phase = &ctx->poa_phases[pos->phase_idx];
  if (at_end || (*time == 0.0 && frame == 0)) {
    if (!load_phase_checkpoint(app, ctx, is_kinetic_elc, *pos, frame, *time))
      return false;
    if (at_end) next_phase(pos, phase);
    return true;
  }

  // An interior frame contains its phase's fbar. Without fdot components it
  // contains all the state needed to resume immediately.
  if (phase->ion.fdot.num_multipliers == 0 &&
      (!is_kinetic_elc || phase->elc.fdot.num_multipliers == 0)) {
    if (!load_phase_checkpoint(app, ctx, is_kinetic_elc, *pos, frame, *time))
      return false;
    configure_phase(app, phase, is_kinetic_elc, *time, true);
    *phase_configured = true;
    return true;
  }

  // Static multipliers depend on the first CFL evaluation of this phase.
  // Start with the same boundary f, field and fbar used on entry to that phase.
  struct poa_position producer = *pos;
  if (producer.phase_idx > 0) {
    const struct gk_poa_phase_params *prev = &ctx->poa_phases[--producer.phase_idx];
    producer.start_frame -= prev->num_frames;
    producer.start_time -= prev->duration;
  }
  if (!load_phase_checkpoint(app, ctx, is_kinetic_elc, producer, pos->start_frame, pos->start_time)) {
    gkyl_gyrokinetic_app_cout(app, stderr,
      "Restart inside phase %d requires its original boundary checkpoint at frame %d.\n",
      pos->phase_idx+1, pos->start_frame);
    return false;
  }
  configure_phase(app, phase, is_kinetic_elc, pos->start_time, continues_filter(ctx, pos->phase_idx));
  if (!poa_prime_static_multipliers(app, phase->duration, frame, *time, frozen_field_frame(ctx, *pos)))
    return false;
  *phase_configured = true;
  return true;
}

static int
run_poa_simulation(struct gkyl_gk app_inp, struct gk_mirror_ctx ctx,
  struct gkyl_app_args app_args, bool is_kinetic_elc)
{
  gkyl_gyrokinetic_app *app = gkyl_gyrokinetic_app_new(&app_inp);
  struct poa_position pos = {0};
  bool phase_configured = false;
  double time = 0.0;
  int frame = 0, result = 0;
  if (app_args.is_restart) {
    frame = app_args.restart_frame;
    if (!restore_simulation(app, &ctx, is_kinetic_elc, app_inp.name, frame, &pos, &time, &phase_configured)) {
      gkyl_gyrokinetic_app_cout(app, stderr, "Failed to read restart file or reconstruct its phase.\n");
      gkyl_gyrokinetic_app_release(app);
      return 1;
    }
  } else {
    gkyl_gyrokinetic_app_apply_ic(app, time);
  }

  while (pos.phase_idx < ctx.num_phases) {
    const struct gk_poa_phase_params *phase = &ctx.poa_phases[pos.phase_idx];
    gkyl_gyrokinetic_app_cout(app, stdout,
      "Starting phase %d (%s) at t = %.16g, frame %d, ending at %.16g\n",
      pos.phase_idx+1, phase->phase == GK_POA_OAP ? "OAP" : "FDP", time, frame,
      pos.start_time + phase->duration);
    if (!phase_configured)
      configure_phase(app, phase, is_kinetic_elc, time, continues_filter(&ctx, pos.phase_idx));
    if (!app_args.is_restart && pos.phase_idx == 0) {
      struct gkyl_tm_trigger diag = {0};
      calc_integrated_diagnostics(&diag, app, time, true, -1.0);
      write_conf(app, time, frame);
      gkyl_gyrokinetic_app_write_phase(app, time, frame);
    }
    long step_limit = app_args.num_steps == INT_MAX ? LONG_MAX : app_args.num_steps;
    if (!run_phase(app, &ctx, pos, frame, time, step_limit)) {
      result = 1;
      break;
    }
    if (app_args.num_steps != INT_MAX)
      break;
    next_phase(&pos, phase);
    time = pos.start_time;
    frame = pos.start_frame;
    phase_configured = false;
  }
  gkyl_gyrokinetic_app_stat_write(app);

  struct gkyl_gyrokinetic_stat stat = gkyl_gyrokinetic_app_stat(app); // fetch simulation statistics
  gkyl_gyrokinetic_app_cout(app, stdout, "\n");
  gkyl_gyrokinetic_app_cout(app, stdout, "Number of update calls %ld\n", stat.nup);
  gkyl_gyrokinetic_app_cout(app, stdout, "Number of forward-Euler calls %ld\n", stat.nfeuler);
  gkyl_gyrokinetic_app_cout(app, stdout, "Number of RK stage-2 failures %ld\n", stat.nstage_2_fail);
  if (stat.nstage_2_fail > 0)
  {
    gkyl_gyrokinetic_app_cout(app, stdout, "Max rel dt diff for RK stage-2 failures %g\n", stat.stage_2_dt_diff[1]);
    gkyl_gyrokinetic_app_cout(app, stdout, "Min rel dt diff for RK stage-2 failures %g\n", stat.stage_2_dt_diff[0]);
  }
  gkyl_gyrokinetic_app_cout(app, stdout, "Number of RK stage-3 failures %ld\n", stat.nstage_3_fail);
  gkyl_gyrokinetic_app_cout(app, stdout, "Number of write calls %ld\n", stat.n_io);
  gkyl_gyrokinetic_app_print_timings(app, stdout);

  gkyl_gyrokinetic_app_release(app);
  return result;
}



//////////// MAPC2P functions ////////////////


double
psi_RZ(double RIn, double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double mcB = app->mcB;
  double gamma = app->gamma;
  double Z_m = app->Z_m;

  double psi = 0.5 * pow(RIn, 2.) * mcB *
               (1. / (M_PI * gamma * (1. + pow((ZIn - Z_m) / gamma, 2.))) +
                1. / (M_PI * gamma * (1. + pow((ZIn + Z_m) / gamma, 2.))));
  return psi;
}

double
R_psiZ(double psiIn, double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double mcB = app->mcB;
  double gamma = app->gamma;
  double Z_m = app->Z_m;

  double Rout = sqrt(2. * psiIn / (mcB *
    (1. / (M_PI * gamma * (1. + pow((ZIn - Z_m) / gamma, 2.))) +
     1. / (M_PI * gamma * (1. + pow((ZIn + Z_m) / gamma, 2.))))));
  return Rout;
}

void
Bfield_psiZ(double psiIn, double ZIn, void *ctx, double *BRad, double *BZ, double *Bmag)
{
  struct gk_mirror_ctx *app = ctx;
  double mcB = app->mcB;
  double gamma = app->gamma;
  double Z_m = app->Z_m;

  double Rcoord = R_psiZ(psiIn, ZIn, ctx);

  BRad[0] = -(1. / 2.) * Rcoord * mcB *
          (-2. * (ZIn - Z_m) / (M_PI * pow(gamma, 3.) * (pow(1.0 + pow((ZIn - Z_m) / gamma, 2.), 2.)))
           -2. * (ZIn + Z_m) / (M_PI * pow(gamma, 3.) * (pow(1.0 + pow((ZIn + Z_m) / gamma, 2.), 2.))));

  BZ[0] = mcB *
        ( 1. / (M_PI * gamma * (1. + pow((ZIn - Z_m) / gamma, 2.)))
         +1. / (M_PI * gamma * (1. + pow((ZIn + Z_m) / gamma, 2.))) );

  Bmag[0] = sqrt(pow(BRad[0], 2) + pow(BZ[0], 2));
}

double
integrand_z_psiZ(double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double psi = app->psi_in;
  double BRad, BZ, Bmag;
  Bfield_psiZ(psi, ZIn, ctx, &BRad, &BZ, &Bmag);
  return Bmag / BZ;
}

double
z_psiZ(double psiIn, double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double eps = 0.0;
  app->psi_in = psiIn;
  struct gkyl_qr_res integral;
  if (eps <= ZIn)
  {
    integral = gkyl_dbl_exp(integrand_z_psiZ, ctx, eps, ZIn, 7, 1e-14);
  }
  else
  {
    integral = gkyl_dbl_exp(integrand_z_psiZ, ctx, ZIn, eps, 7, 1e-14);
    integral.res = -integral.res;
  }
  return integral.res;
}

// Invert z(Z) via root-finding.
double
root_Z_psiz(double Z, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  return app->z_in - z_psiZ(app->psi_in, Z, ctx);
}

double
Z_psiz(double psiIn, double zIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double maxL = app->Z_max - app->Z_min;
  double eps = maxL / app->Nz;   // Interestingly using a smaller eps yields larger errors in some geo quantities.
  app->psi_in = psiIn;
  app->z_in = zIn;
  struct gkyl_qr_res Zout;
  if (0.0 <= zIn)
  {
    double fl = root_Z_psiz(-eps, ctx);
    double fr = root_Z_psiz(app->Z_max + eps, ctx);
    Zout = gkyl_ridders(root_Z_psiz, ctx, -eps, app->Z_max + eps, fl, fr, 1000, 1e-14);
  }
  else
  {
    double fl = root_Z_psiz(app->Z_min - eps, ctx);
    double fr = root_Z_psiz(eps, ctx);
    Zout = gkyl_ridders(root_Z_psiz, ctx, app->Z_min - eps, eps, fl, fr, 1000, 1e-14);
  }
  return Zout.res;
}

// Geometry evaluation functions for the gk app
void
mapc2p(double t, const double *xc, double *GKYL_RESTRICT xp, void *ctx)
{
  double psi = xc[0], theta = xc[1], z = xc[2];

  double Z = Z_psiz(psi, z, ctx);
  double R = R_psiZ(psi, Z, ctx);

  // Cartesian coordinates on plane perpendicular to Z axis.
  double x = R * cos(theta);
  double y = R * sin(theta);

  xp[0] = x;  xp[1] = y;  xp[2] = Z;
}

void
bfield_func(double t, const double *xc, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double z = xc[2];
  double psi = psi_RZ(app->RatZeq0, 0.0, ctx); // Magnetic flux function psi of field line.
  double Z = Z_psiz(psi, z, ctx);
  double BRad, BZ, Bmag;
  Bfield_psiZ(psi, Z, ctx, &BRad, &BZ, &Bmag);

  double phi = xc[1];
  // zc are computational coords.
  // Set Cartesian components of magnetic field.
  fout[0] = BRad*cos(phi);
  fout[1] = BRad*sin(phi);
  fout[2] = BZ;
}

void
evalNuIon(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  fout[0] = app->nuIon;
}

//////////// Tandem mirror geometry ///////////////


double
psi_RZ_tandem(double RIn, double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;

  const double mcB_inner   = app->mcB_inner;
  const double mcB_outer   = app->mcB_outer;
  const double gamma_inner = app->gamma_inner;
  const double gamma_outer = app->gamma_outer;

  const double z_inner = 0.5 * app->L_center;
  const double z_outer = z_inner + app->L_plugs;

  const double inner_profile =
      1.0 / (M_PI * gamma_inner * (1.0 + pow((ZIn - z_inner) / gamma_inner, 2.0))) +
      1.0 / (M_PI * gamma_inner * (1.0 + pow((ZIn + z_inner) / gamma_inner, 2.0)));

  const double outer_profile =
      1.0 / (M_PI * gamma_outer * (1.0 + pow((ZIn - z_outer) / gamma_outer, 2.0))) +
      1.0 / (M_PI * gamma_outer * (1.0 + pow((ZIn + z_outer) / gamma_outer, 2.0)));

  const double psi = 0.5 * pow(RIn, 2.0) *
      (mcB_inner * inner_profile + mcB_outer * outer_profile);

  return psi;
}

double
R_psiZ_tandem(double psiIn, double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;

  const double mcB_inner   = app->mcB_inner;
  const double mcB_outer   = app->mcB_outer;
  const double gamma_inner = app->gamma_inner;
  const double gamma_outer = app->gamma_outer;

  const double z_inner = 0.5 * app->L_center;
  const double z_outer = z_inner + app->L_plugs;

  const double b_inner =
      mcB_inner * (1.0 / (M_PI * gamma_inner * (1.0 + pow((ZIn - z_inner) / gamma_inner, 2.0))) +
                   1.0 / (M_PI * gamma_inner * (1.0 + pow((ZIn + z_inner) / gamma_inner, 2.0))));

  const double b_outer =
      mcB_outer * (1.0 / (M_PI * gamma_outer * (1.0 + pow((ZIn - z_outer) / gamma_outer, 2.0))) +
                   1.0 / (M_PI * gamma_outer * (1.0 + pow((ZIn + z_outer) / gamma_outer, 2.0))));

  const double Baxis = b_inner + b_outer;
  double Rout = sqrt(2.0 * psiIn / Baxis);
  return Rout;
}

void
Bfield_psiZ_tandem(double psiIn, double ZIn, void *ctx, double *BRad, double *BZ, double *Bmag)
{
  struct gk_mirror_ctx *app = ctx;
  const double mcB_inner   = app->mcB_inner;
  const double mcB_outer   = app->mcB_outer;
  const double gamma_inner = app->gamma_inner;
  const double gamma_outer = app->gamma_outer;

  const double z_inner = 0.5 * app->L_center;
  const double z_outer = z_inner + app->L_plugs;

  double Rcoord = R_psiZ_tandem(psiIn, ZIn, ctx);

  const double b_inner =
      mcB_inner * (1.0 / (M_PI * gamma_inner * (1.0 + pow((ZIn - z_inner) / gamma_inner, 2.0))) +
                   1.0 / (M_PI * gamma_inner * (1.0 + pow((ZIn + z_inner) / gamma_inner, 2.0))));
  const double b_outer =
      mcB_outer * (1.0 / (M_PI * gamma_outer * (1.0 + pow((ZIn - z_outer) / gamma_outer, 2.0))) +
                   1.0 / (M_PI * gamma_outer * (1.0 + pow((ZIn + z_outer) / gamma_outer, 2.0))));

  const double dBdz_inner =
      mcB_inner * (-2.0 * (ZIn - z_inner) /
                       (M_PI * pow(gamma_inner, 3.0) * pow(1.0 + pow((ZIn - z_inner) / gamma_inner, 2.0), 2.0))
                   -2.0 * (ZIn + z_inner) /
                       (M_PI * pow(gamma_inner, 3.0) * pow(1.0 + pow((ZIn + z_inner) / gamma_inner, 2.0), 2.0)));

  const double dBdz_outer =
      mcB_outer * (-2.0 * (ZIn - z_outer) /
                       (M_PI * pow(gamma_outer, 3.0) * pow(1.0 + pow((ZIn - z_outer) / gamma_outer, 2.0), 2.0))
                   -2.0 * (ZIn + z_outer) /
                       (M_PI * pow(gamma_outer, 3.0) * pow(1.0 + pow((ZIn + z_outer) / gamma_outer, 2.0), 2.0)));

  const double dBdz = dBdz_inner + dBdz_outer;

  BRad[0] = -0.5 * Rcoord * dBdz;
  BZ[0] = b_inner + b_outer;

  Bmag[0] = sqrt(pow(BRad[0], 2) + pow(BZ[0], 2));
}

double
integrand_z_psiZ_tandem(double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double psi = app->psi_in;
  double BRad, BZ, Bmag;
  Bfield_psiZ_tandem(psi, ZIn, ctx, &BRad, &BZ, &Bmag);
  return Bmag / BZ;
}

double
z_psiZ_tandem(double psiIn, double ZIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double eps = 0.0;
  app->psi_in = psiIn;
  struct gkyl_qr_res integral;
  if (eps <= ZIn)
  {
    integral = gkyl_dbl_exp(integrand_z_psiZ_tandem, ctx, eps, ZIn, 7, 1e-14);
  }
  else
  {
    integral = gkyl_dbl_exp(integrand_z_psiZ_tandem, ctx, ZIn, eps, 7, 1e-14);
    integral.res = -integral.res;
  }
  return integral.res;
}

// Invert z(Z) via root-finding.
double
root_Z_psiz_tandem(double Z, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  return app->z_in - z_psiZ_tandem(app->psi_in, Z, ctx);
}

double
Z_psiz_tandem(double psiIn, double zIn, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double maxL = app->Z_max - app->Z_min;
  double eps = maxL / app->Nz;   // Interestingly using a smaller eps yields larger errors in some geo quantities.
  app->psi_in = psiIn;
  app->z_in = zIn;
  struct gkyl_qr_res Zout;
  if (0.0 <= zIn)
  {
    double fl = root_Z_psiz_tandem(-eps, ctx);
    double fr = root_Z_psiz_tandem(app->Z_max + eps, ctx);
    Zout = gkyl_ridders(root_Z_psiz_tandem, ctx, -eps, app->Z_max + eps, fl, fr, 1000, 1e-14);
  }
  else
  {
    double fl = root_Z_psiz_tandem(app->Z_min - eps, ctx);
    double fr = root_Z_psiz_tandem(eps, ctx);
    Zout = gkyl_ridders(root_Z_psiz_tandem, ctx, app->Z_min - eps, eps, fl, fr, 1000, 1e-14);
  }
  return Zout.res;
}

// Geometry evaluation functions for the gk app
void
mapc2p_tandem(double t, const double *xc, double *GKYL_RESTRICT xp, void *ctx)
{
  double psi = xc[0], theta = xc[1], z = xc[2];

  double Z = Z_psiz_tandem(psi, z, ctx);
  double R = R_psiZ_tandem(psi, Z, ctx);

  // Cartesian coordinates on plane perpendicular to Z axis.
  double x = R * cos(theta);
  double y = R * sin(theta);

  xp[0] = x;  xp[1] = y;  xp[2] = Z;
}

void
bfield_func_tandem(double t, const double *xc, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double z = xc[2];
  double psi = psi_RZ_tandem(app->RatZeq0, 0.0, ctx); // Magnetic flux function psi of field line.
  double Z = Z_psiz_tandem(psi, z, ctx);
  double BRad, BZ, Bmag;
  Bfield_psiZ_tandem(psi, Z, ctx, &BRad, &BZ, &Bmag);

  double phi = xc[1];
  // zc are computational coords.
  // Set Cartesian components of magnetic field.
  fout[0] = BRad*cos(phi);
  fout[1] = BRad*sin(phi);
  fout[2] = BZ;
}

#endif // GK_THESIS_POA_SIM_H
