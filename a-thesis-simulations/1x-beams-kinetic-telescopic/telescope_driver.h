// Equilibrium iteration from the last coupled five-cycle frame.
// The frame clock counts operator exposure; both species have their own clocks.
#include <errno.h>
#include <limits.h>
#include <string.h>
#include <stdint.h>
#include <sys/stat.h>
#include "telescope_step.h"

enum telescope_mode { TEL_SEED, TEL_ELECTRON, TEL_OAP, TEL_ION, TEL_AUDIT };

struct telescope_interval {
  enum telescope_mode mode;
  double duration;
  int holds;
};

static const double seed_time = 0.500225;
static const int split_groups = 4, audit_frames = 10;
static const struct telescope_interval split_group[] = {
  { TEL_ELECTRON, 0.25e-6, 50 },
  { TEL_OAP,      0.025,    1 },
  { TEL_ION,      3.75e-6, 50 },
};
static const struct telescope_interval audit = { TEL_AUDIT, 1.5e-6, 1 };
static const char *const telescope_names[] = {"seed", "electron", "oap", "ion", "audit"};
#define GROUP_SIZE ((int)(sizeof(split_group)/sizeof(split_group[0])))

static int telescope_final_frame(void)
{
  return GK_POA_SEED_FRAME + split_groups*GROUP_SIZE + audit_frames;
}

static struct telescope_interval telescope_interval(int frame)
{
  int index = frame - GK_POA_SEED_FRAME - 1;
  return index < split_groups*GROUP_SIZE ? split_group[index%GROUP_SIZE] : audit;
}

static enum telescope_mode telescope_frame_mode(int frame)
{
  return frame == GK_POA_SEED_FRAME ? TEL_SEED : telescope_interval(frame).mode;
}

static double telescope_frame_time(int frame)
{
  double tm = seed_time;
  for (int k = GK_POA_SEED_FRAME+1; k <= frame; ++k)
    tm += telescope_interval(k).duration;
  return tm;
}

static void print_telescope_schedule(void)
{
  for (int k = GK_POA_SEED_FRAME; k <= telescope_final_frame(); ++k) {
    enum telescope_mode mode = telescope_frame_mode(k);
    printf("%d %.17g %s %d\n", k, telescope_frame_time(k), telescope_names[mode], mode != TEL_OAP);
  }
}

static struct gkyl_gyrokinetic_damping telescope_damping(enum telescope_mode mode)
{
  return (struct gkyl_gyrokinetic_damping) {
    .type = mode == TEL_OAP ? GKYL_GK_DAMPING_NONE : GKYL_GK_DAMPING_LOW_PASS_FILTER,
    .rate_const = mode == TEL_OAP ? 0.0 : 1./5e-6, .write_rate = true,
    .write_fbar = true, .do_not_reset_fbar = mode != TEL_OAP,
  };
}

static void configure_telescope_block(gkyl_gyrokinetic_app *app, double tm, enum telescope_mode mode)
{
  bool oap = mode == TEL_OAP;
  struct gkyl_gyrokinetic_collisionless adv = {
    .type = GKYL_GK_COLLISIONLESS_ES, .scale_factor = oap ? 1e-3 : 1.0,
  };
  if (oap) {
    adv.time_rate_multiplier = (struct gkyl_gyrokinetic_fdot_multiplier) {
      .num_multipliers = 1,
      .multiplier[0] = { .type = GKYL_GK_FDOT_MULTIPLIER_FIXED_FACTOR_TIMES_OMEGA_MAX,
        .cellwise_const = true, .cfl_factor_times_omega_max = 0.1, .write_diagnostics = true },
    };
  }
  const char *const names[] = {"elc", "ion"};
  for (int s = 0; s < 2; ++s) {
    // The trapped OAP and the coupled audit use the parent parameters.
    double beta = s == 1 ? 1.0 : oap ? 0.0012 : mode == TEL_AUDIT ? 1./60. : 1.;
    struct gkyl_gyrokinetic_fdot_multiplier mult = {
      .num_multipliers = 1,
      .multiplier[0] = { .type = oap ? GKYL_GK_FDOT_MULTIPLIER_LOSS_CONE
                                    : GKYL_GK_FDOT_MULTIPLIER_FIXED_FACTOR_TIMES_OMEGA_MAX,
        .time_dilation_scale_const = beta, .cfl_factor_times_omega_max = oap ? 0. : 0.1,
        .cellwise_const = true, .write_diagnostics = true },
    };
    struct gkyl_gyrokinetic_positivity positivity = { .type = GKYL_GK_POSITIVITY_NONE };
    gkyl_gyrokinetic_app_reset_species_collisionless(app, tm, names[s], adv);
    gkyl_gyrokinetic_app_reset_species_fdot_multiplier(app, tm, names[s], mult);
    gkyl_gyrokinetic_app_reset_species_positivity(app, tm, names[s], positivity);
    gkyl_gyrokinetic_app_reset_species_damping(app, tm, names[s], telescope_damping(mode));
  }
  // Only the original OAP relaxes its live-field bound. telescope_update uses
  // the active species' ordinary material CFL while the field is held.
  gkyl_gyrokinetic_app_reset_cfl_frac_omegaH(app, tm, oap ? 1e6 : 0.);
}

static void write_telescope_snapshot(gkyl_gyrokinetic_app *app, enum telescope_mode mode, double tm, int frame)
{
  bool split = mode == TEL_ELECTRON || mode == TEL_ION;
  if (split) {
    // A dormant species has no RK derivative for this interval. Save both
    // physical distributions, their moments, and both filter checkpoints.
    gkyl_gyrokinetic_app_write_field(app, tm, frame);
    for (int s = 0; s < app->num_species; ++s) {
      struct gk_species *species = &app->species[s];
      gkyl_gyrokinetic_app_write_species(app, s, tm, frame);
      species->write_mom_func(app, species, tm, frame);
      gk_species_damping_write(app, species, tm, frame);
    }
  } else {
    gkyl_gyrokinetic_app_write_conf(app, tm, frame);
    gkyl_gyrokinetic_app_write_phase(app, tm, frame);
  }
  // The native f writer requests the first-stage RHS of the next step.
  // That RHS belongs to this frame only when the same operator continues.
  if (split || frame == telescope_final_frame() || telescope_frame_mode(frame+1) != mode)
    for (int s = 0; s < app->num_species; ++s) app->species[s].fdot_io_pending = false;
}

static bool publish_telescope_frame(struct gkyl_comm *comm, int frame, int live_mask)
{
  // The newest synchronized state is only published after the two species'
  // writers return on every rank. An interrupted later frame is overwritten.
  if (gkyl_comm_barrier(comm)) return false;
  int rank;
  gkyl_comm_get_rank(comm, &rank);
  int ok = 1, global_ok = 0;
  if (rank == 0) {
    FILE *fp = fopen("telescope.latest.tmp", "w");
    if (fp) {
      ok = fprintf(fp, "%d %d\n", frame, live_mask) > 0;
      if (fclose(fp)) ok = 0;
      if (ok && rename("telescope.latest.tmp", "telescope.latest")) ok = 0;
    } else ok = 0;
  }
  return !gkyl_comm_allreduce_host(comm, GKYL_INT, GKYL_MIN, 1, &ok, &global_ok) && global_ok;
}

static int parse_hold_divisor(const char *value)
{
  if (!value) return 1;
  char *tail;
  errno = 0;
  long n = strtol(value, &tail, 10);
  if (errno || tail == value || *tail || n < 1 || n > INT_MAX/50 || (n & (n-1))) return 0;
  return (int)n;
}

static gkyl_gyrokinetic_app *restore_telescope(struct gkyl_gk *input, int frame)
{
  for (int s = 0; s < input->num_species; ++s)
    input->species[s].damping = telescope_damping(telescope_frame_mode(frame));
  gkyl_gyrokinetic_app *app = gkyl_gyrokinetic_app_new(input);
  struct gkyl_app_restart_status seed = read_kinetic_continuation_frame(app, input->parallelism.comm, frame);
  if (seed.io_status != GKYL_ARRAY_RIO_SUCCESS || seed.frame != frame ||
      fabs(seed.stime - telescope_frame_time(frame)) > 1e-12) {
    gkyl_gyrokinetic_app_cout(app, stderr, "Incompatible telescope checkpoint %d (%s).\n",
      frame, gkyl_array_rio_status_msg(seed.io_status));
    gkyl_gyrokinetic_app_release(app);
    return NULL;
  }
  telescope_refresh(app, telescope_frame_time(frame));
  return app;
}

static int read_live_mask(struct gkyl_comm *comm, int frame)
{
  int rank, mask = 0, shared_mask;
  gkyl_comm_get_rank(comm, &rank);
  if (rank == 0) {
    FILE *record = fopen("telescope.latest", "r");
    if (record) {
      int saved_frame;
      if (fscanf(record, "%d %d", &saved_frame, &mask) != 2 ||
          saved_frame != frame || mask < 0 || mask > 3) mask = 4;
      fclose(record);
    } else if (errno != ENOENT || frame != GK_POA_SEED_FRAME) mask = 4;
  }
  if (gkyl_comm_allreduce_host(comm, GKYL_INT, GKYL_MAX, 1, &mask, &shared_mask)) return -1;
  return shared_mask <= 3 ? shared_mask : -1;
}

// The control Makefile uses -ffast-math; classify exceptional values by their
// IEEE-754 exponent so the guard is preserved by that compiler setting.
static bool telescope_isfinite(double value)
{
  uint64_t bits;
  memcpy(&bits, &value, sizeof(bits));
  return ((bits >> 52) & UINT64_C(0x7ff)) != 0x7ff;
}

static int run_telescope(struct gkyl_gk *input, const struct gk_mirror_ctx *ctx,
  const struct gkyl_app_args *args, int hold_divisor)
{
  struct gkyl_comm *comm = input->parallelism.comm;
  int live_mask = read_live_mask(comm, args->restart_frame);
  if (live_mask < 0) {
    fprintf(stderr, "Restart must match the frame and field settings in telescope.latest.\n");
    return EXIT_FAILURE;
  }
  gkyl_gyrokinetic_app *app = restore_telescope(input, args->restart_frame);
  if (!app) return EXIT_FAILURE;
  int rc = EXIT_FAILURE;
  double tm = telescope_frame_time(args->restart_frame);
  long total_steps = 0;
  gkyl_gyrokinetic_app_cout(app, stdout,
    "Telescope restart frame=%d pseudo_time=%.17g hold_divisor=%d\n", args->restart_frame, tm, hold_divisor);
  enum telescope_mode configured = TEL_SEED;
  for (int frame = args->restart_frame + 1; frame <= telescope_final_frame(); ++frame) {
    struct telescope_interval phase = telescope_interval(frame);
    const char *active = phase.mode == TEL_ELECTRON ? "elc" : phase.mode == TEL_ION ? "ion" : NULL;
    int bit = phase.mode == TEL_ELECTRON ? 1 : phase.mode == TEL_ION ? 2 : 0;
    struct timespec tic = gkyl_wall_clock();
    const double start = tm, end = telescope_frame_time(frame);
    long discarded_steps = 0;
retry_interval:
    // A rejected hold has no committed output. Replay from both distributions
    // and both available filter histories to restore all RK/sheath state.
    if (phase.mode != configured) {
      configure_telescope_block(app, tm, phase.mode);
      configured = phase.mode;
    }
    bool live_active = active && (live_mask & bit);
    int holds = active && !live_active ? phase.holds*hold_divisor : 1;
    long steps = 0;
    double min_step = DBL_MAX, max_step = 0., max_jump = 0., next_sample = start;
    gkyl_gyrokinetic_app_cout(app, stdout, "Frame %d %s duration=%.9g holds=%d field=%s\n",
      frame, telescope_names[phase.mode], end-start, holds, active && !live_active ? "held" : "live");
    for (int hold = 1; hold <= holds; ++hold) {
      double stop = hold == holds ? end : start + (end-start)*((double)hold/holds);
      if (live_active) {
        telescope_live_begin(app, active);
      } else if (active) {
        struct gkyl_gyrokinetic_field field = { .is_static = true };
        gkyl_gyrokinetic_app_reset_field(app, tm, field);
        telescope_begin(app, active);
      }
      while (tm < stop) {
        if (total_steps == args->num_steps && args->num_steps != INT_MAX) {
          gkyl_gyrokinetic_app_cout(app, stdout, "Stopped at requested step limit. Last complete frame %d.\n", frame-1);
          rc = EXIT_SUCCESS;
          goto finish;
        }
        double remaining = stop-tm;
        struct gkyl_update_status step;
        if (live_active) step = telescope_live_update(app, active, remaining);
        else if (active) step = telescope_update(app, active, remaining);
        else step = gkyl_gyrokinetic_update(app, remaining);
        if (!step.success || !telescope_isfinite(step.dt_actual) || !(step.dt_actual > 0.) || !(tm + step.dt_actual > tm) ||
            step.dt_actual > remaining*(1.0 + 1e-12)) {
          gkyl_gyrokinetic_app_cout(app, stderr, "Failed step in frame %d at %.17g (accepted %.9g, requested %.9g).\n",
            frame, tm, step.dt_actual, remaining);
          if (active && !live_active) goto replay_live;
          goto finish;
        }
        tm = step.dt_actual >= remaining ? stop : tm + step.dt_actual;
        ++steps;
        ++total_steps;
        min_step = fmin(min_step, step.dt_actual);
        max_step = fmax(max_step, step.dt_actual);
        if (steps == 1 || steps%10000 == 0)
          gkyl_gyrokinetic_app_cout(app, stdout, "  step=%ld pseudo_time=%.17g dt=%.9g suggested_dt=%.9g\n",
            steps, tm, step.dt_actual, step.dt_suggested);
        if (!active && (tm >= next_sample || tm >= end)) {
          gkyl_gyrokinetic_app_calc_field_energy(app, tm);
          gkyl_gyrokinetic_app_calc_integrated_mom(app, tm);
          gkyl_gyrokinetic_app_save_dt(app, tm, step.dt_actual);
          next_sample = tm + (end-start)/100.;
        }
      }
      if (live_active) {
        telescope_refresh(app, tm);
      } else if (active) {
        struct gkyl_gyrokinetic_field field = { .is_static = false };
        gkyl_gyrokinetic_app_reset_field(app, tm, field);
        double delta_phi = telescope_refresh(app, tm);
        double jump = fabs(ctx->qe)*delta_phi/ctx->Te0;
        max_jump = fmax(max_jump, jump);
        if (!telescope_isfinite(jump) || !(jump <= 0.10)) {
          gkyl_gyrokinetic_app_cout(app, stderr,
            "Field correction failed at %s hold %d/%d: %.9g V (e|delta_phi|/Te0=%.9g, limit 0.10).\n",
            active, hold, holds, delta_phi, jump);
          goto replay_live;
        }
      }
    }
    if (active) {
      // RK derivatives of the dormant species do not describe its physical
      // residual. Save only refreshed wall rates and sources for split frames.
      telescope_sample_wall(app);
      for (int s = 0; s < 2; ++s) {
        gkyl_gyrokinetic_app_calc_species_boundary_flux_integrated_mom(app, s, tm);
        gkyl_gyrokinetic_app_calc_species_source_integrated_mom(app, s, tm);
        gkyl_gyrokinetic_app_write_species_boundary_flux_integrated_mom(app, s);
        gkyl_gyrokinetic_app_write_species_source_integrated_mom(app, s);
      }
    } else {
      gkyl_gyrokinetic_app_write_integrated_mom(app);
      gkyl_gyrokinetic_app_write_field_energy(app);
      gkyl_gyrokinetic_app_write_dt(app);
    }
    write_telescope_snapshot(app, phase.mode, tm, frame);
    if (!publish_telescope_frame(comm, frame, live_mask)) {
      gkyl_gyrokinetic_app_cout(app, stderr, "Failed to publish frame %d.\n", frame);
      goto finish;
    }
    gkyl_gyrokinetic_app_cout(app, stdout,
      "Completed frame %d mode=%s steps=%ld discarded_steps=%ld live_mask=%d dt_min=%.9g dt_max=%.9g max_field_correction_Te0=%.9g wall_seconds=%.6g\n",
      frame, telescope_names[phase.mode], steps, discarded_steps, live_mask, min_step, max_step, max_jump, gkyl_time_diff_now_sec(tic));
    continue;

replay_live:
    gkyl_gyrokinetic_app_cout(app, stderr,
      "Replay from frame %d with active %s and a live field; discard %ld accepted steps (%.4g wall seconds).\n",
      frame-1, active, steps, gkyl_time_diff_now_sec(tic));
    live_mask |= bit;
    discarded_steps = steps;
    gkyl_gyrokinetic_app_release(app);
    app = restore_telescope(input, frame-1);
    if (!app) return EXIT_FAILURE;
    configured = TEL_SEED;
    tm = start;
    goto retry_interval;
  }
  rc = EXIT_SUCCESS;
finish:
  gkyl_gyrokinetic_app_stat_write(app);
  gkyl_gyrokinetic_app_release(app);
  return rc;
}
