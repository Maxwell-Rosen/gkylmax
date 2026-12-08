// Common plasma, phase driver and application setup for the tandem, kinetic
// and radially resolved mirror inputs. Each model supplies its ICs and sources.
#ifndef GK_THESIS_MIRROR_CASE_H
#define GK_THESIS_MIRROR_CASE_H

#include <string.h>
#include "sim.h"
#include "beam_defaults.h"

#ifndef GK_POA_NPSI
#define GK_POA_NPSI 4
#endif
#ifndef GK_POA_CDIM
#define GK_POA_CDIM 1
#endif
#ifndef GK_POA_KINETIC_ELC
#define GK_POA_KINETIC_ELC 0
#endif

#ifndef GK_POA_GEOMETRY_SETUP
#define GK_POA_GEOMETRY_SETUP lorentzian_geometry
#endif
static void GK_POA_GEOMETRY_SETUP(struct gk_mirror_ctx *ctx);
static void configure_case(struct gk_mirror_ctx *ctx, struct gkyl_gyrokinetic_species *ion,
  struct gkyl_gyrokinetic_species *elc, struct gkyl_gyrokinetic_field *field);

static void
map_nonuniform_velocity(const double *vc, double *vp, double vpar_max, double mu_max)
{
  const double b = 1.4, cmu = vc[1];
  vp[0] = vpar_max*tan(vc[0]*b)/tan(b);
  vp[1] = mu_max * (cmu < 0.2 ? 0.04 * cmu : cmu * cmu * cmu);
}

static void
mapc2p_vel_ion(double t, const double *vc, double *vp, void *context)
{
  const struct gk_mirror_ctx *ctx = context;
  map_nonuniform_velocity(vc, vp, ctx->vpar_max_ion, ctx->mu_max_ion);
}

static void
mapc2p_vel_elc(double t, const double *vc, double *vp, void *context)
{
  const struct gk_mirror_ctx *ctx = context;
  if (GK_POA_KINETIC_ELC) {
    map_nonuniform_velocity(vc, vp, ctx->vpar_max_elc, ctx->mu_max_elc);
  } else {
    vp[0] = ctx->vpar_max_elc*vc[0];
    vp[1] = ctx->mu_max_elc*pow(vc[1],4);
  }
}

static void
init_phases(struct gk_mirror_ctx *ctx)
{
  const struct gkyl_gyrokinetic_fdot_multiplier_comp loss_cone = {
    .type = GKYL_GK_FDOT_MULTIPLIER_LOSS_CONE, .cellwise_const = true, .write_diagnostics = true,
  };
  struct gkyl_gyrokinetic_fdot_multiplier_comp dilation = {
    .type = GKYL_GK_FDOT_MULTIPLIER_FIXED_FACTOR_TIMES_OMEGA_MAX,
    .cellwise_const = true, .write_diagnostics = true,
    .cfl_factor_times_omega_max = GK_POA_BEAM_CFL_FACTOR_OAP,
  };
  struct gk_poa_phase_params oap = {
    .phase = GK_POA_OAP, .duration = GK_POA_BEAM_TAU_OAP, .num_frames = GK_POA_BEAM_NUM_FRAMES_OAP,
    .ion = { .alpha = GK_POA_BEAM_ALPHA_OAP,
      .fdot = { .num_multipliers = 2, .multiplier = {loss_cone, dilation} } },
  };
  dilation.cfl_factor_times_omega_max = GK_POA_BEAM_CFL_FACTOR_FDP;
  struct gk_poa_phase_params fdp = {
    .phase = GK_POA_FDP, .duration = GK_POA_BEAM_TAU_FDP, .num_frames = GK_POA_BEAM_NUM_FRAMES_FDP,
    .ion = { .alpha = GK_POA_BEAM_ALPHA_FDP,
      .fdot = { .num_multipliers = 1, .multiplier = {dilation} } },
    .damping_type = GKYL_GK_DAMPING_LOW_PASS_FILTER, .damping_rate_const = 1.0/5e-6,
  };
#if GK_POA_KINETIC_ELC
  oap.cfl_frac_omegaH = GK_POA_KINETIC_CFL_OMEGAH_OAP;
  oap.elc = oap.ion;
  fdp.elc = fdp.ion;
  // Retain the component settings of the kinetic input for each species.
  oap.ion.fdot.multiplier[0].time_dilation_scale_const = 1.0;
  fdp.ion.fdot.multiplier[0].time_dilation_scale_const = 1.0;
  oap.elc.fdot.multiplier[0].time_dilation_scale_const = GK_POA_KINETIC_ELC_SCALE_OAP;
  fdp.elc.fdot.multiplier[0].time_dilation_scale_const = GK_POA_KINETIC_ELC_SCALE_FDP;
#endif

  struct gk_poa_phase_params final_fdp = fdp;
  final_fdp.duration = GK_POA_BEAM_TAU_FDP_EXTRA;
  final_fdp.num_frames = GK_POA_BEAM_NUM_FRAMES_FDP_EXTRA;

  const int pairs = GK_POA_BEAM_NUM_CYCLES;
  ctx->num_phases = 2*pairs + 1;
  ctx->poa_phases = gkyl_calloc(ctx->num_phases, sizeof *ctx->poa_phases);
  for (int i = 0; i < pairs; ++i) {
    // The kinetic continuation relaxes the donated state with an FDP first.
    ctx->poa_phases[2*i]   = GK_POA_KINETIC_ELC ? fdp : oap;
    ctx->poa_phases[2*i+1] = GK_POA_KINETIC_ELC ? oap : fdp;
  }
  ctx->poa_phases[2*pairs] = final_fdp;
  ctx->t_end = pairs*(oap.duration + fdp.duration) + final_fdp.duration;
  ctx->num_frames = pairs*(oap.num_frames + fdp.num_frames) + final_fdp.num_frames;
}

static void
lorentzian_geometry(struct gk_mirror_ctx *ctx)
{
  ctx->RatZeq0 = 0.10;
  ctx->Z_min = -2.5;
  ctx->Z_max = 2.5;
  ctx->mcB = GK_POA_BEAM_MCB;
  ctx->gamma = GK_POA_BEAM_GAMMA;
  ctx->Z_m = 0.98;
  ctx->psi_eval = psi_RZ(ctx->RatZeq0, 0.0, ctx);
  if (ctx->cdim == 2) {
    ctx->psi_max = ctx->psi_eval;
    ctx->psi_min = psi_RZ(ctx->RatZeq0*0.1, 0.0, ctx);
  }
  double bvec[3], midplane[] = {ctx->psi_eval, 0.0, 0.0};
  bfield_func(0.0, midplane, bvec, ctx);
  ctx->Bmag_midp = sqrt(bvec[0]*bvec[0] + bvec[1]*bvec[1] + bvec[2]*bvec[2]);
  ctx->z_min = z_psiZ(ctx->psi_eval, ctx->Z_min, ctx);
  ctx->z_max = z_psiZ(ctx->psi_eval, ctx->Z_max, ctx);
}

static struct gk_mirror_ctx
create_ctx(void)
{
  const double eV = GKYL_ELEMENTARY_CHARGE;
  struct gk_mirror_ctx ctx = {
    .cdim = GK_POA_CDIM, .vdim = 2, .poly_order = 1,
    .mi = 2.014 * GKYL_PROTON_MASS, .me = GKYL_ELECTRON_MASS,
    .qi = eV, .qe = -eV, .Te0 = 940 * eV, .n0 = 3e19, .B_p = 0.53, .beta = 0.4,
    .nuFrac = 1.0,
    .Nz = GK_POA_BEAM_NZ, .Nvpar = GK_POA_BEAM_NVPAR, .Nmu = GK_POA_BEAM_NMU,
    .Nvpar_elc = GK_POA_BEAM_NVPAR_ELC, .Nmu_elc = GK_POA_BEAM_NMU_ELC,
    .write_phase_freq = 1, .int_diag_calc_freq = 100,
    .dt_failure_tol = 1e-4, .num_failures_max = 20,
  };
  ctx.tau = pow(ctx.B_p, 2.)*ctx.beta/(2.*GKYL_MU0*ctx.n0*ctx.Te0) - 1.;
  ctx.Ti0 = ctx.tau*ctx.Te0;
  ctx.logLambdaIon = 6.6 - 0.5*log(ctx.n0/1e20) + 1.5*log(ctx.Ti0/eV);
  ctx.nuIon = ctx.nuFrac*ctx.logLambdaIon*pow(eV, 4.)*ctx.n0 /
    (12*pow(M_PI, 1.5)*pow(GKYL_EPSILON0, 2.)*sqrt(ctx.mi)*pow(ctx.Ti0, 1.5));

  ctx.vti = sqrt(ctx.Ti0/ctx.mi);
  ctx.vte = sqrt(ctx.Te0/ctx.me);
  ctx.vpar_max_ion = 16*ctx.vti;
  ctx.vpar_max_elc = (GK_POA_KINETIC_ELC ? 16 : 4)*ctx.vte;
  ctx.mu_max_ion = ctx.mi*pow(3*ctx.vti, 2.)/(2*ctx.B_p);
  ctx.mu_max_elc = ctx.me*pow(4*ctx.vte, 2.)/(2*ctx.B_p);
  if (ctx.cdim == 2) {
    ctx.Npsi = GK_POA_NPSI;
    ctx.cells[0] = ctx.Npsi;
  }
  ctx.cells[ctx.cdim-1] = ctx.Nz;
  ctx.cells[ctx.cdim] = ctx.Nvpar;
  ctx.cells[ctx.cdim+1] = ctx.Nmu;
  GK_POA_GEOMETRY_SETUP(&ctx);
  init_phases(&ctx);
  return ctx;
}

// Initial settings for the evolved ion and kinetic electron. The POA driver
// installs the active phase operators before the first update of each phase.
static struct gkyl_gyrokinetic_species
evolving_species(struct gk_mirror_ctx *ctx, bool electron, int nvpar, int nmu)
{
  struct gkyl_gyrokinetic_species species = {
    .charge = electron ? ctx->qe : ctx->qi, .mass = electron ? ctx->me : ctx->mi,
    .vdim = ctx->vdim, .lower = {-1.0, 0.0}, .upper = {1.0, 1.0}, .cells = {nvpar, nmu},
    .polarization_density = ctx->n0,
    .mapc2p = { .mapping = electron ? mapc2p_vel_elc : mapc2p_vel_ion, .ctx = ctx },
    .collisionless = { .type = GKYL_GK_COLLISIONLESS_ES, .scale_factor = 1.0,
      .write_diagnostics = true },
    .collisions = { .collision_id = GKYL_LBO_COLLISIONS, .den_ref = ctx->n0,
      .temp_ref = electron ? ctx->Te0 : ctx->Ti0,
      .num_cross_collisions = 1, .write_diagnostics = true },
    .source = {
      .num_sources = 1,
      .diagnostics = {
        .num_diag_moments = electron ? 6 : 7,
        .diag_moments = { GKYL_F_MOMENT_M0, GKYL_F_MOMENT_M1, GKYL_F_MOMENT_M2,
          GKYL_F_MOMENT_M2PAR, GKYL_F_MOMENT_M2PERP, GKYL_F_MOMENT_HAMILTONIAN,
          GKYL_F_MOMENT_BIMAXWELLIAN },
        .num_integrated_diag_moments = 1,
        .integrated_diag_moments = { electron ? GKYL_F_MOMENT_M0M1M2PARM2PERP : GKYL_F_MOMENT_HAMILTONIAN },
      },
    },
    .positivity = { .type = GKYL_GK_POSITIVITY_SHIFT, .write_diagnostics = true },
    .bcs = {
#if GK_POA_CDIM == 2
      { .dir = 0, .edge = GKYL_LOWER_EDGE, .type = GKYL_BC_GK_SPECIES_ZERO_FLUX },
      { .dir = 0, .edge = GKYL_UPPER_EDGE, .type = GKYL_BC_GK_SPECIES_ABSORB },
#endif
      { .dir = GK_POA_CDIM-1, .edge = GKYL_LOWER_EDGE, .type = GKYL_BC_GK_SPECIES_SHEATH_CONDUCTING },
      { .dir = GK_POA_CDIM-1, .edge = GKYL_UPPER_EDGE, .type = GKYL_BC_GK_SPECIES_SHEATH_CONDUCTING },
    },
    .write_omega_cfl = true, .frequency_diagnostics = GK_POA_KINETIC_ELC,
    .num_diag_moments = 8,
    .diag_moments = { GKYL_F_MOMENT_BIMAXWELLIAN, GKYL_F_MOMENT_M0, GKYL_F_MOMENT_M1,
      GKYL_F_MOMENT_M2, GKYL_F_MOMENT_M2PAR, GKYL_F_MOMENT_M2PERP,
      GKYL_F_MOMENT_M3PAR, GKYL_F_MOMENT_M3PERP },
    .num_integrated_diag_moments = 1, .integrated_diag_moments = { GKYL_F_MOMENT_HAMILTONIAN },
    .num_time_rate_diagnostics = 5,
    .time_rate_diagnostics = { GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_INTEGRATED_MOMENTS,
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_ABS_INTEGRATED_MOMENTS, GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_MOMENTS,
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_ABS_MOMENTS, GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT },
    .boundary_flux_diagnostics = { .num_integrated_diag_moments = 1,
      .integrated_diag_moments = {GKYL_F_MOMENT_HAMILTONIAN} },
  };
  strcpy(species.name, electron ? "elc" : "ion");
  strcpy(species.collisions.collide_with[0], electron ? "ion" : "elc");
  return species;
}

int
main(int argc, char **argv)
{
  struct gkyl_app_args args = parse_app_args(argc, argv);
  int rank = 0;
#ifdef GKYL_HAVE_MPI
  if (args.use_mpi) {
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  }
#endif
  if (args.trace_mem) {
    gkyl_cu_dev_mem_debug_set(true);
    gkyl_mem_debug_set(true);
  }
  struct gk_mirror_ctx ctx = create_ctx();
  if (rank == 0)
    print_ctx(&ctx);

  struct gkyl_comm *comm = gkyl_gyrokinetic_comms_new(args.use_mpi, args.use_gpu, stderr);
  struct gkyl_gyrokinetic_species ion = evolving_species(&ctx, false,
    APP_ARGS_CHOOSE(args.vcells[0], ctx.Nvpar), APP_ARGS_CHOOSE(args.vcells[1], ctx.Nmu));
  struct gkyl_gyrokinetic_species elc = {0};
  if (GK_POA_KINETIC_ELC)
    elc = evolving_species(&ctx, true, ctx.Nvpar_elc, ctx.Nmu_elc);
  struct gkyl_gyrokinetic_field field = { .time_rate_diagnostics = true };
  configure_case(&ctx, &ion, &elc, &field);

  struct gkyl_gk inp = {
    .name = "zzim", .cdim = ctx.cdim, .poly_order = ctx.poly_order, .basis_type = args.basis_type,
    .geometry = {
      .geometry_id = GKYL_GEOMETRY_MIRROR,
      .world = { GK_POA_CDIM == 1 ? ctx.psi_eval : 0.0, 0.0 },
      .mirror_grid_info = {
        .filename_psi = GK_POA_BEAM_PSI_FILE, .rclose = 0.2,
        .zmin = ctx.Z_min, .zmax = ctx.Z_max, .include_axis = false,
        .fl_coord = GKYL_GEOMETRY_MIRROR_GRID_GEN_PSI_CART_Z,
      },
      .position_map_info = {
        .id = GKYL_PMAP_CONSTANT_DB_NUMERIC, .map_strength = 1.0,
        .maximum_slope_at_min_B = 4, .maximum_slope_at_max_B = 4,
        .gaussian_std = 0.25, .gaussian_max_integration_width = 1.0,
      },
    },
    .num_species = 2, .field = field, .parallelism = { .use_gpu = args.use_gpu, .comm = comm },
  };
  inp.species[0] = GK_POA_KINETIC_ELC ? elc : ion;
  inp.species[1] = GK_POA_KINETIC_ELC ? ion : elc;
  if (ctx.cdim == 2) {
    inp.lower[0] = ctx.psi_min;
    inp.upper[0] = ctx.psi_max;
  }
  inp.lower[ctx.cdim-1] = ctx.Z_min;
  inp.upper[ctx.cdim-1] = ctx.Z_max;
  for (int d = 0; d < ctx.cdim; ++d) {
    inp.cells[d] = APP_ARGS_CHOOSE(args.xcells[d], ctx.cells[d]);
    inp.parallelism.cuts[d] = args.cuts[d];
  }
  int result = run_poa_simulation(inp, ctx, args, GK_POA_KINETIC_ELC);
  gkyl_gyrokinetic_comms_release(comm);
  gkyl_free(ctx.poa_phases);
#ifdef GKYL_HAVE_MPI
  if (args.use_mpi) MPI_Finalize();
#endif
  return result;
}

#endif
