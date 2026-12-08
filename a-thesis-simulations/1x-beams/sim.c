#include <math.h>
#include <stdio.h>
#include <time.h>

#include <gkyl_alloc.h>
#include <gkyl_const.h>
#include <gkyl_eqn_type.h>
#include <gkyl_fem_poisson_bctype.h>
#include <gkyl_gyrokinetic.h>
#include <gkyl_math.h>
#include "../common-header/sim.h"

#include <rt_arg_parse.h>

#include "../common-header/beam_defaults.h"

// The initial density is uniform. The beam source fills the central cell during the OAP.
void
initial_density(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  fout[0] = 1e17;
}

void
initial_upar(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double z = xn[0];
  double c_s = 7 * sqrt(app->Te0/app->mi);
  if (fabs(z) <= app->Z_m)
  {
    fout[0] = 0.0;
  }
  else
  {
    fout[0] = fabs(z) / z * c_s * tanh(4 * (app->Z_max - app->Z_m) * fabs(fabs(z) - app->Z_m));
  }
}

void
eval_zero(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  fout[0] = 0.0;
}

void
initial_temp_ion(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  fout[0] = app->Ti0/10.0;
}

void
initial_temp_elc(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  fout[0] = app->Te0;
}

void
eval_f_ion_source(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double z = xn[0];
  if (fabs(z) > app->Z_m) { // Leave only the source floor outside the throats.
    fout[0] = 1e-20;
    return;
  }
  double vpar = xn[1];
  double mu = xn[2];
  
  // Evaluate the analytic mirror field on the simulated flux surface.
  double bvec[3];
  double xc_in[3] = {app->psi_eval, 0.0, z};
  bfield_func(t, xc_in, bvec, ctx);
  double Bmag = sqrt(bvec[0]*bvec[0] + bvec[1]*bvec[1] + bvec[2]*bvec[2]);
  
  // Map the parallel speed to the midplane using magnetic energy conservation.
  double vpar_midp = sqrt(pow(vpar,2.) + 2*mu*(Bmag - app->Bmag_midp)/app->mi); // Neglect the electrostatic potential.
  double vperp = sqrt(2.0 * mu * app->B_p / app->mi);

  const double gamma0 = app->ion_source_amplitude;
  const double T_beam = app->ion_source_temp;
  const double sigma_beam = 2*T_beam/app->mi;
#if GK_POA_BEAM_MAXWELLIAN_SOURCE
  const double vtot2 = vpar_midp*vpar_midp + vperp*vperp;
  double source = fmax(gamma0 / sqrt(M_PI*sigma_beam) * exp(-vtot2/sigma_beam), 1e-20);
#else
  const double E_beam = GK_POA_BEAM_ENERGY_EV * GKYL_ELEMENTARY_CHARGE;
  double v_beam = sqrt(E_beam / app->mi);
  double source = fmax(gamma0 * exp (-1.0 * (pow(fabs(vpar_midp) - v_beam, 2) +
                                             pow(vperp - v_beam, 2)) / sigma_beam),1e-20);
#endif
  fout[0] = source;
}

void mapc2p_vel_ion(double t, const double *vc, double* GKYL_RESTRICT vp, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double vpar_max_ion = app->vpar_max_ion;
  double mu_max_ion = app->mu_max_ion;

  double cvpar = vc[0], cmu = vc[1];
  double b = 1.4;
  vp[0] = vpar_max_ion*tan(cvpar*b)/tan(b);
#if GK_POA_BEAM_PIECEWISE_MU
  // Three linear segments resolve both the R3 source and the low-mu loss cone.
  const double c1 = 0.125, c2 = 0.875;
  const double mu1 = 0.015 * mu_max_ion, mu2 = 0.55 * mu_max_ion;
  if (cmu <= c1)
    vp[1] = mu1 * cmu / c1;
  else if (cmu <= c2)
    vp[1] = mu1 + (mu2 - mu1) * (cmu - c1) / (c2 - c1);
  else
    vp[1] = mu2 + (mu_max_ion - mu2) * (cmu - c2) / (1.0 - c2);
#else
  double transition=0.2;
  int power = 3;
  if (cmu < transition) {
    vp[1] = mu_max_ion * pow(transition,power-1) * cmu;
  }
  else {
    vp[1] = mu_max_ion*pow(cmu,power);
  }
#endif
}

void mapc2p_vel_elc(double t, const double *vc, double* GKYL_RESTRICT vp, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double mu_max_elc = app->mu_max_elc;
  double vpar_max_elc = app->vpar_max_elc;
  double cvpar = vc[0], cmu = vc[1];
  vp[0] = vpar_max_elc*cvpar;
  vp[1] = mu_max_elc*pow(cmu,4);  // Quartic map in mu.
}

struct gk_mirror_ctx
create_ctx(void)
{
  struct gk_mirror_ctx ctx = {0};
  ctx.cdim = 1;
  ctx.vdim = 2;

  // Plasma parameters.
  const double eV = GKYL_ELEMENTARY_CHARGE;
  ctx.mi = 2.014 * GKYL_PROTON_MASS;
  ctx.qi = eV;
  ctx.me = GKYL_ELECTRON_MASS;
  ctx.qe = -eV;
  ctx.Te0 = 940 * eV;
  ctx.n0 = 3e19;
  ctx.ion_source_amplitude = GK_POA_BEAM_SOURCE_AMPLITUDE;
  ctx.ion_source_temp = GK_POA_BEAM_TEMPERATURE_EV * eV;
  ctx.B_p = 0.53; // Bmag at z=0.
  ctx.beta = 0.4;
  ctx.tau = pow(ctx.B_p, 2.) * ctx.beta / (2.0 * GKYL_MU0 * ctx.n0 * ctx.Te0) - 1.;
  ctx.Ti0 = ctx.tau * ctx.Te0;

  // Ion-ion collision frequency.
  ctx.nuFrac = 1.0;
  ctx.logLambdaIon = 6.6 - 0.5 * log(ctx.n0 / 1e20) + 1.5 * log(ctx.Ti0 / eV);
  ctx.nuIon = ctx.nuFrac * ctx.logLambdaIon * pow(eV, 4.) * ctx.n0 /
    (12 * pow(M_PI, 3. / 2.) * pow(GKYL_EPSILON0, 2.) * sqrt(ctx.mi) * pow(ctx.Ti0, 3. / 2.));

  // Velocity bounds and grid resolution.
  ctx.vti = sqrt(ctx.Ti0 / ctx.mi);
  ctx.vpar_max_ion = 16 * ctx.vti;
  ctx.mu_max_ion = ctx.mi * pow(3. * ctx.vti, 2.) / (2. * ctx.B_p);
  ctx.vte = sqrt(ctx.Te0 / ctx.me);
  ctx.vpar_max_elc = 4 * ctx.vte;
  ctx.mu_max_elc = ctx.me * pow(4. * ctx.vte, 2.) / (2. * ctx.B_p);

  ctx.Nz = GK_POA_BEAM_NZ;
  ctx.Nvpar = GK_POA_BEAM_NVPAR;
  ctx.Nmu = GK_POA_BEAM_NMU;
  ctx.cells[0] = ctx.Nz;
  ctx.cells[1] = ctx.Nvpar;
  ctx.cells[2] = ctx.Nmu;
  ctx.Nvpar_elc = GK_POA_BEAM_NVPAR_ELC;
  ctx.Nmu_elc = GK_POA_BEAM_NMU_ELC;
  ctx.poly_order = 1;

  // Mirror geometry.
  ctx.RatZeq0 = 0.10; // Radius of the field line at Z=0.
  ctx.Z_min = -2.5;
  ctx.Z_max = 2.5;
  ctx.mcB = GK_POA_BEAM_MCB;
  ctx.gamma = GK_POA_BEAM_GAMMA;
  ctx.Z_m = 0.98;
  ctx.psi_eval = psi_RZ(ctx.RatZeq0, 0.0, &ctx);

  // Calculate magnetic field magnitude at midplane (Z=0)
  double bvec[3];
  double xc_midp[3] = {ctx.psi_eval, 0.0, 0.0};
  bfield_func(0.0, xc_midp, bvec, &ctx);
  ctx.Bmag_midp = sqrt(bvec[0]*bvec[0] + bvec[1]*bvec[1] + bvec[2]*bvec[2]);

  ctx.z_min = z_psiZ(ctx.psi_eval, ctx.Z_min, &ctx);
  ctx.z_max = z_psiZ(ctx.psi_eval, ctx.Z_max, &ctx);

  ctx.write_phase_freq = 1; // Frequency of writing phase-space diagnostics (as a fraction of num_frames).
  ctx.int_diag_calc_freq = 100; // Frequency of calculating integrated diagnostics (as a factor of num_frames).
  ctx.dt_failure_tol = 1.0e-4; // Minimum allowable fraction of initial time-step.
  ctx.num_failures_max = 20; // Maximum allowable number of consecutive small time-steps.

  // The publication scan also reads the named phase parameters from this input.
  const struct gkyl_gyrokinetic_fdot_multiplier_comp loss_cone = {
    .type = GKYL_GK_FDOT_MULTIPLIER_LOSS_CONE,
    .cellwise_const = true,
    .write_diagnostics = true,
  };

  const double cfl_factor_times_omega_max = GK_POA_BEAM_CFL_FACTOR_FDP;
  const struct gkyl_gyrokinetic_fdot_multiplier_comp fdp_time_dilation = {
    .type = GKYL_GK_FDOT_MULTIPLIER_FIXED_FACTOR_TIMES_OMEGA_MAX,
    .cellwise_const = true,
    .write_diagnostics = true,
    .cfl_factor_times_omega_max = cfl_factor_times_omega_max,
  };

  struct gkyl_gyrokinetic_fdot_multiplier_comp oap_time_dilation = fdp_time_dilation;
  oap_time_dilation.cfl_factor_times_omega_max = GK_POA_BEAM_CFL_FACTOR_OAP;

  const struct gkyl_gyrokinetic_positivity phase_positivity = {
    .type = GK_POA_BEAM_POSITIVITY,
    .write_diagnostics = GK_POA_BEAM_POSITIVITY != GKYL_GK_POSITIVITY_NONE,
    .energy_drag = GK_POA_BEAM_ENERGY_DRAG,
  };

  const double alpha_oap = GK_POA_BEAM_ALPHA_OAP;
  const double tau_oap = GK_POA_BEAM_TAU_OAP;
  const int num_frames_oap = GK_POA_BEAM_NUM_FRAMES_OAP;
  struct gkyl_gyrokinetic_positivity oap_positivity = phase_positivity;
#ifdef GK_POA_BEAM_OAP_POSITIVITY_SHIFT
  oap_positivity.type = GKYL_GK_POSITIVITY_SHIFT;
  oap_positivity.write_diagnostics = true;
#endif
  const struct gk_poa_phase_params oap = {
    .phase = GK_POA_OAP,
#ifdef GK_POA_ENABLE_ORBIT_AVERAGE
    .is_static_field = true,
    .orbit_average = {
      .enabled = true, .distribute_source = true,
#ifdef GK_POA_BEAM_ORBIT_POSITIVITY
      .positivity = true,
#endif
      .frequency = GK_POA_BEAM_ORBIT_FREQUENCY, .num_energy_nodes = GK_POA_BEAM_ORBIT_ENERGY_NODES,
#ifdef GK_POA_BEAM_QUADRATIC_ENERGY_KNOTS
      .quadratic_energy_knots = true,
#endif
    },
#else
    .is_static_field = GK_POA_BEAM_ZERO_POTENTIAL,
#endif
    .num_frames = num_frames_oap,
    .duration = tau_oap,
    .ion = {
      .alpha = alpha_oap,
      .positivity = oap_positivity,
      .fdot = { .num_multipliers = 1 + GK_POA_BEAM_DILATE_OAP, .multiplier = { loss_cone, oap_time_dilation } },
    },
  };

  const double alpha_fdp = GK_POA_BEAM_ALPHA_FDP;
  const double tau_fdp = GK_POA_BEAM_TAU_FDP;
  const int num_frames_fdp = GK_POA_BEAM_NUM_FRAMES_FDP;
  const struct gk_poa_phase_params fdp = {
    .phase = GK_POA_FDP,
    .is_static_field = GK_POA_BEAM_ZERO_POTENTIAL,
    .num_frames = num_frames_fdp,
    .duration = tau_fdp,
    .ion = {
      .alpha = alpha_fdp,
      .positivity = phase_positivity,
      .fdot = { .num_multipliers = GK_POA_BEAM_DILATE_FDP, .multiplier = { fdp_time_dilation } },
    },
    .damping_type = GKYL_GK_DAMPING_LOW_PASS_FILTER,
    .damping_rate_const = 1.0/5e-6,
  };

  const double tau_fdp_extra = GK_POA_BEAM_TAU_FDP_EXTRA;
  const int num_frames_fdp_extra = GK_POA_BEAM_NUM_FRAMES_FDP_EXTRA;
  struct gk_poa_phase_params final_fdp = fdp;
  final_fdp.duration = tau_fdp_extra;
  final_fdp.num_frames = num_frames_fdp_extra;

  const int num_cycles = GK_POA_BEAM_NUM_CYCLES;
  int num_anneal = 0;
#ifdef GK_POA_BEAM_ANNEAL_STAGES
  const struct { double alpha, duration; } anneal[] = GK_POA_BEAM_ANNEAL_STAGES;
  num_anneal = sizeof anneal / sizeof anneal[0];
#endif
  ctx.num_phases = 2*num_cycles + num_anneal + 1;
  ctx.poa_phases = gkyl_calloc(ctx.num_phases, sizeof *ctx.poa_phases);
  for (int i = 0; i < num_cycles; ++i) {
    ctx.poa_phases[2*i] = oap;
    ctx.poa_phases[2*i+1] = fdp;
  }
#ifdef GK_POA_BEAM_ANNEAL_STAGES
  for (int i = 0; i < num_anneal; ++i) {
    struct gk_poa_phase_params *stage = &ctx.poa_phases[2*num_cycles+i];
    *stage = oap;
    stage->ion.alpha = anneal[i].alpha;
    stage->duration = anneal[i].duration;
  }
#endif
  ctx.poa_phases[ctx.num_phases-1] = final_fdp;
  for (int i = 0; i < ctx.num_phases; ++i) {
    ctx.t_end += ctx.poa_phases[i].duration;
    ctx.num_frames += ctx.poa_phases[i].num_frames;
  }

  return ctx;
}

void
release_ctx(struct gk_mirror_ctx *ctx)
{
  gkyl_free(ctx->poa_phases);
}

int main(int argc, char **argv)
{
  struct gkyl_app_args app_args = parse_app_args(argc, argv);

#ifdef GKYL_HAVE_MPI
  if (app_args.use_mpi) MPI_Init(&argc, &argv);
#endif

  if (app_args.trace_mem) {
    gkyl_cu_dev_mem_debug_set(true);
    gkyl_mem_debug_set(true);
  }

  struct gk_mirror_ctx ctx = create_ctx(); // Context for init functions.

  int rank = 0;
#ifdef GKYL_HAVE_MPI
  if (app_args.use_mpi) MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
  if (rank == 0)
    print_ctx(&ctx);

  int cells_x[ctx.cdim], cells_v[ctx.vdim];
  for (int d=0; d<ctx.cdim; d++)
    cells_x[d] = APP_ARGS_CHOOSE(app_args.xcells[d], ctx.cells[d]);
  for (int d=0; d<ctx.vdim; d++)
    cells_v[d] = APP_ARGS_CHOOSE(app_args.vcells[d], ctx.cells[ctx.cdim+d]);

  // Construct communicator for use in app.
  struct gkyl_comm *comm = gkyl_gyrokinetic_comms_new(app_args.use_mpi, app_args.use_gpu, stderr);

  struct gkyl_gyrokinetic_species ion = {
    .name = "ion",
    .charge = ctx.qi,
    .mass = ctx.mi,
    .vdim = ctx.vdim,
    .lower = {-1.0, 0.0},
    .upper = { 1.0, 1.0},
    .cells = { cells_v[0], cells_v[1]},
    .polarization_density = ctx.n0,

#ifdef GK_POA_BEAM_ION_IC_FILE
    .init_from_file = { .type = GKYL_IC_IMPORT_F, .file_name = GK_POA_BEAM_ION_IC_FILE },
#else
    .projection = {
      .proj_id = GKYL_PROJ_MAXWELLIAN_PRIM,
      .density = initial_density,
      .ctx_density = &ctx,
      .upar = initial_upar,
      .ctx_upar = &ctx,
      .temp = initial_temp_ion,
      .ctx_temp = &ctx,
    },
#endif

    .mapc2p = {
      .mapping = mapc2p_vel_ion,
      .ctx = &ctx,
    },

    .collisionless = {
      .type = GKYL_GK_COLLISIONLESS_ES,
      .scale_factor = 1.0, // Will be replaced below.
      .write_diagnostics = true,
    },

    .collisions = {
      .collision_id = GKYL_LBO_COLLISIONS,
      .den_ref = ctx.n0,
      .temp_ref = ctx.Ti0,
      .write_diagnostics = true,
#if GK_POA_BEAM_CROSS_COLLISIONS
      .num_cross_collisions = 1,
      .collide_with = { "elc" },
#endif
    },
    .source = {
      .source_id = GKYL_PROJ_SOURCE,
      .num_sources = 1,
      .projection[0] = {
        .proj_id = GKYL_PROJ_FUNC,
        .func = eval_f_ion_source,
        .ctx_func = &ctx,
      },
      .diagnostics = {
        .num_diag_moments = 7,
        .diag_moments = { GKYL_F_MOMENT_M0, GKYL_F_MOMENT_M1, GKYL_F_MOMENT_M2, GKYL_F_MOMENT_M2PAR, GKYL_F_MOMENT_M2PERP, GKYL_F_MOMENT_HAMILTONIAN, GKYL_F_MOMENT_BIMAXWELLIAN},
        .num_integrated_diag_moments = 1,
        .integrated_diag_moments = { GKYL_F_MOMENT_HAMILTONIAN },
      },
    },
    .positivity = {
      .type = GKYL_GK_POSITIVITY_SHIFT,
      .energy_drag = GK_POA_BEAM_ENERGY_DRAG,
      .write_diagnostics = true,
    },

    .bcs = {
      { .dir = 0, .edge = GKYL_LOWER_EDGE, .type = GKYL_BC_GK_SPECIES_SHEATH_CONDUCTING },
      { .dir = 0, .edge = GKYL_UPPER_EDGE, .type = GKYL_BC_GK_SPECIES_SHEATH_CONDUCTING },
    },
    .write_omega_cfl = true,
    .num_diag_moments = 8,
    .diag_moments = {GKYL_F_MOMENT_BIMAXWELLIAN, GKYL_F_MOMENT_M0, GKYL_F_MOMENT_M1, GKYL_F_MOMENT_M2, GKYL_F_MOMENT_M2PAR, GKYL_F_MOMENT_M2PERP, GKYL_F_MOMENT_M3PAR, GKYL_F_MOMENT_M3PERP },
    .num_integrated_diag_moments = 1,
    .integrated_diag_moments = { GKYL_F_MOMENT_HAMILTONIAN },
    .num_time_rate_diagnostics = 5,
    .time_rate_diagnostics = {
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_INTEGRATED_MOMENTS,
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_ABS_INTEGRATED_MOMENTS,
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_MOMENTS,
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT_ABS_MOMENTS,
      GKYL_GK_TIME_RATE_DIAGNOSTIC_FDOT,
    },

    .boundary_flux_diagnostics = {
      .num_integrated_diag_moments = 1,
      .integrated_diag_moments = { GKYL_F_MOMENT_HAMILTONIAN},
    },
  };


#if GK_POA_BEAM_CROSS_COLLISIONS
  struct gkyl_gyrokinetic_species elc = {
    .name = "elc",
    .charge = ctx.qe,
    .mass = ctx.me,
    .vdim = ctx.vdim,
    .lower = {-1.0, 0.0},
    .upper = { 1.0, 1.0},
    .cells = { ctx.Nvpar_elc, ctx.Nmu_elc },

    .polarization_density = ctx.n0,

    .mapc2p = {
      .mapping = mapc2p_vel_elc,
      .ctx = &ctx,
    },

    .projection = {
      .proj_id = GKYL_PROJ_MAXWELLIAN_PRIM,
      .density = initial_density,
      .ctx_density = &ctx,
      .upar = eval_zero,
      .ctx_upar = &ctx,
      .temp = initial_temp_elc,
      .ctx_temp = &ctx,
      .correct_all_moms = true,
    },

    .collisions =  {
      .collision_id = GKYL_LBO_COLLISIONS,
      .num_cross_collisions = 1,
      .collide_with = { "ion" },
      .den_ref = ctx.n0,
      .temp_ref = ctx.Te0,
      .not_in_dfdt = true,
      .write_diagnostics = true,
    },

    .scaling = {
#if GK_POA_BEAM_ZERO_POTENTIAL
      .type = GKYL_GK_SPECIES_SCALING_FIXED_FRACTION,
      .ref_species_name = "ion", .fixed_fraction = 1.0,
#else
      .type = GKYL_GK_SPECIES_SCALING_BOLTZMANN,
#endif
    },

    .num_diag_moments = 1,
    .diag_moments = {GKYL_F_MOMENT_MAXWELLIAN},
  };

#endif

  struct gkyl_gyrokinetic_field field = {
    .gkfield_id = GKYL_GK_FIELD_BOLTZMANN_AMBIPOLAR,
    .electron_mass = ctx.me,
    .electron_charge = ctx.qe,
    .electron_temp = ctx.Te0,
    .zero_init_field = GK_POA_BEAM_ZERO_POTENTIAL,
    .is_static = GK_POA_BEAM_ZERO_POTENTIAL,
    .time_rate_diagnostics = true,
  };

  struct gkyl_mirror_geo_grid_inp grid_inp = {
    .filename_psi = GK_POA_BEAM_PSI_FILE,
    .rclose = 0.2, // closest R to region of interest
    .zmin = -2.5,  // Z of lower boundary
    .zmax =  2.5,  // Z of upper boundary
    .include_axis = false, // Include R=0 axis in grid
    .fl_coord = GKYL_GEOMETRY_MIRROR_GRID_GEN_PSI_CART_Z, // coordinate system for psi grid
  };

  struct gkyl_gk app_inp = {  // GK app
    .name = "zzim",
    .cdim = ctx.cdim,
    .lower = {ctx.Z_min},
    .upper = {ctx.Z_max},
    .cells = { cells_x[0] },
    .poly_order = ctx.poly_order,
    .basis_type = app_args.basis_type,

    .geometry = {
      .geometry_id = GKYL_GEOMETRY_MIRROR,
      .world = {ctx.psi_eval, 0.0},
      .mirror_grid_info = grid_inp,
      .position_map_info = {
        .id = GKYL_PMAP_CONSTANT_DB_NUMERIC,
        .map_strength = 1.0,
        .maximum_slope_at_min_B = 4,
        .maximum_slope_at_max_B = 4,
        .gaussian_std = 0.25,
        .gaussian_max_integration_width = 1.0,
      },
    },

    .num_periodic_dir = 0,
    .periodic_dirs = {},

#if GK_POA_BEAM_CROSS_COLLISIONS
    .num_species = 2,
    .species = {ion, elc},
#else
    .num_species = 1,
    .species = {ion},
#endif

    .field = field,

    .parallelism = {
      .use_gpu = app_args.use_gpu,
      .cuts = { app_args.cuts[0] },
      .comm = comm,
    },
  };

  bool is_kinetic_elc = false;
  int status = run_poa_simulation(app_inp, ctx, app_args, is_kinetic_elc);

  gkyl_gyrokinetic_comms_release(comm);
  release_ctx(&ctx);
  
#ifdef GKYL_HAVE_MPI
  if (app_args.use_mpi)
    MPI_Finalize();
#endif
  return status;
}
