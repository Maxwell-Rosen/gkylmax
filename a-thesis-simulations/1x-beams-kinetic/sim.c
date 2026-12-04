// Kinetic continuation of the 1x Boltzmann beams case, with a new time origin.
#ifndef GK_POA_KINETIC_DONOR
#define GK_POA_KINETIC_DONOR GK_POA_ROOT "/1x-beams/zzim-"
#endif
#ifndef GK_POA_KINETIC_DONOR_FRAME
#define GK_POA_KINETIC_DONOR_FRAME 75
#endif
#ifndef GK_POA_KINETIC_SOURCE_AMPLITUDE
#define GK_POA_KINETIC_SOURCE_AMPLITUDE 1948889.53472
#endif
#ifndef GK_POA_KINETIC_SOURCE_TEMPERATURE_EV
#define GK_POA_KINETIC_SOURCE_TEMPERATURE_EV 400
#endif
#ifndef GK_POA_KINETIC_KPERP_RHOS
#define GK_POA_KINETIC_KPERP_RHOS 0.1
#endif
#define GK_POA_GEOMETRY_SETUP kinetic_geometry
#include "../common-header/kinetic_beams.h"

#define FRAME_STRING_IMPL(n) #n
#define FRAME_STRING(n) FRAME_STRING_IMPL(n)
#define DONOR_FRAME_SUFFIX "_" FRAME_STRING(GK_POA_KINETIC_DONOR_FRAME) ".gkyl"

static void
kinetic_geometry(struct gk_mirror_ctx *ctx)
{
  lorentzian_geometry(ctx);
  double cs = sqrt(ctx->Te0/ctx->mi);
  double omega_ci = ctx->qi*ctx->B_p/ctx->mi;
  ctx->kperp = GK_POA_KINETIC_KPERP_RHOS/(cs/omega_ci);
}

// Evaluate initial conditions
static void
initial_upar_elc(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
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

static void
initial_temp_elc(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  fout[0] = app->Te0;
}

// Midplane-mapped approximation to the bounce-averaged electron source.
static void
eval_f_elc_source(double t, const double *GKYL_RESTRICT xn, double *GKYL_RESTRICT fout, void *ctx)
{
  struct gk_mirror_ctx *app = ctx;
  double z = xn[0];
  if (fabs(z) > app->Z_m) {
    fout[0] = 1e-20;
    return;
  }
  double vpar = xn[1];
  double mu = xn[2];

  double bvec[3];
  double xc_in[3] = {app->psi_eval, 0.0, z};
  bfield_func(t, xc_in, bvec, ctx);
  double Bmag = sqrt(bvec[0]*bvec[0] + bvec[1]*bvec[1] + bvec[2]*bvec[2]);

  // Map to the midplane using energy conservation, as in the original source.
  double vpar_midp = sqrt(pow(vpar,2.) + 2*mu*(Bmag - app->Bmag_midp)/app->mi); // Ignore potential for now
  double vperp = sqrt(2.0 * mu * app->B_p / app->mi); // Preserve the original midplane-field convention.

  double gamma0 = GK_POA_KINETIC_SOURCE_AMPLITUDE; // Original normalization; recalibrate if the source/grid changes.
  double T_beam = GK_POA_KINETIC_SOURCE_TEMPERATURE_EV * GKYL_ELEMENTARY_CHARGE;
  double sigma_beam = 2*T_beam/app->mi;

  double vtot2 = pow(vpar_midp,2.) + pow(vperp,2.);

  double source = fmax(gamma0 * sqrt(1/(M_PI*sigma_beam)) * exp (-1.0 * vtot2 / sigma_beam),1e-20);

  fout[0] = source;
}

static void
configure_case(struct gk_mirror_ctx *ctx, struct gkyl_gyrokinetic_species *ion,
  struct gkyl_gyrokinetic_species *elc, struct gkyl_gyrokinetic_field *field)
{
  ion->scale_with_polarization = true;
  ion->init_from_file = (struct gkyl_gyrokinetic_ic_import) {
    .type = GKYL_IC_IMPORT_F, .file_name = GK_POA_KINETIC_DONOR "ion" DONOR_FRAME_SUFFIX,
  };
  ion->source.source_id = GKYL_SOURCE_FROMFILE;
  ion->source.source_import[0] = (struct gkyl_gyrokinetic_ic_import) {
    .type = GKYL_IC_IMPORT_F, .file_name = GK_POA_KINETIC_DONOR "ion_source_0.gkyl",
  };
  elc->projection = (struct gkyl_gyrokinetic_projection) {
    .proj_id = GKYL_PROJ_MAXWELLIAN_PRIM,
    .density_import = { .type = GKYL_IC_IMPORT_F,
      .file_name = GK_POA_KINETIC_DONOR "ion_M0" DONOR_FRAME_SUFFIX },
    .upar = initial_upar_elc, .ctx_upar = ctx, .temp = initial_temp_elc, .ctx_temp = ctx,
  };
  elc->source.source_id = GKYL_PROJ_SOURCE;
  elc->source.projection[0] = (struct gkyl_gyrokinetic_projection) {
    .proj_id = GKYL_PROJ_FUNC, .func = eval_f_elc_source, .ctx_func = ctx,
  };
  field->polarization_bmag = ctx->B_p;
  field->kperpSq = pow(ctx->kperp, 2.);
  field->polarization_potential_import = (struct gkyl_gyrokinetic_ic_import) {
    .type = GKYL_IC_IMPORT_F, .file_name = GK_POA_KINETIC_DONOR "field" DONOR_FRAME_SUFFIX,
  };
}
