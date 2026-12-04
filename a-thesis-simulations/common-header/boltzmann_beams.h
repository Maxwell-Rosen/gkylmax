// Maxwellian ICs and the beam source shared by the tandem and 2x Boltzmann cases.
#ifndef GK_THESIS_BOLTZMANN_BEAMS_H
#define GK_THESIS_BOLTZMANN_BEAMS_H
#include "mirror_case.h"

static void
initial_density(double t, const double *xn, double *out, void *ctx)
{
  out[0] = 1e17;
}
static void
initial_upar(double t, const double *xn, double *out, void *context)
{
  const struct gk_mirror_ctx *ctx = context;
  const double z = xn[ctx->cdim-1];
  const double throat = ctx->L_plugs > 0 ? 0.5*ctx->L_center + ctx->L_plugs : ctx->Z_m;
  const double speed = 7*sqrt(ctx->Te0/ctx->mi);
  out[0] = fabs(z) <= throat ? 0.0 :
    copysign(speed,z)*tanh(4*(ctx->Z_max-throat)*(fabs(z)-throat));
}
static void
zero_upar(double t, const double *xn, double *out, void *context)
{
  out[0] = 0.;
}
static void
initial_temp_ion(double t, const double *xn, double *out, void *context)
{
  const struct gk_mirror_ctx *ctx = context;
  out[0] = ctx->Ti0/10.;
}
static void
initial_temp_elc(double t, const double *xn, double *out, void *context)
{
  const struct gk_mirror_ctx *ctx = context;
  out[0] = ctx->Te0;
}

static void
ion_source(double t, const double *xn, double *out, void *context)
{
  struct gk_mirror_ctx *ctx = context;
  double z = xn[ctx->cdim-1];
  const double inner = 0.5*ctx->L_center;
  const double outer = ctx->L_plugs > 0 ? inner + ctx->L_plugs : ctx->Z_m;
  if (fabs(z) < inner || fabs(z) > outer) {
    out[0] = 1e-20;
    return;
  }

  // Each 2x flux surface receives the beam evaluated on the 1x reference surface.
  double b[3], point[] = {ctx->psi_eval, 0.0, z};
  if (ctx->L_plugs > 0)
    bfield_func_tandem(t, point, b, ctx);
  else
    bfield_func(t, point, b, ctx);
  double bmag = sqrt(b[0]*b[0] + b[1]*b[1] + b[2]*b[2]);
  double vpar = xn[ctx->cdim], mu = xn[ctx->cdim+1];
  double vpar_mid = sqrt(vpar*vpar + 2*mu*(bmag-ctx->Bmag_midp)/ctx->mi);
  double vperp = sqrt(2*mu*ctx->B_p/ctx->mi);
  double vbeam = sqrt(GK_POA_BEAM_ENERGY_EV*GKYL_ELEMENTARY_CHARGE/ctx->mi);
  double sigma = 2*GK_POA_BEAM_TEMPERATURE_EV*GKYL_ELEMENTARY_CHARGE/ctx->mi;
  out[0] = fmax(GK_POA_BEAM_SOURCE_AMPLITUDE*
    exp(-(pow(fabs(vpar_mid)-vbeam, 2) + pow(vperp-vbeam, 2))/sigma), 1e-20);
}

static void
configure_case(struct gk_mirror_ctx *ctx, struct gkyl_gyrokinetic_species *ion,
  struct gkyl_gyrokinetic_species *elc, struct gkyl_gyrokinetic_field *field)
{
  ion->projection = (struct gkyl_gyrokinetic_projection) {
    .proj_id = GKYL_PROJ_MAXWELLIAN_PRIM, .density = initial_density, .ctx_density = ctx,
    .upar = initial_upar, .ctx_upar = ctx, .temp = initial_temp_ion, .ctx_temp = ctx,
  };
  ion->source.source_id = GKYL_PROJ_SOURCE;
  ion->source.projection[0] = (struct gkyl_gyrokinetic_projection) {
    .proj_id = GKYL_PROJ_FUNC, .func = ion_source, .ctx_func = ctx,
  };
  *elc = (struct gkyl_gyrokinetic_species) {
    .name = "elc", .charge = ctx->qe, .mass = ctx->me, .vdim = ctx->vdim,
    .lower = {-1.0, 0.0}, .upper = {1.0, 1.0}, .cells = {ctx->Nvpar_elc, ctx->Nmu_elc},
    .polarization_density = ctx->n0, .mapc2p = {.mapping = mapc2p_vel_elc, .ctx = ctx},
    .projection = { .proj_id = GKYL_PROJ_MAXWELLIAN_PRIM,
      .density = initial_density, .ctx_density = ctx, .upar = zero_upar, .ctx_upar = ctx,
      .temp = initial_temp_elc, .ctx_temp = ctx, .correct_all_moms = true },
    .collisions = { .collision_id = GKYL_LBO_COLLISIONS,
      .num_cross_collisions = 1, .collide_with = {"ion"},
      .den_ref = ctx->n0, .temp_ref = ctx->Te0, .not_in_dfdt = true, .write_diagnostics = true },
    .scaling = { .type = GKYL_GK_SPECIES_SCALING_BOLTZMANN },
    .num_diag_moments = 1, .diag_moments = {GKYL_F_MOMENT_MAXWELLIAN},
  };
  field->gkfield_id = GKYL_GK_FIELD_BOLTZMANN_AMBIPOLAR;
  field->electron_mass = ctx->me;
  field->electron_charge = ctx->qe;
  field->electron_temp = ctx->Te0;
}
#endif
