// Lift the frame-zero kinetic distributions and stationary sources onto each
// psi surface, converting donor J*f to the target configuration/velocity Jacobians.
#define GK_POA_CDIM 2
#ifndef GK_POA_KINETIC_DONOR
#define GK_POA_KINETIC_DONOR GK_POA_ROOT "/1x-beams-kinetic/zzim-"
#endif
#ifndef GK_POA_RADIAL_EXPONENT
#define GK_POA_RADIAL_EXPONENT 1.5
#endif
#include "../common-header/kinetic_beams.h"

static void
radial_dependence(double t, const double *psi_z, double *out, void *context)
{
  const struct gk_mirror_ctx *ctx = context;
  out[0] = 1.0 - pow(fabs(psi_z[0]/ctx->psi_max), GK_POA_RADIAL_EXPONENT);
}

// Both the frame-zero distribution and stationary source use the same scale.
#define LIFTED_FILE(species, suffix) { \
  .type = GKYL_IC_IMPORT_AF, .conf_scale = radial_dependence, .conf_scale_ctx = ctx, \
  .file_name = GK_POA_KINETIC_DONOR species suffix, \
  .jacobtot_inv_file_name = GK_POA_KINETIC_DONOR "geo_int_jacobtot_inv.gkyl", \
  .jacobvel_file_name = GK_POA_KINETIC_DONOR species "_jacobvel.gkyl" \
}

static void
configure_case(struct gk_mirror_ctx *ctx, struct gkyl_gyrokinetic_species *ion,
  struct gkyl_gyrokinetic_species *elc, struct gkyl_gyrokinetic_field *field)
{
  ion->init_from_file = (struct gkyl_gyrokinetic_ic_import)LIFTED_FILE("ion", "_0.gkyl");
  elc->init_from_file = (struct gkyl_gyrokinetic_ic_import)LIFTED_FILE("elc", "_0.gkyl");
  ion->source.source_id = elc->source.source_id = GKYL_SOURCE_FROMFILE;
  ion->source.source_import[0] = (struct gkyl_gyrokinetic_ic_import)LIFTED_FILE("ion", "_source_0.gkyl");
  elc->source.source_import[0] = (struct gkyl_gyrokinetic_ic_import)LIFTED_FILE("elc", "_source_0.gkyl");

  // Ground the outer wall for each axial slice of the 2x polarization solve.
  *field = (struct gkyl_gyrokinetic_field) {
    .polarization_bmag = ctx->B_p, .time_rate_diagnostics = true,
    .poisson_bcs = {
      { .dir = 0, .edge = GKYL_LOWER_EDGE, .type = GKYL_BC_GK_FIELD_NEUMANN, .value = {0.0} },
      { .dir = 0, .edge = GKYL_UPPER_EDGE, .type = GKYL_BC_GK_FIELD_DIRICHLET, .value = {0.0} },
    },
  };
}
