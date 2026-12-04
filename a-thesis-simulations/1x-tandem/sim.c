// Shifted R-15 mirrors, with beam injection between the inner and outer throats.
#ifndef GK_POA_BEAM_NZ
#define GK_POA_BEAM_NZ 1000
#endif
#ifndef GK_POA_BEAM_SOURCE_AMPLITUDE
#define GK_POA_BEAM_SOURCE_AMPLITUDE 191.497144191
#endif
#ifndef GK_POA_BEAM_ENERGY_EV
#define GK_POA_BEAM_ENERGY_EV 25117.145902
#endif
#ifndef GK_POA_BEAM_PSI_FILE
#define GK_POA_BEAM_PSI_FILE GK_POA_EFIT_DIR "/tandem_R15.geqdsk_psi.gkyl"
#endif
#ifndef GK_POA_TANDEM_LENGTH_CENTER
#define GK_POA_TANDEM_LENGTH_CENTER 4.04
#endif
#ifndef GK_POA_TANDEM_LENGTH_PLUG
#define GK_POA_TANDEM_LENGTH_PLUG 1.96
#endif
#ifndef GK_POA_TANDEM_MCB_INNER
#define GK_POA_TANDEM_MCB_INNER 4.40472649800896
#endif
#ifndef GK_POA_TANDEM_MCB_OUTER
#define GK_POA_TANDEM_MCB_OUTER 4.43361109329362
#endif
#ifndef GK_POA_TANDEM_GAMMA_INNER
#define GK_POA_TANDEM_GAMMA_INNER 0.179764052557285
#endif
#ifndef GK_POA_TANDEM_GAMMA_OUTER
#define GK_POA_TANDEM_GAMMA_OUTER 0.180659867097517
#endif
#ifndef GK_POA_TANDEM_PLUG_RADIUS
#define GK_POA_TANDEM_PLUG_RADIUS 0.10
#endif
#ifndef GK_POA_TANDEM_Z_MAX
#define GK_POA_TANDEM_Z_MAX 5.5
#endif
#define GK_POA_GEOMETRY_SETUP tandem_geometry
#include "../common-header/boltzmann_beams.h"

static void
tandem_geometry(struct gk_mirror_ctx *ctx)
{
  ctx->L_center = GK_POA_TANDEM_LENGTH_CENTER;
  ctx->L_plugs = GK_POA_TANDEM_LENGTH_PLUG;
  ctx->mcB_inner = GK_POA_TANDEM_MCB_INNER;
  ctx->mcB_outer = GK_POA_TANDEM_MCB_OUTER;
  ctx->gamma_inner = GK_POA_TANDEM_GAMMA_INNER;
  ctx->gamma_outer = GK_POA_TANDEM_GAMMA_OUTER;
  ctx->Z_min = -GK_POA_TANDEM_Z_MAX;
  ctx->Z_max = GK_POA_TANDEM_Z_MAX;

  // Evaluate the source on the R-15 reference surface at the plug midplane.
  double z_plug = 0.5*(ctx->L_center + ctx->L_plugs);
  ctx->psi_eval = psi_RZ_tandem(GK_POA_TANDEM_PLUG_RADIUS, z_plug, ctx);
  ctx->RatZeq0 = R_psiZ_tandem(ctx->psi_eval, 0.0, ctx);
  double br, bz;
  Bfield_psiZ_tandem(ctx->psi_eval, z_plug, ctx, &br, &bz, &ctx->Bmag_midp);
  ctx->z_min = z_psiZ_tandem(ctx->psi_eval, ctx->Z_min, ctx);
  ctx->z_max = z_psiZ_tandem(ctx->psi_eval, ctx->Z_max, ctx);
}
