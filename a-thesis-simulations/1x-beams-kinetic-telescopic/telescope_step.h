#pragma once

// Local adapter to Gkeyll's explicit SSP-RK3 stepper (revision 3e32cda94).
// Cross-LBO stores direct pointers to the full partner species at app creation.
// Use the same species objects throughout; changing the iteration range below
// skips the dormant species' source, RHS, RK combinations, filter and BC kernels.
#include <gkyl_gyrokinetic_priv.h>

static void
telescope_cache_partner(gkyl_gyrokinetic_app *app, const char *active_name)
{
  if (app->num_species != 2 || app->num_neut_species ||
      app->post_positivity_quasineut || !gk_find_species(app, active_name) ||
      app->update_func != gyrokinetic_update_ssp_rk3)
    gkyl_exit("Species bursts require two kinetic species and explicit RK3");
  for (int i=0; i<2; ++i) {
    struct gk_species *s = &app->species[i];
    if (s->info.collisions.collision_id != GKYL_LBO_COLLISIONS ||
        s->info.collisions.num_cross_collisions != 1 ||
        s->lbo.collide_with[0] != &app->species[1-i] ||
        s->info.react.num_react || s->info.react_neut.num_react ||
        s->info.radiation.radiation_id || s->info.scaling.type ||
        s->info.source.num_adapt_sources || s->info.source.evolve ||
        s->positivity.type != GKYL_GK_POSITIVITY_NONE)
      gkyl_exit("Unsupported cross-species coupling in held burst");
    if (strcmp(s->info.name, active_name) != 0)
      gk_species_lbo_moms(app, s, &s->lbo, s->f);
  }
}

static void
telescope_begin(gkyl_gyrokinetic_app *app, const char *active_name)
{
  if (app->field->update_field)
    gkyl_exit("Expected a held field at burst entry");
  telescope_cache_partner(app, active_name);
}

static void
telescope_live_begin(gkyl_gyrokinetic_app *app, const char *active_name)
{
  if (!app->field->update_field)
    gkyl_exit("Expected a dynamic field at live burst entry");
  telescope_cache_partner(app, active_name);
}

// The RK integrator iterates over one active species. For each field solve
// reconstruct the original two-species array and replace only the active f
// and boundary moments with this RK stage's arguments. The field's stored
// polarization weights and species indices retain the original ordering.
static void
telescope_live_field(gkyl_gyrokinetic_app *app, double tm, const struct gkyl_array *fin[],
  struct gkyl_array **bflux[])
{
  struct timespec tic = gkyl_wall_clock();
  struct gk_species *active = app->species, *other = active->lbo.collide_with[0];
  // Both pointers are into the same two-element app->species allocation.
  struct gk_species *both = active < other ? active : other;
  int i = active-both;
  const struct gkyl_array *dist[2] = {both[0].f, both[1].f};
  struct gkyl_array **flux[2] = {both[0].bflux.f, both[1].bflux.f};
  dist[i] = fin[0];
  flux[i] = bflux[0];
  app->species = both;
  app->num_species = 2;
  gk_field_accumulate_rho_c(app, app->field, dist, flux);
  gk_field_rhs(app, app->field);
  app->stat.field_tm += gkyl_time_diff_now_sec(tic);
  app->species = active;
  app->num_species = 1;
}

static struct gkyl_update_status
telescope_live_update(gkyl_gyrokinetic_app *app, const char *active_name, double dt)
{
  struct gk_species *both = app->species, *active = gk_find_species(app, active_name);
  if (app->num_species != 2 || !active || !app->field->update_field)
    gkyl_exit("Expected a live two-species polarization field");

  void (*joint_field)(gkyl_gyrokinetic_app *, double, const struct gkyl_array *[],
    struct gkyl_array **[]) = app->calc_field_func;
  app->species = active;
  app->num_species = 1;
  app->calc_field_func = telescope_live_field;
  // Keep the ordinary omega_H estimator on the active species at every stage.
  struct gkyl_update_status status = gkyl_gyrokinetic_update(app, dt);
  app->calc_field_func = joint_field;
  app->num_species = 2;
  app->species = both;
  return status;
}

static struct gkyl_update_status
telescope_update(gkyl_gyrokinetic_app *app, const char *active_name, double dt)
{
  struct gk_species *both = app->species;
  struct gk_species *active = gk_find_species(app, active_name);
  if (app->num_species != 2 || !active || app->field->update_field)
    gkyl_exit("Attempt to use a held-field CFL outside an active-species burst");

  double joint_omegaH_gf = app->omegaH_gf;
  app->species = active;
  app->num_species = 1;
  // The polarization field solve is disabled throughout this update. With
  // zero coupling the native omega_H estimator returns DBL_MAX. The usual
  // active-species transport, collision and filter CFL and MPI min still run.
  app->omegaH_gf = 0.;
  struct gkyl_update_status status = gkyl_gyrokinetic_update(app, dt);
  app->omegaH_gf = joint_omegaH_gf;
  app->num_species = 2;
  app->species = both;
  return status;
}

static double
telescope_refresh(gkyl_gyrokinetic_app *app, double tm)
{
  if (!app->field->update_field || app->num_species != 2 ||
      app->cdim != 1 || app->basis.poly_order != 1)
    gkyl_exit("Field refresh requires both species and the dynamic 1x P1 field");
  struct gkyl_array *phi = app->field->phi_smooth;
  struct gkyl_array *before = gkyl_array_new(GKYL_DOUBLE, phi->ncomp, phi->size);
  struct gkyl_array *after = gkyl_array_new(GKYL_DOUBLE, phi->ncomp, phi->size);
  gkyl_array_copy(before, phi);
  struct gkyl_array *dist[2] = {app->species[0].f, app->species[1].f};
  struct gkyl_array **flux[2] = {app->species[0].bflux.f, app->species[1].bflux.f};
  app->tcurr = tm;
  gyrokinetic_calc_field_and_apply_bc(app, tm, dist, flux, NULL);
  gkyl_array_copy(after, phi);
  struct gkyl_range_iter iter;
  gkyl_range_iter_init(&iter, &app->local);
  double local_jump = 0.;
  while (gkyl_range_iter_next(&iter)) {
    long k = gkyl_range_idx(&app->local, iter.idx);
    const double *old = gkyl_array_cfetch(before, k);
    const double *now = gkyl_array_cfetch(after, k);
    // A P1 potential attains the maximum absolute change at a cell endpoint.
    for (int side=-1; side<=1; side+=2) {
      double x = side;
      double jump = fabs(app->basis.eval_expand(&x, now) - app->basis.eval_expand(&x, old));
      local_jump = isfinite(jump) ? fmax(local_jump, jump) : INFINITY;
    }
  }
  gkyl_array_release(before);
  gkyl_array_release(after);
  double global_jump;
  if (gkyl_comm_allreduce_host(app->comm, GKYL_DOUBLE, GKYL_MAX, 1, &local_jump, &global_jump))
    gkyl_exit("Could not reduce the joint field correction");
  return global_jump;
}

static void
telescope_sample_wall(gkyl_gyrokinetic_app *app)
{
  // The dormant species' native RK-averaged flux belongs to its previous
  // update. At a synchronized output recompute both instantaneous outward
  // fluxes with the same potential and the freshly applied sheath BCs.
  if (!app->field->update_field || app->num_species != 2)
    gkyl_exit("Wall-flux measurement requires a synchronized field");
  for (int i=0; i<2; ++i) {
    struct gk_species *s = &app->species[i];
    s->gyroaverage(app, s, app->field->phi_smooth, s->gyro_phi);
    struct gkyl_array *flux_cfl = mkarr(app->use_gpu, 1, s->cflrate->size);
    gkyl_gk_collisionless_flux_surf(s->collisionless.surf_flux_op,
      &app->local, &s->local, &app->local_ext, &s->local_ext, s->gyro_phi,
      s->f, s->collisionless.flux_surf, flux_cfl);
    gkyl_array_release(flux_cfl);
    gk_species_bflux_rhs(app, &s->bflux, s->f, s->f1);
    gk_species_bflux_calc_moms(app, &s->bflux, s->f1, s->bflux.f);
  }
}
