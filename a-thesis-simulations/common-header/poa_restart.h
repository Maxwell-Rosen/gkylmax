#ifndef GK_POA_RESTART_H
#define GK_POA_RESTART_H

#include <float.h>
#include <math.h>
#include <gkyl_gyrokinetic.h>

// Set the solver clock before restoring the checkpoint. Gkeyll's frame reader
// reloads f, configured fbar arrays, and boundary data but does not set tcurr.
static bool
poa_read_checkpoint(gkyl_gyrokinetic_app *app, int frame, double time, int frozen_field_frame)
{
  gkyl_gyrokinetic_app_apply_ic(app, time);
  struct gkyl_app_restart_status checkpoint = gkyl_gyrokinetic_app_read_from_frame(app, frame);
  if (checkpoint.io_status != GKYL_ARRAY_RIO_SUCCESS) {
    gkyl_gyrokinetic_app_cout(app, stderr, "Failed to restore frame %d (%s).\n",
      frame, gkyl_array_rio_status_msg(checkpoint.io_status));
    return false;
  }
  double time_tol = 64.0 * DBL_EPSILON * fmax(1.0, fabs(time));
  if (checkpoint.frame != frame || !(fabs(checkpoint.stime - time) <= time_tol)) {
    gkyl_gyrokinetic_app_cout(app, stderr,
      "Expected frame %d at %.16g s, found frame %d at %.16g s.\n",
      frame, time, checkpoint.frame, checkpoint.stime);
    return false;
  }

  // A field can be frozen at a later phase boundary. The native restart
  // reader uses field_0 for static fields, so restore the held potential.
  if (frozen_field_frame >= 0) {
    struct gkyl_app_restart_status field =
      gkyl_gyrokinetic_app_from_frame_field(app, frozen_field_frame);
    if (field.io_status != GKYL_ARRAY_RIO_SUCCESS || field.frame != frozen_field_frame) {
      gkyl_gyrokinetic_app_cout(app, stderr, "Failed to restore frozen field from frame %d.\n",
        frozen_field_frame);
      return false;
    }
  }
  return true;
}

// Enter with the original phase-start state and all phase operators installed.
// The first CFL evaluation fixes the static fdot components. A checkpoint read
// replaces the replayed f and fbar while retaining those components in the app.
static bool
poa_prime_static_multipliers(gkyl_gyrokinetic_app *app, double phase_duration,
  int restart_frame, double restart_time, int frozen_field_frame)
{
  struct gkyl_update_status step = gkyl_gyrokinetic_update(app, phase_duration);
  if (!step.success || !(step.dt_actual > 0.0)) {
    gkyl_gyrokinetic_app_cout(app, stderr,
      "Failed to reconstruct phase-start fdot multipliers for restart frame %d.\n", restart_frame);
    return false;
  }
  return poa_read_checkpoint(app, restart_frame, restart_time, frozen_field_frame);
}

#endif
