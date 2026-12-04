It would be good to also re-think the electron velocity grid in the kinetic electron simulation for this reason. Perhaps using a 0.2 second OAP for that simulation too. Change electron time dilation during OAP to 0.0048. vp[1] = mu_max_elc * (cmu < 0.2 ? 0.04 * cmu : cmu * cmu * cmu);. Use the same electron and ion non-uniform velocity. Check the time step scale separation and time dilation is appropriate between ions and electrons. Must verify the timesteps in the OAP

Uneccisary extra: try a simulation with a 2x longer OAP for boltzmann electrons. Compare 2x longer OAP to other ones
Uneccisary extra:Similarly, try a simulation with 2x longer FDP for boltzmann electrons.

I can re-do the orbit-averaging calculation with a better mesh for the source