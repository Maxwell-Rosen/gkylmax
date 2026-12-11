It would be good to also re-think the electron velocity grid in the kinetic electron simulation for this reason. Perhaps using a 0.2 second OAP for that simulation too. Change electron time dilation during OAP to 0.0048. vp[1] = mu_max_elc * (cmu < 0.2 ? 0.04 * cmu : cmu * cmu * cmu);. Use the same electron and ion non-uniform velocity. Check the time step scale separation and time dilation is appropriate between ions and electrons. Must verify the timesteps in the OAP

Uneccisary extra: try a simulation with a 2x longer OAP for boltzmann electrons. Compare 2x longer OAP to other ones
Uneccisary extra:Similarly, try a simulation with 2x longer FDP for boltzmann electrons.

I can re-do the orbit-averaging calculation with a better mesh for the source


You are submitting all these jobs to perlmutter. Please review every submission before you perform it. You must first build each simulation using make. Submissions can be submitted by performing the command sbatch jobscript-gkyl-perlmutter. Please ensure the appropriate modules are loaded by doing loadgkyl, a command from .bashrc. Ensure that the approximate simulation time is appropriate for the submission, that they are given clear names, and that the sim.c matches the intent of the simulation.
Some of these simulations are continuations from another, and restart from the associated ones. For instance 1x-beams-fdp-continuation-extra restarts from another simulation, so it should depend on the completion of the other one. Some of them need several restarts, which is why I have the submit-restarts-perlmutter command. For some of them, I've put the appropriate ammout of restarts needed after a hyphen. The ones fdp-continuation are loading distribution functions and files from other simulations. I have submitted a few jobs already, so submit the others.

Here are the simulations needed to be submitted
1x-beams-10x-beam
1x-beams-alpha-scan
1x-beams-anneal
1x-beams-cycle-study -- 100 cycles needs 5 total jobs
1x-beams-extra-dilated
1x-beams-extra-dilated-fdp-continuation
1x-beams-fdp-continuation
1x-beams-fdp-continuation-extra  -- needs 2 total jobs
1x-beams-no-potential
1x-beams-no-tdil
1x-beams-oavg
1x-beams-positivity
1x-beams-R3-studies
1x-beams-resolution-scan
1x-beams-R-scan -- make sure the sources are coppied correctly from their optimized versions
1x-beams-without-nuie
1x-maxw
1x-maxw-fdp-continuation
1x-maxw-R-scan -- make sure the sources are coppied correctly from their optimized versions
1x-tandem
2x-boltz