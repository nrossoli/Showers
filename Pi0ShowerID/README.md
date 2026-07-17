Again sorry the workflow isn't optimized at all because it was all ongoing work and could definitely be more elegant. Let me know if there are any errors, you will likely have to change some of the filepaths. 

Good luck! 

-----

1. extract_emulsionMC_HTCondor.py:

Is called by Pi0_injector_identification.py script.

Requires --inputfile argument, e.g.: "/eos/experiment/sndlhc/users/dancc/NUSIM/nue_inBrick21/98/sndLHC.Genie-TGeant4.root"
100 directories available -> 10k events

Saves all particles originating from nue interaction that doesn't belong to the primary electron shower as csv file.

-----

2. Pi0_injector_identification.py

Calls extract_emulsionMC_HTCondor.py and creates the csv file for that directory.   
Requires --inputfile argument, e.g.: /eos/experiment/sndlhc/users/dancc/NUSIM/nue_inBrick21/98/sndLHC.Genie-TGeant4.root

Isolates the primary Pi0 (largest pz for that event) and saves the shower from this Pi0.
Gets the barycenter(mean X/Y position) per film and applies a linear fit.
Creates a csv file with global (eventwise) parameters e.g. hitcount, Pi0 energy, Nue energy, fit parameters, starting position, ...
Can also isolate individual gamma showers, not implemented at the moment though.

-----

3. Pi0_shower_identification.py

Requires the global dataset csv created in the previous step as the --inputfile.
Creates a FEDRA track with the slope and starting position obtained from the MC fit to have a pseudo injector. 
Reads a reconstructed data file and applies the Showering function with the pseudo injector.
Saves all tracks that pass the Showering function. 

