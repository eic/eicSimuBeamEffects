This directory conains methods for implementing various beam effects which 
will be present at the EIC (crossing angle, divergence, crabbing kicks, etc) 
in Pythia8 using the native BeamShape functionality. 

eicBeamShape.h/cxx: Definition and implementation of beam effects

PythiaBeamShape.cxx: Code to run Pythia8 with beam effects implemented and generate various diagnostic plots in ROOT. Contains several kinematic cuts appropriate for jet / SIDIS type analyses.

PythiaBeamShapeHepMC.cxx: Code to run Pythia8 with beam effects and pass output as HepMC file. Only basic QA plots are produced and no cuts are introduced.

steerFiles/: Directory containing steering files for the beam energy combinations and configurations (high divergence or high acceptance) listed in the CDR. NC DIS events are simulated with Q2 > 10 GeV^2


To run PythiaBeamShape(HepMC).cxx:

Enter eic-shell environment

cmake -S . -B build
cmake --build build

bin/runBeamShape(HepMC) steerFile configFlag hadEnergy lepEnergy x-Angle out.hist.root (out.hepmc3.tree.root)

runBeamShapeHepMC writes a ROOT tree if the name of the HepMC file ends in .root, and HepMC3 text otherwise.

Note: x-Angle (crossing angle) needs to be input in radians, ie 0.025 for a 25 milliradian crossing angle. configFlag = 1 is for hiDiv, configFlag = 2 is for hiAcc, and configFlag = 3 is for when running eA energies (18x110, 10x110, 5x110, and 5x41).

Note: At IP6, we have instituted a right-handed coordinate system with the x-direction pointing to the ring center, the y-direction pointing to the sky, and the z-direction pointing in the direction of the hadron beam. As the beams enter IP6 from ring inside, the hadron beam points to the negative x positive y direction. So for IP6, one must input the crossing angle with a negative sign: x-Angle = -0.025.

## Production samples: pythia8.316-1.0

Release `pythia8.316-1.0` documents the neutral-current DIS samples registered in Rucio under

    epic:/EVGEN/DIS/pythia8.316-1.0/NC/noRad/ep/<lepton>x<hadron>/q2_<min>to<max>/

They were generated with Pythia 8.316 from April to July 2026: 34 combinations of beam energy and Q2 range, 5 runs each (run000 to run004). The release was tagged afterwards. Its code and steering files give the registered events of all runs, including those made before v1.0 and v1.1 were tagged.

In December 2026 more runs were added to 13 of the samples:

| Beam energies | Q2 (GeV2) | Added runs | Events per run | Events per sample, before and now |
|---|---|---|---|---|
| 5x100, 5x130, 9x130, 9x275, 10x100, 10x275, 18x275 | above 1000 | run005 to run009 | 200,000 | 1M, 2M |
| 9x130, 9x275 | 1 to 10 | run005 to run049 | 1,000,000 | 5M, 50M |
| 9x130, 9x275 | 10 to 100 | run005 to run024 | 1,000,000 | 5M, 25M |
| 9x130, 9x275 | 100 to 1000 | run005 to run014 | 1,000,000 | 5M, 15M |

### How they were made

In `eic-shell`, with the steering file of the sample. All samples use the high divergence setting (configFlag 1) and the IP6 crossing angle (-0.025):

    cmake -S . -B build
    cmake --build build
    bin/runBeamShapeHepMC steerFiles/dis_eicBeam_hiDiv_10x100_10to100 1 100 10 -0.025 out.hist.root out.hepmc3.tree.root

At the time, the program wrote HepMC3 text only, and the text was converted to a ROOT tree in a second step. That command was not recorded. [hepmc3ascii2root](https://github.com/eic/hepmc3ascii2root) (commit bba0b3c) gives a file of the same size as the registered one to within 215 bytes (checked for one complete file). Writing the tree directly gives the same events: only the order in which a vertex lists its particles is different.

There is no other step. The beam effects (crossing angle, divergence, momentum spread, vertex) come from `eicBeamShape`, so the afterburner must not be applied to these files. No radiative corrections are included.

Pythia skips an event that it cannot complete, so a file can hold slightly fewer events than `Main:numberOfEvents`.

### Seeds

The steering files have `Random:seed = 0`. For run000 to run004 it was left at that: Pythia takes the seed from the clock, so the seed is the start time of the run in seconds since 1970. The seeds were not recorded at the time. They were recovered from the time stamps in the registered files, by looking for the start time that gives the first event of the file.

For the added runs the seed was set for each file: 8316, two digits for the sample, three for the run (831601005 to 831613014). The seeds from the clock are all above 900000000, the highest value that `Random:seed` accepts, so they cannot be repeated.

[production/pythia8.316-1.0.csv](production/pythia8.316-1.0.csv) lists for every registered file the steering file, configFlag, beam energies, crossing angle, seed, number of events, size, adler32 checksum, and the ROOT version that wrote it.

The files with ROOT 6.38.00 (24 April to 10 July) were written in `eic_xl` 26.03 or 26.04, which cannot be told apart; 26.05 and 26.06 have the same ROOT version but write larger files. The files with ROOT 6.38.04 were written in `eic_xl` 26.07: run000 to run004 of the samples with Q2 above 1000 (20 July) and all added runs (30 December, `eic_xl:26.07.0-stable`). The container does not change the events.

To make a file again with its original seed:

    production/remake.sh pythia8.316-1.0_NC_noRad_ep_10x100_q2_10to100_run000

A number of events can be given as second argument. The events are the same as the registered ones: the first 2,000 events of each of the 170 files of run000 to run004 were remade this way and compared number by number, and four files were compared in full. Two files of the added runs were also remade and compared in full. The checksum is different, because of the order at the vertices and the time stamps in the ROOT file.

### More runs of the same samples

New runs belong to the same version if the code and the steering files are those of the release.

1. Add a row to [production/pythia8.316-1.0.csv](production/pythia8.316-1.0.csv) with the next free run number and a seed (1 to 900000000) that is not in the table yet.
2. Make the file with `production/remake.sh <file name>`. It takes the seed from the row.
3. Fill in the number of events, size, checksum and ROOT version.

The runs from run005 on were added in this way. The code and the steering files did not change.

### For the next version

1. Set `Random:seed` to a different number for each run (1 to 900000000). With `Random:seed = 0`, two runs that start in the same second give the same events.
2. Add a table `production/<version>.csv` with the same columns, where `<version>` is the release name at the start of the file names. `remake.sh` then works for the new files as well.
