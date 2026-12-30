#!/bin/bash
# Remake a file of the pythia8.316-1.0 production with its original seed.
#
#   remake.sh <file name without .hepmc3.tree.root> [number of events]
#   remake.sh pythia8.316-1.0_NC_noRad_ep_10x100_q2_10to100_run000 1000
#
# Writes into the current directory. Uses runBeamShapeHepMC from ../bin, or the
# one on the PATH, which must be of this release or later to write a ROOT tree.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
name=${1:?usage: remake.sh <file name without .hepmc3.tree.root> [number of events]}
row=$(grep "^$name," "$here/pythia8.316-1.0.csv") || { echo "$name is not in pythia8.316-1.0.csv" >&2; exit 1; }
IFS=, read -r _ steering lepton hadron seed _ <<< "$row"

exe=$here/../bin/runBeamShapeHepMC
[ -x "$exe" ] || exe=$(command -v runBeamShapeHepMC) || { echo "runBeamShapeHepMC not found: build it first" >&2; exit 1; }
cp "$here/../steerFiles/$steering" "$name.steer"
[ $# -lt 2 ] || sed -i "s/^Main:numberOfEvents.*/Main:numberOfEvents = $2/" "$name.steer"

gcc -shared -fPIC -o fixed_clock.so "$here/fixed_clock.c"
FIXED_CLOCK=$seed LD_PRELOAD=$PWD/fixed_clock.so \
  "$exe" "$name.steer" 1 "$hadron" "$lepton" -0.025 "$name.hist.root" "$name.hepmc3.tree.root"
