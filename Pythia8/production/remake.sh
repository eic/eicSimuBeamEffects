#!/bin/bash
# Make a file of a production again with its original seed.
#
#   remake.sh <file name without .hepmc3.tree.root> [number of events]
#   remake.sh pythia8.316-1.0_NC_noRad_ep_10x100_q2_10to100_run000 1000
#
# The settings come from <version>.csv next to this script, where <version> is
# the file name up to the first underscore. A new production only needs its own
# table with the same columns. Check out the release of that version first.
#
# Writes into the current directory. Uses runBeamShapeHepMC from ../bin, or the
# one on the PATH, which must be of release pythia8.316-1.0 or later to write a
# ROOT tree.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
name=${1:?usage: remake.sh <file name without .hepmc3.tree.root> [number of events]}
table=$here/${name%%_*}.csv
[ -f "$table" ] || { echo "no table for this version: $table" >&2; exit 1; }
row=$(grep "^$name," "$table") || { echo "$name is not in $table" >&2; exit 1; }
IFS=, read -r _ steering config lepton hadron angle seed _ <<< "$row"

exe=$here/../bin/runBeamShapeHepMC
[ -x "$exe" ] || exe=$(command -v runBeamShapeHepMC) || { echo "runBeamShapeHepMC not found: build it first" >&2; exit 1; }
cp "$here/../steerFiles/$steering" "$name.steer"
[ $# -lt 2 ] || sed -i "s/^Main:numberOfEvents.*/Main:numberOfEvents = $2/" "$name.steer"

run=("$exe" "$name.steer" "$config" "$hadron" "$lepton" "$angle" "$name.hist.root" "$name.hepmc3.tree.root")
if [ "$seed" -le 900000000 ]; then
  sed -i "s/^Random:seed.*/Random:seed = $seed/" "$name.steer"
  "${run[@]}"
else
  # Above Pythia's limit for Random:seed: the seed was taken from the clock
  gcc -shared -fPIC -o fixed_clock.so "$here/fixed_clock.c"
  FIXED_CLOCK=$seed LD_PRELOAD=$PWD/fixed_clock.so "${run[@]}"
fi
