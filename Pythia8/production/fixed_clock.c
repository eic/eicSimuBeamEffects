/* Replaces time(), so that a program that takes its random seed from the clock
 * (Random:seed = 0 in the steering files) starts from the seed in $FIXED_CLOCK.
 *
 *   gcc -shared -fPIC -o fixed_clock.so fixed_clock.c
 *   FIXED_CLOCK=1777163192 LD_PRELOAD=$PWD/fixed_clock.so runBeamShapeHepMC ...
 *
 * Pythia accepts at most Random:seed = 900000000, so a clock seed cannot be
 * written in the steering file.
 */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

time_t time(time_t *t) {
  const char *s = getenv("FIXED_CLOCK");
  if (!s) {
    fputs("fixed_clock: FIXED_CLOCK is not set\n", stderr);
    abort();
  }
  time_t v = atol(s);
  if (t) *t = v;
  return v;
}
