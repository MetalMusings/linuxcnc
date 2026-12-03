#!/bin/sh
# Builds and runs the userspace tests of the scurve planner.
# Usage: src/emc/scurve/test/run-tests.sh [-v]
set -e
T=$(cd "$(dirname "$0")" && pwd)
SRC=$T/../../..
TOP=$SRC/..
O=$(mktemp -d)
trap 'rm -rf "$O"' EXIT
gcc -O2 -Wall -Wextra -o "$O/test_prof" "$T/test_prof.c" "$T/../sc_prof.c" -lm
gcc -O2 -DULAPI -I"$TOP/include" -I"$SRC" -c "$SRC/libposemath/_posemath.c" -o "$O/_posemath.o"
gcc -O2 -Wall -I"$TOP/include" -I"$SRC" -o "$O/test_plan" "$T/test_plan.c" \
    "$T/../sc_plan.c" "$T/../sc_geom.c" "$T/../sc_prof.c" "$O/_posemath.o" -lm
gcc -O2 -Wall -I"$TOP/include" -I"$SRC" -o "$O/test_regress" "$T/test_regress.c" \
    "$T/../sc_plan.c" "$T/../sc_geom.c" "$T/../sc_prof.c" "$O/_posemath.o" -lm
gcc -O2 -Wall -I"$TOP/include" -I"$SRC" -o "$O/test_geom" "$T/test_geom.c" \
    "$T/../sc_geom.c" "$O/_posemath.o" -lm
"$O/test_prof"
"$O/test_geom"
"$O/test_plan" "$@"
"$O/test_regress" "$@"
