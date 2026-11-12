#!/bin/sh
# Build Quercus.  Runs inside the copied treebuild/ directory; output goes to bin/.
set -e
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
cd "$DIR"
mkdir -p bin

CXX=${CXX:-g++}
BASE="-O3 -std=c++17 -fno-math-errno -funroll-loops -fopenmp -o bin/quercus src/quercus.cpp -lm"

try() {
  echo "trying: $CXX $1 $BASE" >&2
  # shellcheck disable=SC2086
  $CXX $1 $BASE 2>bin/build.log && ./bin/quercus >/dev/null 2>&1
  st=$?
  # exit status 1 == usage message, meaning the binary runs on this machine
  [ $st -eq 1 ]
}

if try "-march=native"; then
  echo "built with -march=native" >&2
elif try "-march=x86-64-v3"; then
  echo "built with -march=x86-64-v3" >&2
elif try "-msse4.2 -mpopcnt"; then
  echo "built with -msse4.2" >&2
elif try ""; then
  echo "built plain" >&2
else
  echo "build failed; see bin/build.log" >&2
  cat bin/build.log >&2
  exit 1
fi
chmod +x bin/quercus
echo "quercus built ok" >&2
