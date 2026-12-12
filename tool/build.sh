#!/usr/bin/env bash
set -euo pipefail
HERE="$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)"
g++ -O3 -std=c++17 -march=native -fopenmp "$HERE/features.cpp" -o "$HERE/features"
g++ -O3 -std=c++17 -march=native -fopenmp -fPIC -shared "$HERE/core.cpp" -o "$HERE/core.so"
