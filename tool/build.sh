#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
${CXX:-g++} -O3 -s -static-libstdc++ -static-libgcc -std=c++17 -fopenmp features.cpp -o features
${CXX:-g++} -O3 -s -static-libstdc++ -static-libgcc -std=c++17 -fopenmp -fPIC -shared cluster.cpp -o cluster.so
