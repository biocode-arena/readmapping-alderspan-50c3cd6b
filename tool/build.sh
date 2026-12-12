#!/bin/sh
set -eu
cd -- "$(dirname -- "$0")"
"${CXX:-g++}" -std=c++20 -O3 -DNDEBUG -march=native -pthread -Wall -Wextra \
    core.cpp align.cpp short.cpp long.cpp main.cpp -ldl -o alder-map
