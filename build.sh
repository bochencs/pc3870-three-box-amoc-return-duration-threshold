#!/bin/sh
set -eu
c++ -std=c++17 -O3 -fno-fast-math -ffp-contract=off verify.cpp -o verify
./verify
