#!/usr/bin/env bash
set -e
gcc -O3 -march=native -Wall -Wextra xp_kvrouter_d128.c -o /tmp/xp_kvrouter_d128 -lm
exec /tmp/xp_kvrouter_d128
