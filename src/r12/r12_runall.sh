#!/bin/bash
cd "$(dirname "$0")"
for part in R O M; do rm -f r12_const_$part.log; python3 r12_const.py $part > r12_const_$part.out 2>&1; done
