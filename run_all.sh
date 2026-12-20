#!/bin/sh
# Runs every check with the ranges reported in the paper (total time: about 1 hour on 2 cores).
set -e
python3 diamond.py
python3 det_check.py 100
python3 blocks_check.py
python3 identity_check.py
python3 appendix_b_check.py 160
python3 w1_check.py
python3 tyaglov_minor.py
python3 w2_check.py 8 12 16 24 32 48 64 80
python3 continuum.py
python3 kernel_det_check.py
python3 conjE_check.py 300
python3 certify.py 2 300
python3 certificate_check.py 2 300
