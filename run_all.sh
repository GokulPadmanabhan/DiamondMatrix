#!/bin/sh
# Runs every check with exactly the ranges reported in the paper.
# Total time: about 2 hours on a 2-core machine (most of it in w2_check.py and the two certification scripts).
set -e
python3 diamond.py
python3 det_check.py 100 120 161
python3 perron_table.py
gcc -O3 -march=native -fopenmp exhaustive_orders.c -o exhaustive_orders && ./exhaustive_orders
python3 continuum.py
python3 kernel_det_check.py
python3 blocks_check.py
python3 identity_check.py
python3 appendix_b_check.py 300
python3 h2_check.py 2 300
python3 w1_check.py
python3 w2_check.py $(seq 4 2 200)
python3 eta_check.py
python3 margin_check.py
python3 tyaglov_minor.py
python3 powers_tn.py
python3 conjE_check.py 1500 2500
python3 certify.py 2 300
python3 certificate_check.py 2 300
