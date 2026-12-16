#!/bin/sh
# Reproduces the outputs in out/.  Needs python3 with numpy and numba, and a C compiler.  From this directory:
#   sh run.sh          (several hours on 6 cores for the two scans to 10^6)
set -e
mkdir -p bin out
cc -O2 -o bin/strong_scan first-session/strong_scan.c -lm
seq 0 9 | xargs -P 6 -I{} sh -c 'python3 scan.py 2 1000000 10 {} 1 256 > out/scan_1m_{}.txt'
seq 0 9 | xargs -P 6 -I{} sh -c './bin/strong_scan 2 1000000 10 {} > out/cscan_1m_{}.txt'
# the two parts of the first session's run that were handed over, again, to be compared byte for byte
./bin/strong_scan 2 200000 10 0 > out/cscan_200k_0.txt; cmp out/cscan_200k_0.txt first-session/scan_200k_0.txt
./bin/strong_scan 2 200000 10 1 > out/cscan_200k_1.txt; cmp out/cscan_200k_1.txt first-session/scan_200k_1.txt
python3 scan.py 2 4000 1 0 30 > out/scan_4000_factor30.txt
python3 scan.py 2 4000 1 0 > out/scan_4000.txt
python3 exact.py 300 > out/exact_300.txt
python3 structure.py 3000000 1500 > out/structure.txt
python3 direct.py list > out/direct.txt
python3 direct.py test 2500 > out/direct_test.txt
python3 direct.py verify 1500 3000000 > out/direct_verify.txt
python3 records.py out/scan_1m_ 10 1000000 30 > out/records.txt
python3 mk_numbers.py out/scan_1m_ 10 out/structure.txt out/direct.txt out/direct_test.txt out/direct_verify.txt out/records.txt ../paper/numbers.tex out/cscan_1m_ > out/numbers.txt
