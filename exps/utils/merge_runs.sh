#!/bin/sh

set -e

dirs=("$@")

for i in "${!dirs[@]}"
do
    d=${dirs[i]}
    echo "Processing $d..."
    new_sample=$(basename $(ls $d/*-haps.fa) | cut -f1 -d"-")

    if (( i == 0 ))
    then
        paste -d, <(echo 'sample') <(head -n 1 $d/support.csv) > merged_support.csv
        paste -d, <(echo 'sample') <(head -n 1 $d/nm.csv) > merged_nm.csv
    fi
    tail -n +2 $d/support.csv | awk -v value=${new_sample} 'BEGIN { FS = OFS = "," } { print value,$0 }' >> merged_support.csv
    tail -n +2 $d/nm.csv | awk -v value=${new_sample} 'BEGIN { FS = OFS = "," } { print value,$0 }' >> merged_nm.csv
done

echo "New CSV written to merged_support.csv and merged_nm.csv"
