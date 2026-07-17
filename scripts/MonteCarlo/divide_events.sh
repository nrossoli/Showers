#!/bin/bash

SRC="/eos/experiment/sndlhc/MonteCarlo/FEDRA/nuecc/nuecc_muon_Euniform_RUN1/b000021"
DST="/eos/home-n/nrossoli/nuecc_muon_Euniform_RUN1/b000021"
RANGE=10  # puoi modificare il range

mkdir -p "$DST"

for file in "$SRC"/*.root; do
    # Estrai il numero centrale con una regex
    # es: b000021.0.0.9996.vtx.root => 9996
    num=$(echo "$file" | grep -oP '\.\d+\.\w+\.root$' | grep -oP '\d+')
    if [[ -z "$num" ]]; then
        # Prova regex alternativa se non trova subito il numero
        num=$(echo "$file" | grep -oP '\.\d+\.trk\.root$' | grep -oP '\d+')
    fi

    # Calcola la sottocartella
    low=$(( (num / RANGE) * RANGE ))
    high=$(( low + RANGE - 1 ))
    subdir="from_${low}_to_${high}"

    # Crea la sottocartella se non esiste
    mkdir -p "$DST/$subdir/b000021"

    # Crea il link simbolico
    ln -s "$file" "$DST/$subdir/b000021"
done

