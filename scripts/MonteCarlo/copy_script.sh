#!/bin/bash

# File da copiare (modifica con il tuo file)
FILE_TO_COPY="/eos/home-n/nrossoli/nuecc_muon_Euniform_RUN1/ShowerLibScripts/shower_reconstruction_lib.py"

# Cartella base dove hai creato le sottocartelle
DST="/eos/home-n/nrossoli/nuecc_muon_Euniform_RUN1/b000021"

# Controlla che il file esista
if [[ ! -f "$FILE_TO_COPY" ]]; then
    echo "File da copiare non trovato: $FILE_TO_COPY"
    exit 1
fi

# Cicla su tutte le sottocartelle da te create
for dir in "$DST"/from_*_to_*/b000021; do
    if [[ -d "$dir" ]]; then
        cp "$FILE_TO_COPY" "$dir/"
        echo "Copiato in: $dir"
    fi
done

