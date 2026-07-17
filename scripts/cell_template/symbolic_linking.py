################ script for symbolic linking ###########################

import os
from pathlib import Path

lab = "CERN"
RUN = 4
brick = 13


# Path sorgente e destinazione
src_base = Path(f"/eos/experiment/sndlhc/emulsionData/emureco_{lab}/RUN{RUN}/b{brick:06}/cells/")
dest_base = Path(f"/eos/home-n/nrossoli/bricks.28_11/RUN{RUN}/b{brick:06}/cells")
subdir = f"b{brick:06}"

# Itera su tutte le cartelle "cell_*"
for cell_folder in src_base.glob("cell_*"):
    src_subfolder = cell_folder / subdir
    dest_subfolder = dest_base / cell_folder.name / subdir

    # Salta se la sorgente non contiene la sottocartella b000021
    if not src_subfolder.is_dir():
        continue

    # Crea la directory di destinazione se non esiste
    dest_subfolder.mkdir(parents=True, exist_ok=True)

    # Itera su tutti i file .root nella cartella sorgente
    for file in src_subfolder.glob("*.root"):
        dest_file = dest_subfolder / file.name

        # Rimuove il link esistente (o file) se c'è
        if dest_file.exists() or dest_file.is_symlink():
            dest_file.unlink()

        # Crea il link simbolico
        os.symlink(file, dest_file)
        print(f"✔ Link creato: {dest_file} → {file}")

print("✅ Tutti i link simbolici sono stati creati.")

