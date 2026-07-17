#!/bin/bash

SCRIPT_TO_RUN="SelectVertexLib.py"
DST="/eos/home-n/nrossoli/nuecc_muon_Euniform_RUN1/b000021"

# Range di interesse
LOW=0
HIGH=10000

# List to collect failed directories
failed_dirs=()

echo "🔁 Starting batch execution of '$SCRIPT_TO_RUN' in selected subfolders (from $LOW to $HIGH)..."

for folder in "$DST"/from_*_to_*/b000021; do
    # Estrai il numero di partenza dalla cartella (es: from_1400_to_1499 → 1400)
    folder_name=$(basename "$(dirname "$folder")")
    folder_start=$(echo "$folder_name" | grep -oP 'from_\K[0-9]+')

    # Salta se fuori dal range
    if (( folder_start < LOW || folder_start > HIGH )); then
        continue
    fi

    if [[ -d "$folder" && -f "$folder/$SCRIPT_TO_RUN" ]]; then
        echo "➡️  Running in: $folder"
        (cd "$folder" && python3 "$SCRIPT_TO_RUN")
        exit_code=$?
        if [[ $exit_code -ne 0 ]]; then
            echo "❌ Script failed in: $folder (exit code $exit_code)"
            failed_dirs+=("$folder")
        else
            echo "✅ Success in: $folder"
        fi
    else
        echo "⚠️  Skipping $folder (folder or script missing)"
        failed_dirs+=("$folder")
    fi
done

# Summary
echo ""
echo "🧾 Execution complete."
if [[ ${#failed_dirs[@]} -gt 0 ]]; then
    echo "❌ The script failed in the following directories:"
    for d in "${failed_dirs[@]}"; do
        echo "  - $d"
    done
else
    echo "🎉 All scripts executed successfully."
fi

