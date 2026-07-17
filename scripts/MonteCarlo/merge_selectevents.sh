#!/bin/bash

# === CONFIGURATION ===
DST="/eos/home-n/nrossoli/nuecc_muon_Euniform_RUN1"
OUTDIR="$DST/ShowerAnalysisLib"  # Must exist already
INPUT_NAME="ShowerRecLib/showers.fullyreco.root"
OUTPUT_NAME="showers.fullyreco.root"
#INPUT_NAME="ShowerRec/b21.Tracks.NoPure.root"
#OUTPUT_NAME="b21.Tracks.NoPure.all.root"
LOW=0
HIGH=10000
# ======================

output_file="$OUTDIR/$OUTPUT_NAME"
input_files=()

echo "🔍 Scanning folders from $LOW to $HIGH..."
echo "📁 Base path: $DST"
echo "📄 Looking for files named: $INPUT_NAME"
echo ""

for folder in "$DST"/b000021/from_*_to_*/b000021; do
    folder_name=$(basename "$(dirname "$folder")")  # extracts "from_2800_to_2809"
    folder_start=$(echo "$folder_name" | grep -oP 'from_\K[0-9]+')

    #echo "➡️  Found folder: $folder_name (start = $folder_start)"

    if (( folder_start < LOW || folder_start > HIGH )); then
        #echo "   ⛔️ Skipping (out of range)"
        continue
    fi

    file_path="$folder/$INPUT_NAME"
    echo "   🔎 Checking file: $file_path"

    if [[ -f "$file_path" ]]; then
        echo "   ✅ File found!"
        input_files+=("$file_path")
    else
        echo "   ❌ File not found!"
    fi
    echo ""
done

echo "🚀 Found ${#input_files[@]} valid files to merge"
if [[ ${#input_files[@]} -eq 0 ]]; then
    echo "❌ No input files found. Aborting."
    exit 1
fi

echo "📦 Running hadd..."
hadd -f "$output_file" "${input_files[@]}"

if [[ $? -eq 0 ]]; then
    echo "✅ Merge complete: $output_file"
else
    echo "❌ Merge failed"
fi

