import ROOT
import os,sys
import argparse
import glob
from array import array
import rootUtils as ut
import time
from datetime import date
import numpy as np
import fedrarootlogon
import math
import subprocess

def format_folder_name(cell):
    cellx = (cell%18)+1
    celly = (cell//18)+1
    cellx_str = f"{cellx * 10}" 
    celly_str = f"{celly * 10}"
    return f"cell_{cellx_str}_{celly_str}"

def cell_converter(cell):
    cellx = (cell%18)+1
    celly = (cell//18)+1
    return cellx, celly

RUN = 4
brick = 13
path = f"/eos/home-n/nrossoli/bricks.28_11/RUN{RUN}/b{brick:06}"

absolutepath = os.getcwd()
brick_folder = os.path.basename(absolutepath)
string_brick = brick_folder[-2:]
current_brick = int(string_brick)


cell_directory = path+"/cells/"
selected_vertices_txt = path+"/candidates_inclined_10Feb2026.txt"
vertices_by_cell = {}
script_to_launch = "shower_reconstruction.mergepos.py"
#script_to_launch = "shower_matching_setuse.py" ####change here the name of the script you wanna launch
folders = [f for f in os.listdir(cell_directory) if f.startswith("cell_")]
error_folders = []
#start_processing = False
with open(selected_vertices_txt, "r") as file:
    for line in file:
        parts = line.split("*")  
        if len(parts) >= 6:
            try:
                cell = int(parts[0].strip())
                plate = int(parts[3].strip()) 
                x     = float(parts[4].strip())
                y     = float(parts[5].strip())

                
                #if vID != 143: break
                #print('cellx', cellx, 'celly', celly, 'vID', vID)

                #if brick != current_brick: continue

                '''if cellx == 15 and celly == 11:
                    start_processing = True
                if not start_processing:
                    continue  # Skip previous lines, do this way when the process stuck '''

                folder_name = format_folder_name(cell)
                cellx, celly = cell_converter(cell)
                
                if folder_name not in vertices_by_cell:
                    vertices_by_cell[folder_name] = []
                
                vertices_by_cell[folder_name].append([plate, x, y])
            
            except ValueError:
                print(f"Error of parsing values in line: {line.strip()}")
                
                
for folder_name, vertex_ids in vertices_by_cell.items():
    if folder_name in folders:
        folder_path = os.path.join(cell_directory, folder_name)
        print(f"Working in Folder: {folder_path}")
        print(f"Vertices: {vertex_ids}")

        # Operaiion inside the folder here
        files = os.listdir(folder_path)
        print(f"Files inside: {files}")

        subfolders = [sf for sf in os.listdir(folder_path) if os.path.isdir(os.path.join(folder_path, sf))]

        for subfolder in subfolders:
            subfolder_path = os.path.join(folder_path, subfolder)
            print(f" → Working in subfolder: {subfolder_path}")
            # Work here on the subfolder files
            #reading file, processing, copying ecc.

            files = os.listdir(subfolder_path)
            absolutepath = os.path.join(subfolder_path)
            #print('absolutepath', absolutepath, 'subfolderpath', subfolder_path)    
            brick_folder = os.path.basename(subfolder_path)  
            string_brick = brick_folder[-2:]
            currentbrick = int(string_brick)
            print('Analyzing brick', currentbrick, 'cellx', cellx, 'celly', celly)

            try:
                subprocess.run(["python3", absolutepath + '/'+ script_to_launch], cwd=subfolder_path, check=True)
                print(f"🚀 Eseguito {script_to_launch} in {absolutepath}")
            except subprocess.CalledProcessError as e:
                print(f"❌ Error while executing script in {absolutepath}: {e}")
                error_folders.append(folder_name)
                
            if not os.path.exists(absolutepath + '/ShowerRec'):
                os.makedirs(absolutepath + '/ShowerRec')
                print('Folder output created')

    else:
        print(f"No folders found for cellx={cellx}, celly={celly} → {folder_name}")

print('errors in', len(error_folders), 'folders specifically', error_folders)
print("Done")
