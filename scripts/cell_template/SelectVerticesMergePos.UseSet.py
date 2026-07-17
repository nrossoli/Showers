#### VERTEX SELECTION IN REAL DATA #####


import ROOT
import os, sys
import argparse
import glob
from array import array
import rootUtils as ut
import time
from datetime import date
import numpy as np
import fedrarootlogon
import math

'''
Script to select vertices from the position of a tagged inclined shower
using a window of (2x2)mm in xy and 15 plates before the shower start in z

'''

def format_folder_name(cell):
    cellx = (cell % 18) + 1
    celly = (cell // 18) + 1
    cellx_str = f"{cellx * 10}"
    celly_str = f"{celly * 10}"
    return f"cell_{cellx_str}_{celly_str}"

def cell_converter(cell):
    cellx = (cell % 18) + 1
    celly = (cell // 18) + 1
    return cellx, celly


RUN=4
brick=13
path = f"/eos/home-n/nrossoli/bricks.28_11/RUN{RUN}/b{brick:06}"

absolutepath = os.getcwd()
brick_folder = os.path.basename(absolutepath)
string_brick = brick_folder[-2:]
current_brick = int(string_brick)

cell_directory = path+"/cells"
selected_vertices_txt = path+"/candidates_inclined_10Feb2026.txt"

folders = [f for f in os.listdir(cell_directory) if f.startswith("cell_")]
vertices_by_cell = {}

# txt reading
with open(selected_vertices_txt, "r") as file:
    for line in file:
        line = line.strip()
        if not line or line.startswith("*") or line.startswith("cell"):
            continue

        parts = [p.strip() for p in line.split("*") if p.strip() != ""]
        if len(parts) < 6:
            continue

        try:
            cell  = int(parts[0])
            #if cell != 204: continue
            tx    = int(parts[1])
            ty    = int(parts[2])
            plate = int(parts[3])
            x     = float(parts[4])
            y     = float(parts[5])

            folder_name = format_folder_name(cell)

            if folder_name not in vertices_by_cell:
                vertices_by_cell[folder_name] = []

            vertices_by_cell[folder_name].append([plate, x, y])

        except ValueError:
            print(f"Error parsing values in line: {line}")

# Loop over cells
for folder_name, pos_list in vertices_by_cell.items():

    if folder_name not in folders:
        print(f"⚠ No folder for {folder_name} (cell missing)")
        continue

    folder_path = os.path.join(cell_directory, folder_name)
    print(f"\nWorking in Folder: {folder_path}")
    print(f"Working for positions: {pos_list}")

    subfolders = [
        sf for sf in os.listdir(folder_path)
        if os.path.isdir(os.path.join(folder_path, sf))
    ]

    # Loop over subfolders
    for subfolder in subfolders:
        subfolder_path = os.path.join(folder_path, subfolder)
        print(f"\n → Working in subfolder: {subfolder_path}")

        brick_folder = os.path.basename(subfolder_path)
        string_brick = brick_folder[-2:]
        currentbrick = int(string_brick)

        out_dir = os.path.join(subfolder_path, "ShowerRec")
        if not os.path.exists(out_dir):
            os.makedirs(out_dir)
            print("   Created output folder ShowerRec")

        cuts_file = os.path.join(out_dir, "cuts_log_10Feb2026.txt")
        open(cuts_file, "w").close()

        vtx_out = f"{out_dir}/b{string_brick}.Vertex.10Feb2026.useset.root"
        trk_out = f"{out_dir}/b{string_brick}.Tracks.10Feb2026.useset.root"

        print(f"   → Output vertex file: {vtx_out}")
        print(f"   → Output tracks file: {trk_out}")

        vertexfile = f"/{brick_folder}.0.0.0.vtx.discimp.root"
        setfile = f"/{brick_folder}.0.0.0.set.root"
        vtx_inpath = subfolder_path + vertexfile
        set_inpath = subfolder_path + setfile

        ###############Reading set###################
        set_file = ROOT.TFile.Open(set_inpath)
        scanset = set_file.Get("set")
        #############################################

        #********* VTX PARMS *********
        DZmax = 3000.
        ProbMinV = 0.001
        ImpMax = 3.5
        UseMom = False
        UseSegPar = False
        QualityMode = 0

        dproc = ROOT.EdbDataProc()
        ali = dproc.PVR()
        scancond = ROOT.EdbScanCond()
        ali.SetScanCond(scancond)

        vertexrec = ROOT.EdbVertexRec()
        vertexrec.SetPVRec(ali)
        vertexrec.eDZmax = DZmax
        vertexrec.eProbMin = ProbMinV
        vertexrec.eImpMax = ImpMax
        vertexrec.eUseMom = UseMom
        vertexrec.eUseSegPar = UseSegPar
        vertexrec.eQualityMode = QualityMode

        dproc.ReadVertexTree(vertexrec, vtx_inpath, "")
        vtxarr = ali.eVTX
        print(f"   Loaded vertices: {len(vtxarr)}")

        SelectedVertices_ALL = ROOT.TObjArray()
        SelectedTracks_ALL   = ROOT.TObjArray()

        #avoids overlap for the different cuts
        seen_vtx_ids = set()
        seen_trk_keys = set()  

        # Loop on candidates pos in the cell
        for ipos, (plate, x, y) in enumerate(pos_list):
            print(f"\n   --- Processing candidate #{ipos} ---")
            print(f"   plate={plate}, x={x}, y={y}")

            # window
            Xmin = x - 1000
            Xmax = x + 1000
            Ymin = y - 1000
            Ymax = y + 1000
            '''
            Xmin = x * 1000 - 1000
            Xmax = x * 1000 + 1000
            Ymin = y * 1000 - 1000
            Ymax = y * 1000 + 1000
            '''
            Zmax = scanset.Zlayer(int(plate), 0)
            #Zmax = plate * 1350 - 75000
            maxplatesbefore = 15
            if int(plate) - maxplatesbefore <= 0:
                Zmin = scanset.Zlayer(1, 0)
            else: Zmin = scanset.Zlayer(int(plate - maxplatesbefore), 0)
            #Zmin = Zmax - (maxplatesbefore * 1350)

            Zextreme = -73000  # z must be always greater than -73k

            print(f"   Calculating a Z before the actual plate → plate = {plate}, Zmax = {Zmax}")
            print(f"   Dynamic cuts → X=[{Xmin},{Xmax}], Y=[{Ymin},{Ymax}], Z=[{Zmin},{Zmax}], Z > {Zextreme}")

            # --- Append cuts in the ShowerRec folder ---
            '''with open(cuts_file, "a") as logf:

                logf.write(
                    f"pos {ipos}: plate={plate}, "
                    f"Xmin={Xmin}, Xmax={Xmax}, "
                    f"Ymin={Ymin}, Ymax={Ymax}, "
                    f"Zmin={Zmin}, Zmax={Zmax}\n"
                )
            '''

            # --------- Selection ---------
            n_added_v = 0
            n_added_t = 0

            for vtx in vtxarr:
                if (vtx.Z() > Zextreme and
                    Zmin < vtx.Z() < Zmax and
                    Ymin < vtx.Y() < Ymax and
                    Xmin < vtx.X() < Xmax and
                    vtx.N() > 3 and
                    vtx.Flag() ==0):

                    vid = int(vtx.ID())

                    if vid not in seen_vtx_ids:
                        SelectedVertices_ALL.Add(vtx)
                        seen_vtx_ids.add(vid)
                        n_added_v += 1

                        # writing the cuts using the vid as a key. You can access it by injector.DZ() in the reconstruction file
                        with open(cuts_file, "a") as logf:
                            logf.write(
                                f"vtx {vid}: plate={plate}, "
                                f"Xmin={Xmin}, Xmax={Xmax}, "
                                f"Ymin={Ymin}, Ymax={Ymax}, "
                                f"Zmin={Zmin}, Zmax={Zmax}, "
                                f"vx={vtx.X()}, vy={vtx.Y()}, vz={vtx.Z()}\n"
                            )

                    for itrk in range(vtx.N()):
                        track = vtx.GetTrack(itrk)
                        if track.Theta() <= 0.003:
                            continue  # skip muon tracks

                        track.SetDZ(vtx.ID())

                        tkey = (vid, int(itrk))
                        if tkey in seen_trk_keys:
                            continue

                        seen_trk_keys.add(tkey)
                        SelectedTracks_ALL.Add(track)
                        n_added_t += 1

            
            print(f"   Added (this pos): vertices={n_added_v}, tracks={n_added_t}")
            print(f"   Selected (cumulative): vertices={SelectedVertices_ALL.GetEntries()}, tracks={SelectedTracks_ALL.GetEntries()}")
        
        set_file.Close()
        dproc.MakeVertexTree(SelectedVertices_ALL, vtx_out)
        dproc.MakeTracksTree(SelectedTracks_ALL, 0.0, 0.0, trk_out)

        print(f"\n   ✅ Saved cumulative vertices: {SelectedVertices_ALL.GetEntries()} -> {vtx_out}")
        print(f"   ✅ Saved cumulative tracks  : {SelectedTracks_ALL.GetEntries()} -> {trk_out}")

print("Done")

