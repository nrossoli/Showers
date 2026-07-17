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

############ used to select tagged showers ########################

def format_folder_name(cell):
    cellx_str = f"{int(((cell%18)+1)*10)}" 
    celly_str = f"{int(((cell//18)+1)*10)}"
    return f"cell_{cellx_str}_{celly_str}"

def CreateInjector(x, y, start, ss):
    from_plate = 57
    nseg = int(from_plate - start + 1)
    track = ROOT.EdbTrackP()
    for iseg in range(nseg):
        seg = ROOT.EdbSegP()
        seg.SetX(x)
        seg.SetY(y)
        seg.SetPlate(iseg+1)
        plate_ss = ss.GetPlate(iseg+1)
        z = plate_ss.Z()
        seg.SetZ(z)
        seg.SetTX(0.0)
        seg.SetTY(0.0)
        track.AddSegment(seg)
    return track
        


cell_directory = "/eos/home-n/nrossoli/bricks.28_11/b000121/cells/"
selected_showers = "/eos/home-n/nrossoli/bricks.28_11/b000121/peaks_alltags.root"
folders = [f for f in os.listdir(cell_directory) if f.startswith("cell_")]
showers_by_cell = {}

#cut = "tag < 5 && rankbin > 400"
showerfile = ROOT.TFile.Open(selected_showers, "")
showertree = showerfile.Get("showers")
NShowers = showertree.GetEntries()
print('working on n tagged showers without cuts', NShowers)

for ishower in range (NShowers):
    #if ishower > 0: break #check why is slow
    showertree.GetEntry(ishower)
    cell_notconv = showertree.cell
    x = showertree.x
    y = showertree.y
    start = showertree.start
    end = showertree.end
    folder_name = format_folder_name(cell_notconv)
    if folder_name not in showers_by_cell:
        showers_by_cell[folder_name] = []
    showers_by_cell[folder_name].append((x, y, start, end))
              
for folder_name, shower_pos in showers_by_cell.items():
    print(folder_name)
    if folder_name in folders:
        folder_path = os.path.join(cell_directory, folder_name)
        print(f"Working in Folder: {folder_path}")
        print(f"Shower Positions: {shower_pos}")
    
        # Operation inside the folder here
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
            
            vertexfile = f"/{brick_folder}.0.0.0.vtx.root"  
            trackfile = f"/{brick_folder}.0.0.0.trk.root" 
            setfile =  f"/{brick_folder}.0.0.0.set.root" 
            #flag0file = f"/flag0.vtx.root"

            if not os.path.exists(absolutepath + '/ShowerRecLib'):
                os.makedirs(absolutepath + '/ShowerRecLib')
                print('Folder output created')

            injectorfile = f"ShowerRecLib/b{string_brick}.Tracks.ShowerTag.root" 
            outfile = ROOT.TFile(absolutepath + '/' + injectorfile , "RECREATE") 
            NTuple = ROOT.TNtuple("injectors", "injectors", "x:y:z:start:end")

            print('Analyzing brick', currentbrick)

            '''dproc = ROOT.EdbDataProc()
            SelectedTracks = ROOT.TObjArray()'''

            sspath = absolutepath + '/..'
            sproc = ROOT.EdbScanProc()
            sproc.eProcDirClient = sspath
            id = ROOT.EdbID(21, 0, 0, 0)
            ss = sproc.ReadScanSet(id)
            ss.Brick().SetID(21) 

            for i, ipos in enumerate(shower_pos):
                shower_x = ipos[0]
                shower_y = ipos[1]
                shower_start = ipos[2]
                shower_end = ipos[3]
                plate_ss = ss.GetPlate(int(shower_start))
                z = plate_ss.Z()
                plate_end = ss.GetPlate(int(shower_end))
                z_end = plate_end.Z()
                print('filling tuple index', i, 'values:', (shower_x, shower_y, z, shower_start, shower_end))
                NTuple.Fill(shower_x, shower_y, z, shower_start, shower_end)
                #injector = CreateInjector(shower_x, shower_y, shower_start, ss)

            outfile.cd()
            NTuple.Write()
            outfile.Close()


            #dproc.MakeTracksTree(SelectedTracks, 0.0, 0.0, absolutepath+'/ShowerRec/b'+string_brick+'.Tracks.ShowerTag.root')

print("Done")
