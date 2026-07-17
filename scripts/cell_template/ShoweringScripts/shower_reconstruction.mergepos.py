###### SHOWER RECONSTRUCTION IN REAL DATA ######

import sys
import os
import re

library_root = "/eos/home-f/falicant"
sys.path.insert(0, library_root)

import library_test
#from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT

print(">> Libreria library_test importata correttamente!")

vertexpath = os.getcwd()
brick_folder = os.path.basename(os.getcwd())
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
cell_folder = os.path.basename(os.path.dirname(vertexpath))
numbers = re.findall(r'\d+', cell_folder)  
cell_x = int(numbers[0])  
cell_y = int(numbers[1])


print('Analyzing brick', current_brick)

vertexfile = f"{brick_folder}.0.0.0.vtx.discimp.root"
trackfile = f"{brick_folder}.0.0.0.trk.root"
setfile =  f"{brick_folder}.0.0.0.set.root"
#injectorfile = 'ShowerRec/b'+string_brick+'.Tracks.NoPure.root'
injectorfile = f"ShowerRec/b{string_brick}.Tracks.10Feb2026.useset.root"
injectorvertexfile = f"ShowerRec/b{string_brick}.Vertex.10Feb2026.useset.root"

def TakeTracksArray(fname, trackcut):
    dproc = ROOT.EdbDataProc()
    ali = ROOT.EdbPVRec()
    scancond = ROOT.EdbScanCond()
    ali.SetScanCond(scancond)
    dproc.ReadTracksTree(ali, fname, trackcut)
    tracklist = ali.eTracks
    return tracklist

def Trackcut(track):
    Xmin = track.GetSegmentFirst().X()-1000
    Xmax = track.GetSegmentFirst().X()+1000
    Ymin = track.GetSegmentFirst().Y()-1000
    Ymax = track.GetSegmentFirst().Y()+1000
    Zmin = track.GetSegmentFirst().Z()-2000
    return f"t.Y() > {Ymin} && t.Y() < {Ymax} && t.X() > {Xmin} && t.X() < {Xmax} && t.Z() >= {Zmin} && npl <= 20 && nseg > 2"

def read_cut_for_vtx(filename, vtx_id):
    with open(filename, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            # Esempio linea: "vtx 12345: plate=..., Xmin=..., ..."
            if line.startswith(f"vtx {vtx_id}:"):
                try:
                    values_part = line.split(":", 1)[1]
                    items = values_part.split(",")

                    data = {}
                    for it in items:
                        key, value = it.strip().split("=")
                        data[key] = float(value)

                    return (
                        int(data["plate"]),
                        data["Xmin"], data["Xmax"],
                        data["Ymin"], data["Ymax"]
                    )
                except Exception as e:
                    print(f"Errore parsing line:\n{line}\n{e}")
                    return None

    print(f"⚠ Nessuna linea trovata per vtx {vtx_id}")
    return None

def shower_reconstruction():
    
    params = library_test.SetShoweringParameters(
    filename="shower_parameters.txt",
    Radius=100,
    Angle=0.005,
    Impact = 50,
    Convergence = 2000,
    NPlates = 20,
    StartingPlate = 0,
    DebugLevel=1
    )

    #wanna reconstructed only evt == 1001 now just to test
    Showers = []

    injector_list = library_test.TakeInjectorArray(injectorfile)
    cuts_file = "ShowerRec/cuts_log_10Feb2026.txt"
    cuts_cache = {} 
    tracks_cache = {} 

    for injector_t in injector_list:
        vtxid = int(injector_t.DZ())  

        if vtxid not in cuts_cache:
            cuts_cache[vtxid] = read_cut_for_vtx(cuts_file, vtxid)

        cut = cuts_cache[vtxid]
        if cut is None:
            print(f"⚠ Skip injector {injector_t.ID()} (no cut for vtx {vtxid})")
            continue

        plate, xmin, xmax, ymin, ymax = cut

        win_key = (xmin, xmax, ymin, ymax)
        if win_key not in tracks_cache:
            tracks_cache[win_key] = TakeTracksArray(
                trackfile,
                f"t.Y() > {ymin} && t.Y() < {ymax} && t.X() > {xmin} && t.X() < {xmax} && npl <= 20 && nseg > 2"
            )

        tracks = tracks_cache[win_key]

        print(f"\nInjector {injector_t.ID()}  uses vtx={vtxid}")
        print(f"Window: X=[{xmin},{xmax}]  Y=[{ymin},{ymax}]  plate(from log)={plate}")
        print("Injector Track ID:", injector_t.ID(),
            "Injector Seg ID:", injector_t.GetSegmentFirst().ID(),
            "Basetrack Plate", injector_t.GetSegmentFirst().Plate())

        Shower = library_test.Showering(injector_t, tracks, params)
        Showers.append(Shower)
        #break_index += 1
        #if break_index >= 1: break

    print(f"Showers reconstructed {len(Showers)}")
    library_test.WriteShowers(Showers, fname="showers.10Feb2026.useset.root",  brick=current_brick, cellx=cell_x, celly=cell_y)

shower_reconstruction()
