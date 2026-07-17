######### sciami con dynamic cuts ##########
import sys
import os
import re
from datetime import date
import time

today = date.today().strftime('%d%m%y')
start_time = time.time()

#library_root = "/eos/home-n/nrossoli"
library_root = "/eos/experiment/sndlhc/users/nrossoli"
sys.path.insert(0, library_root)

import library_test
#from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT

print(">> Librery library_test correctly imported")


absolutepath = os.getcwd()
parent_path = os.path.dirname(absolutepath)
current_folder =  os.path.basename(parent_path) #refers to from_xxx_to_xxx folder
brick_folder = os.path.basename(absolutepath)
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
start, end = map(int, re.findall(r'\d+', current_folder))

print('Analyzing brick', current_brick)

vertexfile = f"{brick_folder}.0.0.0.vtx.root"
#trackfile = f"{brick_folder}.0.0.0.trk.root"
setfile =  f"{brick_folder}.0.0.0.set.root"
injectorfile = f"ShowerRecLib/b{string_brick}.Tracks.h.NoPure.root"
injectorvertexfile = f"ShowerRecLib/b{string_brick}.Vertex.h.NoPure.root"

def TakeTracksArray(fname, trackcut):
    dproc = ROOT.EdbDataProc()
    ali = ROOT.EdbPVRec()
    scancond = ROOT.EdbScanCond()
    ali.SetScanCond(scancond)
    dproc.ReadTracksTree(ali, fname, trackcut)
    alitracks = ali.eTracks
    tracklist = []
    for i in range(alitracks.GetEntries()):
        tr = alitracks.At(i)
        newtr = ROOT.EdbTrackP()
        newtr.Copy(tr)
        tracklist.append(newtr)
    return tracklist

def Trackcut(track):
    Xmin = track.GetSegmentFirst().X()-1500
    Xmax = track.GetSegmentFirst().X()+1500
    Ymin = track.GetSegmentFirst().Y()-1500
    Ymax = track.GetSegmentFirst().Y()+1500
    Zmin = track.GetSegmentFirst().Z()-2000
    return f"t.Y() > {Ymin} && t.Y() < {Ymax} && t.X() > {Xmin} && t.X() < {Xmax} && t.Z() >= {Zmin} && npl < 30"

def shower_reconstruction():
    
    params = library_test.SetShoweringParameters(
    filename="shower_parameters.txt",
    Radius=100,
    Angle=0.01,
    Impact = 50,
    Convergence = 1e6,
    NPlates = 20,
    NSegMin = 1,
    StartingPlate = 3,
    DebugLevel=1
    )

    #wanna reconstructed only evt == 1001 now just to test
    Showers = []

    injector_list = library_test.TakeInjectorArray(injectorfile)

    break_index = 0
    for injector_t in injector_list:
        trackfile = f"{brick_folder}.0.0.{injector_t.GetSegmentFirst().MCEvt()+1}.trk.root"
        if not trackfile:
            print("Trk file not found, ", trackfile)
            continue
        trackcut = Trackcut(injector_t)
        tracks = TakeTracksArray(trackfile, trackcut)
        Shower = []
        #print(f"Found injector {injector_t.ID()}")
        print("Injector Track ID:", injector_t.ID(), 'Injector Seg ID:', injector_t.GetSegmentFirst().ID(), 'Basetrack Plate', injector_t.GetSegmentFirst().Plate())
        Shower = library_test.Showering(injector_t, tracks, params)
        Showers.append(Shower)
        break_index += 1
        #if break_index >= 2: break
    
    print(f"Showers reconstructed {len(Showers)}")
    library_test.WriteShowers(Showers, fname="ShowerRecLib/showers.newtheta01.h.root",  brick=current_brick, cellx=None, celly=None)

shower_reconstruction()
print('-----done----')
print('Elapsed time: '+str((time.time()-start_time)/60.)+' mins')


