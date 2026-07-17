# reconstruction of the whole shower

import sys
import os
import re
from datetime import date
import time

today = date.today().strftime('%d%m%y')
start_time = time.time()

library_root = "/eos/home-n/nrossoli"
sys.path.insert(0, library_root)

import library_test
#from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT

print(">> library_test correctly imported")


absolutepath = os.getcwd()
parent_path = os.path.dirname(absolutepath)
current_folder =  os.path.basename(parent_path) #refers to from_xxx_to_xxx folder
brick_folder = os.path.basename(absolutepath)
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
start, end = map(int, re.findall(r'\d+', current_folder))
print('Analyzing brick', current_brick, 'starting event', start, 'last event', end)

#vertexfile = f"{brick_folder}.0.0.0.vtx.root"
#trackfile = f"{brick_folder}.0.0.0.trk.root"
#setfile =  f"{brick_folder}.0.0.0.set.root"
injectorfile = f"ShowerRecLib/b{string_brick}.Tracks.NoPure.root"
#injectorvertexfile = f"ShowerRecLib/b{string_brick}.Vertex.NoPure.root"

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
    ali.Clear()
    del ali
    return tracklist


def shower_reconstruction():
    Showers = []

    injector_list = library_test.TakeInjectorArray(injectorfile)

    for injector_t in injector_list:
        event = injector_t.GetSegmentFirst().MCEvt()
        print(f"Reconstructing MCEvent ----  ", event)

        ##################################################
                        # TRUE SHOWER #
        ##################################################   
        
        #true_evt = ievt - 1
        idir = event // 100 + 1
        local_index = event % 100

        path_MCTrue = f"/eos/user/t/tismith/SWAN_projects/emulsion_EMshower_studies/HTCondor_output/EMshower_rootfiles/Dir{idir}_EMshower.root"
        if not os.path.exists(path_MCTrue):
            print(f"MC TRUE file NOT found: {path_MCTrue}")
            continue

        #print(f"→ idir: {idir}, local_index: {local_index}")
        
        f_mc = ROOT.TFile.Open(path_MCTrue)
        tree = f_mc.Get("emTree")
        ROOT.gDirectory.Delete("lst")
        tree.Draw(">>lst", f"Eventnumber=={local_index}")
        lst = ROOT.gDirectory.Get("lst")
        
        print(f'→ idir: {idir}, local_index: {local_index}, event, {event}')

        Set_TrackID = set()
        true_energy = 0
        true_segs = 0
        true_tracks = 0
        for i in range(lst.GetN()):
            entry = lst.GetEntry(i)  
            tree.GetEntry(entry)
            track_id = tree.TrackID
            energy = tree.Energy
            tx, ty = tree.tx, tree.ty
            theta3d = ROOT.TMath.Sqrt(tx*tx+ty*ty)
            x, y = tree.coordX, tree.coordY
            if theta3d >= 1: continue #Vis Cut
            p = ROOT.TMath.Sqrt(tree.pz**2+tree.py**2+tree.px**2)
            if p <= 0.1: continue #momentum cut
            if track_id == 1 and energy > 0: true_energy = energy
            Set_TrackID.add(track_id)
            true_segs += 1
            #print(track_id, energy, p, theta3d)
            #true_shower_xy.Fill(x, y)
        true_tracks = len(Set_TrackID)
        print('Total true tracks', true_tracks, 'reco segs', true_segs)
        ############################################################



        ##################################################
                        # RECO SHOWER #
        ##################################################   


        input_trackfile = f"{brick_folder}.0.0.{injector_t.GetSegmentFirst().MCEvt()+1}.trk.root"
        if not os.path.exists(input_trackfile):
            print("Track file NOT found:", input_trackfile)
            f_mc.Close()
            continue
        #trackcut = Trackcut(injector_t)
        #reco_tracks = []
        reco_tracks = TakeTracksArray(input_trackfile, "s.Flag()==1")
        Shower = []
        #print(f"Found injector {injector_t.ID()}")
        
        trid_set = set()
        sizeb = 0
        for t in reco_tracks:
            nseg = t.N()
            for iseg in range(nseg):
                s = t.GetSegment(iseg)
                MCTrack = s.MCTrack()
                trid = s.Track()
                if s.Flag()==1:
                    if MCTrack in Set_TrackID:
                        sizeb += 1
                        #reco_set.add(MCTrack)
                        trid_set.add(trid)
        print('Total reco tracks', len(trid_set), 'reco segs', sizeb)

        injector_t.GetSegmentFirst().SetP(true_energy)
        print("Event", event, "Injector Track ID:", injector_t.ID(), 'Position:', (injector_t.X(), injector_t.Y(), injector_t.GetSegmentFirst().Plate()), 
                'Energy', true_energy)  
        #Shower.append(injector_t)
        Shower = [injector_t]
        for t in reco_tracks:
            if t.ID() in trid_set and t.ID() != injector_t.ID():
                Shower.append(t)
        Showers.append(Shower)
        f_mc.Close()

    ############################################################################################################################################################

    ## WRITING
    print(f"Showers reconstructed {len(Showers)}")
    library_test.WriteShowers(Showers, fname="ShowerRecLib/showers.fullyreco.root",  brick=current_brick, cellx=None, celly=None)



shower_reconstruction()
print('-----done----')
print('Elapsed time: '+str((time.time()-start_time)/60.)+' mins')    




