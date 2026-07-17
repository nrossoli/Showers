#shower search on 0 angle shower tag
import sys
import os
import re

library_root = "/eos/home-n/nrossoli"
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

vertexfile = f"{brick_folder}.0.0.0.vtx.root"
trackfile = f"{brick_folder}.0.0.0.trk.root"
setfile = f"{brick_folder}.0.0.0.set.root"
injectorfile = 'ShowerRecLib/b'+string_brick+'.Tracks.ShowerTag.root'

execute_script = True
if not os.path.isfile(injectorfile):
    execute_script = False
print("cell:", cell_folder)
print('cell x:', cell_x, 'cell y:', cell_y)
print('Analyzing brick:', string_brick)

def TakeTracksArray(fname, trackcut):
    dproc = ROOT.EdbDataProc()
    ali = ROOT.EdbPVRec()
    scancond = ROOT.EdbScanCond()
    ali.SetScanCond(scancond)
    dproc.ReadTracksTree(ali, fname, trackcut)
    tracklist = ali.eTracks
    return tracklist

def Trackcut(InjList):
    X = []
    Y = []
    Z = []
    for inj in InjList:
        x = inj.X()
        y = inj.Y()
        z = inj.Z()
        X.append(x)
        Y.append(y)
        Z.append(z)

    #if len(vtxarr)!=1 : trackcut = ROOT.TString("t.eX <= %f && t.eX >= %f && t.eY <= %f && t.eY >= %f && t.eZ >= %f && npl<50 && nseg<50" %(X_cut + 6000, X_cut - 6000, Y_cut + 6000, Y_cut - 6000, Z_cut))
    #if len(vtxarr) == 1: trackcut = ROOT.TString("t.eX <= %f && t.eX >= %f && t.eY <= %f && t.eY >= %f && t.eZ >= %f && npl<50 && nseg<50" %(X_cut + 5000, X_cut - 5000, Y_cut + 5000, Y_cut - 5000, Z_cut))
    trackcut = ROOT.TString("t.eX <= %f && t.eX >= %f && t.eY <= %f && t.eY >= %f && t.eZ >= %f && npl<25 && nseg>2" %(max(X) + 300, min(X) - 300, max(Y) + 300, min(Y) - 300, min(Z)-300))
    #trackcut = ROOT.TString("t.X()>98525-300 && t.X()<98525+300 && t.Y()>112425-300 && t.Y()<112425+300 && npl<50 && nseg>2")
    return trackcut

'''def MakeInjectorList(fname):
    injfile = ROOT.TFile.Open(fname, "")
    injtree = injfile.Get("injectors")
    NInj = injtree.GetEntries()
    InjList = []
    print('working on', NInj, 'injectors')
    for iinj in injtree:
        #injtree.GetEntry(iinj)
        x = iinj.x
        y = iinj.y
        z = iinj.z
        start = iinj.start
        if start >= 50: continue
        end = iinj.end
        t = ROOT.EdbTrackP()
        t.SetID(-999)
        t.SetX(x)
        t.SetY(y)
        t.SetZ(z)
        t.SetPlate(int(start))
        t.SetTX(0.0)
        t.SetTY(0.0)

        InjList.append(t)
    return InjList
'''

def MakeInjectorList(fname):
    injfile = ROOT.TFile.Open(fname, "")
    injtree = injfile.Get("injectors")
    NInj = injtree.GetEntries()
    InjList = []
    print('working on', NInj, 'injectors')
    nseg = int(1)
    for iinj in injtree:
        x = iinj.x
        y = iinj.y
        z = iinj.z
        start = iinj.start
        end = iinj.end
        if start >= 50: continue
        t = ROOT.EdbTrackP()
        t.SetID(-999)
        t.SetX(x)
        t.SetY(y)
        t.SetZ(z)
        t.SetPlate(int(start))
        t.SetTX(0.0)
        t.SetTY(0.0)
        t.SetFlag(2)
        for iseg in range(nseg):
            seg = ROOT.EdbSegP()
            seg.SetID(-999)
            seg.SetX(x)
            seg.SetY(y)
            seg.SetPlate(int(start))
            seg.SetZ(z)
            seg.SetTX(0.0)
            seg.SetTY(0.0)
            seg.SetFlag(2)
            t.AddSegment(seg)
        InjList.append(t)
    return InjList

def shower_reconstruction(InjList, trackfile, trackcut):
    params = library_test.SetShoweringParameters(
    filename="shower_parameters.showertag.txt",
    Radius=100,
    Angle=0.005,
    Impact = 50,
    Convergence = 2000,
    NPlates = 20,
    StartingPlate = 3,
    DebugLevel=1
    )

    #wanna reconstructed only evt == 1001 now just to test
    Showers = []

    #injector_list = library_test.TakeInjectorArray(injectorfile)
    tracks = TakeTracksArray(trackfile, str(trackcut))

    break_index = 0
    for injector_t in InjList:
        Shower = []
        print(f"Found injector {injector_t.ID()}")
        print("Injector Track ID:", injector_t.ID(), 'Basetrack Plate', injector_t.GetSegmentFirst().Plate())
        Shower = library_test.Showering(injector_t, tracks, params)
        Showers.append(Shower)
        break_index += 1
        #if brek_index == 32: break
    
    print(f"Showers reconstructed {len(Showers)}")
    library_test.WriteShowers(Showers, fname="showers.showertag.root",  brick=current_brick, cellx=cell_x, celly=cell_y)

if execute_script == True:
    InjList = MakeInjectorList(injectorfile)
    print('check...', len(InjList))
    for inj in InjList:
        print('check...', type(inj))
        print('check...', inj.ID())
        print('check...', inj.GetSegmentFirst().X())
    trackcut = Trackcut(InjList) 
    shower_reconstruction(InjList, trackfile, trackcut)
    print('trackcut used:', trackcut)
else: print('no vertices in this cell')

