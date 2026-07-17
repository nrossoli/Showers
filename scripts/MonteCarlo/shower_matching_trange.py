#SHOWER VERTEX MATCHING ON MONTECARLO

import sys
import os
import numpy as np
from datetime import date
import time
import numpy as np
import math

library_root = "/eos/home-n/nrossoli"
sys.path.insert(0, library_root)

import library_test
from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT

print(">> Libreria library_test correctly imported!")

vertexpath = os.getcwd()
brick_folder = os.path.basename(os.getcwd())
string_brick = brick_folder[-2:]
current_brick = int(string_brick)

print('Analyzing brick', current_brick)

today = date.today().strftime('%d%m%y')
start_time = time.time()

def make_injectors_cross(xv, yv, zv, plate_v, x_bar, y_bar, z_bar, vID, MCEvt, dz=1315, r_rad=0.008, mode='smear', add_diagonals=False):
    
    if mode == 'smear':
        mean = 0
        #sigma_theta = 0.001
        sigma_x = 40 
        sigma_y = 40
        '''68 using fabio's distribution, calculation followed 
        dx = dx0 + dz*dtx dx0=25 (binning) dz = 40*1315/2 (fabio propagates to 0, I divide by 2 cause i consider showers uniformly distributed, 
        dtx = 0.001 (error on the method) dtx = 0.001668 (if using fabio's plots))
        sigma_x = 50 
        Using now 40 because it is half of fabio rms'''
        #smear_theta = np.random.normal(loc=mean, scale=sigma_theta)
        smear_x = np.random.normal(loc=mean, scale=sigma_x)
        smear_y = np.random.normal(loc=mean, scale=sigma_y)
        print('adding smearing', 'on x', smear_x, 'on y', smear_y)
    
    if mode == 'nosmear':
        smear_theta = 0
        smear_x = 0
        smear_y = 0
        print('working without smearing')

    x_bar_smear = x_bar + smear_x
    y_bar_smear = y_bar + smear_y
    tx0 = (x_bar_smear - xv)/(z_bar - zv)
    ty0 = (y_bar_smear - yv)/(z_bar - zv)

    seeds = [
        (tx0,     ty0),     # nominale
        (tx0 + r_rad, ty0),
        (tx0 - r_rad, ty0),
        (tx0,     ty0 + r_rad),
        (tx0,     ty0 - r_rad),
    ]

    if add_diagonals:
        #seeds = [] #declaration because i want to try only intermediate points
        r2 = r_rad / math.sqrt(2.0)
        seeds += [
            (tx0 + r2, ty0 + r2),
            (tx0 + r2, ty0 - r2),
            (tx0 - r2, ty0 + r2),
            (tx0 - r2, ty0 - r2),
        ]

    injectors = []
    nseg = int(10)
    for k, (tx, ty) in enumerate(seeds):
        t = ROOT.EdbTrackP()
        t.SetID(-999-k)
        t.SetX(xv)
        t.SetY(yv)
        t.SetZ(zv)
        t.SetPlate(plate_v)
        t.SetTX(tx)
        t.SetTY(ty)
        t.SetFlag(-1)
        t.SetDZ(vID)
        t.SetMC(MCEvt, -999)
        for iseg in range(nseg):
            dx = (tx)*dz*iseg
            dy = (ty)*dz*iseg
            s_plate = plate_v + iseg
            if s_plate >= 60: continue
            seg = ROOT.EdbSegP()
            seg.SetID(-999-k)
            seg.SetX(xv + dx)
            seg.SetY(yv + dy)
            seg.SetPlate(plate_v + iseg)
            seg.SetZ(zv + dz*iseg)
            seg.SetTX(tx)
            seg.SetTY(ty)
            seg.SetFlag(-1)
            seg.SetMC(MCEvt, -999)
            t.AddSegment(seg)
        injectors.append(t)

    return injectors


def make_shower_pos(sh):
    X, Y, Z = [], [], []
    shower_plate = sh.injector.GetSegmentFirst().Plate()
    for tr in sh.tracks:
        nseg = tr.N()
        for i in range(nseg):
            s = tr.GetSegment(i)
            x, y, z = s.X(), s.Y(), s.Z()
            s_plate = s.Plate()
            if ROOT.TMath.Abs(shower_plate-s_plate)>3 and ROOT.TMath.Abs(shower_plate-s_plate)<=6:
                X.append(x)
                Y.append(y)
                Z.append(z)
    x_bar, y_bar, z_bar = np.mean(X), np.mean(Y), np.mean(Z)
    return x_bar, y_bar, z_bar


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
    Xmin = track.GetSegmentFirst().X()-1000
    Xmax = track.GetSegmentFirst().X()+1000
    Ymin = track.GetSegmentFirst().Y()-1000
    Ymax = track.GetSegmentFirst().Y()+1000
    Zmin = track.GetSegmentFirst().Z()-2000
    return f"t.Y() > {Ymin} && t.Y() < {Ymax} && t.X() > {Xmin} && t.X() < {Xmax} && t.Z() >= {Zmin} && npl < 25 && nseg > 2"

def shower_reconstruction(injector_list):
    
    params = library_test.SetShoweringParameters(
    filename="shower_parameters.txt",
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
    library_test.WriteShowers(Showers, fname="ShowerRecLib/showers.matching.smear.trange.root",  brick=current_brick, cellx=None, celly=None)



def shower_matching():

    showers = shower_library.ReadShowers("ShowerRecLib/showers.secondcuts.root")
    Showers = []
    for shid, tracks in enumerate(showers):
        sh = Shower(shid=shid, tracks=tracks)
        Showers.append(sh)
    print(f"Loaded {len(Showers)} shower objects.")

    breaker = 0
    connectors = []
    for sh in Showers:

        #if breaker >= 1: continue
        breaker += 1
        
        mcevent = sh.MCEvt()
        inj = sh.injector
        show_vertex = inj.DZ()
        print('shower', sh.ID(), 'vertex', show_vertex)
        x_bar, y_bar, z_bar = make_shower_pos(sh)

        vertexfile = f"{brick_folder}.0.0.{mcevent+1}.vtx.root"
        print('Analyzing brick', current_brick)
        vcut = f"vID=={show_vertex}"

        ######################################### VERTEXING PARAMETERS #############################################
        DZmax = 3000.
        ProbMinV = 0.001
        ImpMax = 3.5
        UseMom = False
        UseSegPar = False
        QualityMode = 0
        gEDBDEBUGLEVEL = 0

        vertexrec = ROOT.EdbVertexRec()
        dproc = ROOT.EdbDataProc()
        ali = dproc.PVR()
        scancond = ROOT.EdbScanCond()
        ali.SetScanCond(scancond)

        vertexrec.SetPVRec(ali)
        vertexrec.eDZmax=DZmax
        vertexrec.eProbMin=ProbMinV
        vertexrec.eImpMax=ImpMax
        vertexrec.eUseMom=UseMom
        vertexrec.eUseSegPar=UseSegPar
        vertexrec.eQualityMode=QualityMode

        dproc.ReadVertexTree(vertexrec, vertexfile, vcut)
        vtxarr = ali.eVTX
        print('prepared vertices:', len(vtxarr), 'starting vertex loop....')
        #############################################################################################################

        SelectedVertices = ROOT.TObjArray()
        SelectedTracks = ROOT.TObjArray()

        for vtx in vtxarr:
            xv, yv, zv = vtx.X(), vtx.Y(), vtx.Z()
            vID = vtx.ID()
            plates = []
            for i in range(vtx.N()):
                t = vtx.GetTrack(i)
                plates.append(t.GetSegmentFirst().Plate())
            plate_v = min(plates)
            #connector = make_injector(xv, yv, zv, plate_v, x_bar, y_bar, z_bar, vID, mcevent, dz = 1350)
            conn_list = make_injectors_cross(xv, yv, zv, plate_v, x_bar, y_bar, z_bar, vID, mcevent, dz = 1315, r_rad=0.008, mode = 'smear', add_diagonals=False)
            connectors.extend(conn_list)

    for c in connectors:
        print(c.ID(), c.X(), c.Y(), c.Z(), c.TX(), c.TY(), c.N(), c.GetSegmentFirst().Plate(), c.DZ(), c.MCEvt())
    shower_reconstruction(connectors)

shower_matching()
print('-----done----')
print('Elapsed time: '+str((time.time()-start_time)/60.)+' mins')

