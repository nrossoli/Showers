# reading a fedra trackfile
# '''
# file = 'b000021.0.0.6402.trk.root'

# dproc = ROOT.EdbDataProc()
# ali = ROOT.EdbPVRec()
# scancond = ROOT.EdbScanCond()
# ali.SetScanCond(scancond)
# dproc.ReadTracksTree(ali, file, "")
# tracklist = ali.eTracks
# for it, t in enumerate(tracklist):
#     print(f'MCEvt{t.GetSegmentFirst().MCEvt()}')
#     print(f'it{it}, trid{t.ID()}, t.X(){t.X()}, t.Y(){t.Y()}, t.Z(){t.Z()}, t.TX(){t.TX()}, t.TY(){t.TY()}, t.N(){t.N()}, t.Npl(){t.Npl}')
#     for iseg in range(t.N()):
#        s =  t.GetSegment(iseg)
#        print(f'it{iseg}, segid{s.ID()}, s.X(){s.X()}, s.Y(){s.Y()}, s.Z(){s.Z()}, s.TX(){s.TX()}, s.TY(){s.TY()}, s.Plate(){s.Plate()}')
#        print(f's.Flag(){s.Flag()}, s.MCEvt(){s.MCEvt()}, s.MCTrack(){s.MCTrack()}, pdg{s.Vid(0)}, mothid{s.Aid(0)}')
# '''

# reading a fedra vertexfile

# vfile = 'b000021.0.0.6402.vtx.root'
# dproc = ROOT.EdbDataProc()
# ali = ROOT.EdbPVRec()
# scancond = ROOT.EdbScanCond()
# scancond.SetSigma0(0.5,0.5,0.0025,0.0025)
# scancond.SetDegrad(5)
# ali.SetScanCond(scancond) 
# vertexrec = ROOT.EdbVertexRec()
# vertexrec.SetPVRec(ali)
# vertexrec.eDZmax=3000.
# vertexrec.eProbMin=0.001
# vertexrec.eImpMax=3.5
# vertexrec.eUseMom=False
# vertexrec.eUseSegPar=False
# vertexrec.eQualityMode=0

# vertextot = ROOT.EdbPVRec()
# #vtx_cut = f'n>2&&flag==0&&vz>{zmin}&&vz<{zmax}'

# dproc.ReadVertexTree(vertexrec, vfile, "")

# for vtx in ali.eVTX:
#     print(f"vID() {vtx.ID()} vtx.N() {vtx.N()}")

#     for itrk in range(vtx.N()):
#         t = vtx.GetTrack(itrk)
#         print(t.ID())
#         for iseg in range(t.N()):
#             s = t.GetSegment(iseg)
#             print(s.ID())

######### sciami con dynamic cuts ##########


import sys
import os
import re
from datetime import date
import time
import fedrarootlogon
import ROOT
import pandas as pd
import argparse

parser = argparse.ArgumentParser()
parser.add_argument('--inputfile', dest="inputfile", type=str, default=None, help='Input file from HTCondor')
args = parser.parse_args()
if args.inputfile: #../GlobalData/GlobalData_{dir}.csv
    directory = args.inputfile.split('_')[-1].split('.')[0]
    # directory = args.inputfile.split('_')[-2]
print(directory)
today = date.today().strftime('%d%m%y')
start_time = time.time()

# library_root = "/eos/experiment/sndlhc/users/nrossoli"
library_root = "/eos/user/t/tismith/SWAN_projects/Pi0_studies/b000021"
sys.path.insert(0, library_root)

import library_test
from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT
print(">> Libreria library_test correctly imported")

absolutepath = os.getcwd()
parent_path = os.path.dirname(absolutepath)
current_folder =  os.path.basename(parent_path) #refers to from_xxx_to_xxx folder
brick_folder = os.path.basename(absolutepath)
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
# print('Analyzing brick', current_brick)

brick_filepath = "/eos/experiment/sndlhc/MonteCarlo/FEDRA/nuecc/nuecc_muon_Euniform_RUN1/b000021"
# vertexfile = f"{brick_filepath}/{brick_folder}.0.0.9201.vtx.root"
# trackfile = f"{brick_filepath}/{brick_folder}.0.0.9201.trk.root"
setfile =  f"b000021.0.0.0.set.root"
injectorfile = f"{library_root}/ShowerRecLib/b{string_brick}.Tracks.NoPure_alldir.root"
if args.inputfile:
    injectorfile = f"{library_root}/ShowerRecLib/HTCoutput/b{string_brick}.Tracks.NoPure_{directory}.root"
#args.inputfile should be something like ../GlobalData/GlobalData_98_new.csv
# injectorvertexfile = f"ShowerRecLib/b{string_brick}.Vertex.NoPure.root"

sproc = ROOT.EdbScanProc()
sproc.eProcDirClient="/eos/user/t/tismith/SWAN_projects/Pi0_studies/b000021/.."
id = ROOT.EdbID(21,0,0,0)
ss = sproc.ReadScanSet(id)
ss.Brick().SetID(21)

dproc = ROOT.EdbDataProc()
ali = ROOT.EdbPVRec()
scancond = ROOT.EdbScanCond()
temp_cov_matrix = ROOT.TMatrixD(5,5)
scancond.SetDefault()
scancond.SetDegrad(100)
scancond.SetSigma0(1,1,0.0015,0.0015)
ali.SetScanCond(scancond)

class GetPi0Showers(): 
    '''
    This class applies Nicolò's cone algorithm for accepting tracks in a cone with set parameters
    anchored around an injector. For Pi0 showers a temporary injector is created to use as an anchor. 
    For this the barycenters of the Pi0 showers in the MC truth data are linearly fit and saved, along with further
    global parameters, in the GlobalData directory. 

    The injectors are saved in the ShowerRecLib/b21.Tracks.NoPure_alldir.root file for all events, and in 
    ShowerRecLib/HTCoutput/b21.Tracks.NoPure_{dir}.root for individual events for testing. 

    The identified showers are saved in the ShowerRecLib/showers.secondcuts_alldir.root or 
    ShowerRecLib/HTCoutput/showers.secondcuts_{dir}.root files.
    '''
    def __init__(self, directory):
        self.directory = directory

    def create_injector(self, tX, tY, plate_v, x0, y0, z0, z0_film, vID, MCEvt, dz, temp_cov_matrix, evt_id):
        '''
        Reads global data obtained from MC truth data to create temporary Pi0 injector as FEDRA track with 10 segments.
        '''
        # print(tX, tY)
        # plate_v -= 5
        z0 =ss.GetPlate(plate_v).Z()
        # x0, y0, z0 = x0 * 1E+4 + 473000 - 14400 , y0 * 1E+4 - 158000 + 6100, ss.GetPlate(plate_v).Z() #idk what's going on here with the conversions, Fabio's doing
        t = ROOT.EdbTrackP()
        t.SetID(evt_id)
        t.SetTrack(evt_id)
        # t.SetTrack(MCEvt)
        t.SetX(x0)
        t.SetY(y0)
        t.SetZ(z0)
        t.SetPlate(plate_v) #Starting film determined by first sequence of hit films (>=2).
        t.SetTX(tX)
        t.SetTY(tY)
        t.SetFlag(-1)
        t.SetDZ(vID)
        t.SetP(1000)
        t.SetM(0.14)
        t.SetMC(MCEvt, evt_id)
        scancond.FillErrorsCov(tX, tY, temp_cov_matrix)
        nseg = int(10)
        for iseg in range(nseg):
            dx = (tX)*dz*iseg
            dy = (tY)*dz*iseg
            s_plate = (plate_v-1) + iseg
            if s_plate >= 60: continue
            seg = ROOT.EdbSegP()
            seg.SetID(evt_id)
            seg.SetX(x0 + dx)
            seg.SetY(y0 + dy)
            seg.SetPlate((plate_v) + iseg)
            seg.SetZ(z0 + dz*iseg)
            seg.SetTX(tX)
            seg.SetTY(tY)
            seg.SetP(1000)
            seg.SetFlag(-1)
            seg.SetMC(MCEvt, evt_id)
            seg.SetW(70)
            seg.SetPID(plate_v-1+iseg)
            seg.SetCOV(temp_cov_matrix)
            t.AddSegment(seg)

        t.SetCounters()
        t.SetW(70)
        t.SetSegmentsTrack(evt_id)
        t.FitTrackKFS(False, 3504)
        t.COV()
        t.SetTX(tX)
        t.SetTY(tY)
        t.SetX(x0)
        t.SetY(y0)
        return t

    def Trackcut(self, track):
        '''
        Applies a fiducial cut with large volume around the injector to reduce data/tracks to process.
        '''
        shift = 2000
        Xmin = track.GetSegmentFirst().X()-shift
        Xmax = track.GetSegmentFirst().X()+shift
        Ymin = track.GetSegmentFirst().Y()-shift
        Ymax = track.GetSegmentFirst().Y()+shift
        Zmin = track.GetSegmentFirst().Z()-shift
        return Xmin, Xmax, Ymin, Ymax, Zmin
        # return f"t.Y() > {Ymin} && t.Y() < {Ymax} && t.X() > {Xmin} && t.X() < {Xmax} && t.Z() >= {Zmin} && npl < 21"

    def TakeTracksArray(self, fname, trackcut):
        '''
        Make list of tracks found in fiducial volume.
        '''
        dproc = ROOT.EdbDataProc()
        ali = ROOT.EdbPVRec()
        scancond = ROOT.EdbScanCond()
        ali.SetScanCond(scancond)
        dproc.ReadTracksTree(ali, fname, trackcut)
        if not ali.eTracks:
            return []
        alitracks = ali.eTracks
        tracklist = []
        for i in range(alitracks.GetEntries()):
            tr = alitracks.At(i)
            newtr = ROOT.EdbTrackP()
            newtr.Copy(tr)
            tracklist.append(newtr)
        return tracklist

    def shower_reconstruction(self, GetParams=False):
        '''
        Applies the cone algorithm for defining a shower around an injector with set parameters.
        '''
        # print("Starting shower_reconstruction function.")
        params = library_test.SetShoweringParameters(
        filename="shower_parameters.txt",
        Radius=100,
        Angle=0.01,
        Impact = 50,
        Convergence = 1e6,
        NPlates = 20,
        NSegMin = 1,
        StartingPlate = 0,
        DebugLevel=1
        )

        Showers = []
        injector_list = library_test.TakeInjectorArray(injectorfile)
        break_index = 0
        inj_counter = 0
        results = []
        for injector_t in injector_list: #iterate over all injectors from all events
            # if injector_t.GetSegmentFirst().MCEvt() != 9815: continue
            trackfile = f"{brick_filepath}/b000021.0.0.{injector_t.GetSegmentFirst().MCEvt()-99}.trk.root"
            # print(injector_t.GetSegmentFirst().MCEvt())
            if not trackfile:
                print("Trk file not found, ", trackfile)
                continue
            Xmin, Xmax, Ymin, Ymax, Zmin = self.Trackcut(injector_t) #apply fiducial cut around injector

            trackcut = f"t.Y() > {Ymin} && t.Y() < {Ymax} && t.X() > {Xmin} && t.X() < {Xmax} && t.Z() >= {Zmin} && npl < 21"
            tracks = self.TakeTracksArray(trackfile, trackcut) #get all tracks found in fiducial volume
            if not tracks: continue
            Shower = []
            # print(f"Found injector {injector_t.ID()}")
            # print("Injector Track ID:", injector_t.ID(), ', Injector Seg ID:', injector_t.GetSegmentFirst().ID(), ', tX:', injector_t.TX(), ', tY:', injector_t.TY())
            Shower = library_test.Showering(injector_t, tracks, params, GetParams) #applies showering-cone method
            Showers.append(Shower) #save all showers
            # break_index += 1
            #if break_index >= 2: break

        #     results.append({
        #         "Eventnumber": injector_t.GetSegmentFirst().MCEvt(),
        #         "ntracks": len(Shower)
        #     })
        
        # df_results = pd.DataFrame(results)
        # df_results.to_csv(f"ShoweringTracks_{self.directory}.csv")

        # print(f"Showers reconstructed {len(Showers)}")
        if not GetParams:
            if args.inputfile:
                library_test.WriteShowers(Showers, fname=f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/b000021/ShowerRecLib/HTCoutput/showers.secondcuts_{self.directory}.root",  brick=current_brick, cellx=None, celly=None)
            else: 
                library_test.WriteShowers(Showers, fname=f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/b000021/ShowerRecLib/showers.secondcuts.root",  brick=current_brick, cellx=None, celly=None)

    def injectors_csv2fedra(self):
        '''
        Saves temporary Pi0 injectors as root files for further use. 
        '''
        # print("Starting injectors_csv2fedra function.")
        ali_inj = dproc.PVR()
        ali_inj.SetScanCond(scancond)

        def convert_injector(filepath):
            inj = pd.read_csv(filepath)
            injector_list = []
            for i, ((directory, event), group) in enumerate(inj.groupby(["dir", "Eventnumber"])):
                MCEvent = int((group["dir"].iloc[0]*100)+group["Eventnumber"].iloc[0])
                starting_film = int(group["starting_film"].iloc[0])
                if starting_film > 57:
                    continue
                injector = self.create_injector(group["tX"].iloc[0], group["tY"].iloc[0], starting_film, group["startX"].iloc[0], group["startY"].iloc[0], 
                                            group["startZ_coord"].iloc[0], group["startZ_film"].iloc[0], -999+i, MCEvent, 1315, temp_cov_matrix, -999+i)
                ali_inj.AddTrack(ROOT.EdbTrackP(injector))

        if args.inputfile: 
            MC_inj_filepath = args.inputfile
            convert_injector(MC_inj_filepath)
            injector_filename = f"{library_root}/ShowerRecLib/HTCoutput/b{string_brick}.Tracks.NoPure_{directory}.root"
        else:
            # for j in range(1,100):
            for j in range(1,2):
                MC_inj_filepath = f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/GlobalData/GlobalData_{j}.csv"
                if not os.path.exists(MC_inj_filepath):
                    print(f"whyyyyy, {j}")
                    continue
                convert_injector(MC_inj_filepath)
            injector_filename = f"{library_root}/ShowerRecLib/b{string_brick}.Tracks.NoPure_alldir.root"

        dproc.MakeTracksTree(ali_inj, injector_filename)
        print(f"Saved injectors to {injector_filename}. Yay")

if not args.inputfile: 
    directory=False
Pi0Showers = GetPi0Showers(directory)
Pi0Showers.injectors_csv2fedra() #converts the MC injectors, saved in csv files, to fedra tracks with 10 segments and saves in root file
Pi0Showers.shower_reconstruction() #reads injector root file and finds and saves showers for all events using cone method
print('-----done----')
print('Elapsed time: '+str((time.time()-start_time)/60.)+' mins')

