import os.path
import time
from array import array
import ROOT
import numpy as np
import fedrarootlogon
from ctypes import c_int
import re
from datetime import date

today = date.today().strftime('%d%m%y')
start_time = time.time()

def WhichElectronTrack(tracksarr):
    True_eTrack = None
    MostEnergetic_eSeg = None
    First_eSeg = None
    max_segments = 0
    max_energy = 0
    #print('type tracksarr', type(tracksarr))
    for e_track in tracksarr:
        nsegs = e_track.N()  
        electron_count = 0  
        MaxEnergy_InTrack = 0  
        MostEnergetic_eSeg_InTrack = None  
        First_eSeg_InTrack = None

        for iseg in range(nsegs):
            seg = e_track.GetSegment(iseg)  
            if seg.MCTrack() == 1:
                electron_count += 1 
                First_eSeg_InTrack = seg
                energy = seg.P() 
                if energy > MaxEnergy_InTrack:
                    MaxEnergy_InTrack = energy
                    MostEnergetic_eSeg_InTrack = seg

        if electron_count > max_segments:
            max_segments = electron_count
            max_energy = MaxEnergy_InTrack
            True_eTrack = e_track
            MostEnergetic_eSeg = MostEnergetic_eSeg_InTrack
            First_eSeg = First_eSeg_InTrack
        elif electron_count == max_segments and MaxEnergy_InTrack > max_energy:
            max_energy = MaxEnergy_InTrack
            True_eTrack = e_track
            MostEnergetic_eSeg = MostEnergetic_eSeg_InTrack
            First_eSeg = First_eSeg_InTrack

    return True_eTrack, MostEnergetic_eSeg, First_eSeg

def WhichElectronSeg(track):
    eseg = None
    etrack = None
    for iseg in range(track.N()):
        if track.GetSegment(iseg).MCTrack() == 1:
            eseg = track.GetSegment(iseg)
            etrack = track
            break
    if eseg is not None:
        #print ('track ', track.ID(), ' eseg ', eseg.ID())
        return eseg, etrack
    else:
        #print('track ', track.ID(), ' has no eseg ')
        return None, None

from_plate = 60
zmin = -77585.00
zmax = 0

absolutepath = os.getcwd()
parent_path = os.path.dirname(absolutepath)
current_folder =  os.path.basename(parent_path) #refers to from_xxx_to_xxx folder
brick_folder = os.path.basename(absolutepath)
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
start, end = map(int, re.findall(r'\d+', current_folder))
#print(start)  # first mc event of the folder from_xxx_to_xxx
#print(end)    # last event

#selected_vertices = f"../../../vertex_nue_b21_en.root"
vertexfile = f"{brick_folder}.0.0.0.vtx.root"
trackfile = f"{brick_folder}.0.0.0.trk.root"
setfile = f"{brick_folder}.0.0.0.set.root"
print('Analyzing brick:', string_brick)

path = '/eos/home-n/nrossoli/nuecc_muon_Euniform_RUN1/'+brick_folder+'/'+current_folder+'/'+brick_folder
out_name = f'/b{string_brick}.Tracks.h.NoPure.root'
out_name_vertex = f'/b{string_brick}.Vertex.h.NoPure.root'
#out_name_tracks = f"/{brick_folder}.0.0.0.trk.root"
out_dir = path+'/ShowerRecLib'

dproc = ROOT.EdbDataProc()
dproc2 = ROOT.EdbDataProc()

gAli = dproc.PVR()
scancond = ROOT.EdbScanCond()
scancond.SetSigma0(0.5,0.5,0.0025,0.0025)
scancond.SetDegrad(5)
gAli.SetScanCond(scancond)
vertexrec = ROOT.EdbVertexRec()
vertexrec.SetPVRec(gAli)
vertexrec.eDZmax=3000.
vertexrec.eProbMin=0.001
vertexrec.eImpMax=3.5
vertexrec.eUseMom=False
vertexrec.eUseSegPar=False
vertexrec.eQualityMode=0

vertextot = ROOT.EdbPVRec()
vtx_cut = f'n>2&&flag==0&&vz>{zmin}&&vz<{zmax}'

def AddToDict(dictionary, var):
    if var in dictionary:
        dictionary[var] += 1
    else:
        dictionary[var] = 1

rec_vtx = 0
nu_vtx = 0
print('will loop from ', start, 'to', end)
for i in range(start-1, end+1):
    vtx_file = path+f"/b0000{string_brick}.0.0.{i+1}.vtx.root"
    print("opening file: ", vtx_file)
    if not os.path.isfile(vtx_file):
        print("Vertex file not found, ", vtx_file)
        continue
    dproc.ReadVertexTree(vertexrec, vtx_file, vtx_cut)
    rec_vtx +=1
    
for vtx in gAli.eVTX:
    DictFlag = {}
    DictMoth = {}
    for itrk in range(vtx.N()):
        track = vtx.GetTrack(itrk)
        nseg = track.N()
        for iseg in range(nseg):
            seg = track.GetSegment(iseg)
            signal = seg.Flag()
            mother = seg.Aid(0)
            AddToDict(DictFlag, signal)
            AddToDict(DictMoth, mother)
    if max(DictFlag, key=DictFlag.get) == 1 and max(DictMoth, key=DictMoth.get) == 0:
        vertextot.AddVertex(vtx)
        nu_vtx+=1

print('Total nu vertices opened', nu_vtx)
vertices = vertextot.eVTX

##START ANALYSIS
### VERTICES LOOP ###
#trackstot = ROOT.TObjArray()
SelectedVertices = ROOT.TObjArray()
SelectedTracks = ROOT.TObjArray()
VertexList = []
breaker = 0

for ivtx, vtx in enumerate(vertices):

    breaker += 1
    IsLeptonInVtx = False
    IsPureLeptonInVtx = False

    ntrks = vtx.N()
    print('analizing vtx', vtx.ID(),
          'event id', vtx.GetTrack(0).GetSegmentFirst().MCEvt())

    eTrackInVertex = []

    for itrack in range(ntrks):
        track = vtx.GetTrack(itrack)
        track.SetDZ(vtx.ID())

        eseg, etrack = WhichElectronSeg(track)
        if eseg is not None:
            eTrackInVertex.append(etrack)

    # debug
    for t in eTrackInVertex:
        print('vertex', vtx.ID(),
              'event id', t.GetSegmentFirst().MCEvt(),
              'trackN', vtx.N(),
              'etrack', t.ID(),
              'etrackinVertexlen', len(eTrackInVertex))

    if len(eTrackInVertex) == 0:
        print(f'Skipping vtx {vtx.ID()}, event id {vtx.GetTrack(0).GetSegmentFirst().MCEvt()} because no etrack in vertex')
        continue

    True_eTrack, MostEnergetic_eSeg, First_eSeg = WhichElectronTrack(eTrackInVertex)

    eseg_counter = 0
    for iseg in range(True_eTrack.N()):
        seg = True_eTrack.GetSegment(iseg)
        if seg.MCTrack() == 1:
            eseg_counter += 1

    if True_eTrack.GetSegmentFirst().Plate() >= 60:
        print('skipping track', True_eTrack.ID(),
              'cause brick end', True_eTrack.GetSegmentFirst().Plate(),
              'vtx, event', vtx.ID(),
              True_eTrack.GetSegmentFirst().MCEvt())
        continue

    True_eTrack.SetDZ(vtx.ID())
    True_eTrack.SetFlag(2)

    Event = True_eTrack.GetSegmentFirst().MCEvt()

    for itrack in range(ntrks):
        track = vtx.GetTrack(itrack)
        SelectedTracks.Add(track)

        if track.ID() == True_eTrack.ID():
            print(f'Writing etrack {track.ID()} with Flag=2')
        else:
            print(f'Writing track {track.ID()}')

    SelectedVertices.Add(vtx)
    print(f'Written vtx {vtx.ID()}, event {Event}, because found etrack {True_eTrack.ID()}')

if not os.path.exists(absolutepath + '/ShowerRecLib'):
    os.makedirs(absolutepath + '/ShowerRecLib')
    print('Folder output created')

dproc.MakeVertexTree(SelectedVertices, out_dir+out_name_vertex)
dproc.MakeTracksTree(SelectedTracks, 0.0, 0.0, out_dir+out_name)

print('-----done----')
print('Elapsed time: '+str((time.time()-start_time)/60.)+' mins')
