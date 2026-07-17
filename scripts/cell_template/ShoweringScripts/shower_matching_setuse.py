##### SHOWER MATCHING IN REAL DATA #######
#SHOWER VERTEX MATCHING ON MONTECARLO

import sys
import os
import numpy as np
from datetime import date
import time
import numpy as np
import re

library_root = "/eos/home-f/falicant"
sys.path.insert(0, library_root)

import library_test
from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT

print(">> Libreria library_test correctly imported!")

run = 4
brick = 22
vertexpath = os.getcwd()
brick_folder = os.path.basename(os.getcwd())
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
cell_folder = os.path.basename(os.path.dirname(vertexpath))
numbers = re.findall(r'\d+', cell_folder)  
current_cell_x = int(numbers[0])  
current_cell_y = int(numbers[1])
position_file = f"/eos/home-n/nrossoli/bricks.28_11/RUN{run}/b{brick:06}/candidates_inclined_10Feb2026.txt"
injectorvertexfile = f"ShowerRec/b{string_brick}.Vertex.10Feb2026.useset.root"
trackfile = f"{brick_folder}.0.0.0.trk.root"
setfile = f"{brick_folder}.0.0.0.set.root"

print('Analyzing brick', current_brick)

today = date.today().strftime('%d%m%y')
start_time = time.time()

####### CELL FORMAT #########################################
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
##############################################################

############### CREATE INJECTOR ##############################
def make_injectors_cross(xv, yv, zv, plate_v, x_bar, y_bar, z_bar, vID, MCEvt, dz=1315, r_rad=0.008, mode='nosmear', add_diagonals=True):
    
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
        seeds = [] #declaration because i want to try only intermediate points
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
############################################################################################

###################################### FOR TRACKS ARRAY AND CUTS ##########################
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
###################################################################################################

######################################## CUTS FOR THE RECONSTRUCTION ##############################
def read_cut_for_vtx(filename, x, y, z, tol=1e-2):
    """
    Find vertices (vx, vy, vz)
    compatible with (x, y, z) within a tlerance.
    """

    with open(filename, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue

            if line.startswith("vtx"):
                try:
                    values_part = line.split(":", 1)[1]
                    items = values_part.split(",")

                    data = {}
                    for it in items:
                        key, value = it.strip().split("=")
                        data[key] = float(value)

                    # match sulle coordinate
                    if (
                        abs(data["vx"] - x) < tol and
                        abs(data["vy"] - y) < tol and
                        abs(data["vz"] - z) < tol
                    ):
                        return (
                            int(data["plate"]),
                            data["Xmin"], data["Xmax"],
                            data["Ymin"], data["Ymax"]
                        )

                except Exception as e:
                    print(f"Errore parsing line:\n{line}\n{e}")
                    return None

    print(f"⚠ Nessun cut trovato per vertice ({x}, {y}, {z})")
    return None
##################################################################################################


############################ SHW RECONSTRUCTION ##################################################
def shower_reconstruction(injector_list):
    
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

    #injector_list = library_test.TakeInjectorArray(injectorfile)
    cuts_file = "ShowerRec/cuts_log_10Feb2026.txt"
    cuts_cache = {} 
    tracks_cache = {} 


    for injector_t in injector_list:
        vtxid = int(injector_t.DZ())  

        if vtxid not in cuts_cache:
            cuts_cache[vtxid] = read_cut_for_vtx(cuts_file, injector_t.X(), injector_t.Y(), injector_t.Z())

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
    library_test.WriteShowers(Showers, fname="showers.matching.10Feb2026.setuse.root",  brick=current_brick, cellx=current_cell_x, celly=current_cell_x)
##########################################################################################################################################


#################################################### MATCHING ###########################################################################
def shower_matching(sh_pos):
    ## read scanset ##
    set_file = ROOT.TFile.Open(setfile)
    scanset = set_file.Get("set")
    connectors = []
    for sh in sh_pos:
        x_bar = sh[0]
        y_bar = sh[1]
        plate_bar = sh[2]
        z_bar = scanset.Zlayer(int(plate_bar), 0)
        print('>>>>>>> WATCH HERE', 'plate_bar, z_bar', plate_bar, z_bar)
        #z_bar = plate_bar * 1350 - 75000
        #if breaker >= 1: continue
        #breaker += 1
        
        mcevent = -999
        print('shower', x_bar, y_bar, z_bar, plate_bar, 'cell', current_cell_x, current_cell_y)
        vcut = ""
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

        dproc.ReadVertexTree(vertexrec, injectorvertexfile, vcut)
        vtxarr = ali.eVTX
        print('prepared vertices:', len(vtxarr), 'starting vertex loop....')
        #############################################################################################################

        for vtx in vtxarr:
            xv, yv, zv = vtx.X(), vtx.Y(), vtx.Z()
            vID = vtx.ID()
            plates = []
            for i in range(vtx.N()):
                t = vtx.GetTrack(i)
                plates.append(t.GetSegmentFirst().Plate())
            plate_v = min(plates)
            #connector = make_injector(xv, yv, zv, plate_v, x_bar, y_bar, z_bar, vID, mcevent, dz = 1350)
            conn_list = make_injectors_cross(xv, yv, zv, plate_v, x_bar, y_bar, z_bar, vID, mcevent, dz = 1315, r_rad=0.008, mode = 'nosmear', add_diagonals=False)
            connectors.extend(conn_list)

    print (len(connectors))
    for c in connectors:
        print(c.ID(), c.X(), c.Y(), c.Z(), c.TX(), c.TY(), c.N(), c.GetSegmentFirst().Plate(), c.DZ(), c.MCEvt())
    shower_reconstruction(connectors)
################################################################################################################################################à
################################################# MAKE LIST OF CELLS FROM THE CANDIDATES TXT #####################################################################
sh_pos = []

with open(position_file, "r") as f:
    for line in f:
        line = line.strip()
        if not line or line.startswith("*") or line.startswith("cell"):
            continue
        parts = [p.strip() for p in line.split("*")]
        cell = int(parts[0])
        cellx, celly = cell_converter(cell)
        if cellx*10 != current_cell_x or celly*10 != current_cell_y:
            continue
        plate = int(parts[3])
        x = float(parts[4])
        y = float(parts[5])        
        sh_pos.append((x, y, plate))

#print(sh_pos)
#########################################################################################################################################
print('sh_pos', len(sh_pos))
shower_matching(sh_pos)
print('-----done----')
print('Elapsed time: '+str((time.time()-start_time)/60.)+' mins')

