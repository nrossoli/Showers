#shower_library

# library_test/shower_library.py

from .header import *
from . import math_utilities
from .shower_class import Shower 
from typing import List, Dict, Any
from datetime import datetime

def TakeInjectorArray(fname):
    dproc = ROOT.EdbDataProc()
    ali = ROOT.EdbPVRec()
    scancond = ROOT.EdbScanCond()
    ali.SetScanCond(scancond)
    dproc.ReadTracksTree(ali, fname, "")
    tracklist = ali.eTracks
    return tracklist

def Trackcut(vertexfile):
    ######################################### VERTEXING PARAMETERS #########################################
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

    print('absolutepath+vertexfile', absolutepath+'/'+vertexfile)
    dproc.ReadVertexTree(vertexrec, absolutepath+'/'+vertexfile, "1")
    vtxarr = ali.eVTX
    print('prepared vertices:', len(vtxarr), 'starting vertex loop....')
    #############################################################################################################
    '''if len(vtxarr) != 1:
        X = []
        Y = []
        Z = []
        for vtx in vtxarr:
            X.append(vtx.X())
            Y.append(vtx.Y())
            Z.append(vtx.Z())
        X_cut = (max(X) + min(X)) / 2
        Y_cut = (max(Y) + min(Y)) / 2
        Z_cut = min(Z)
    else:
        for vtx in vtxarr: 
            X_cut = vtx.X()
            Y_cut = vtx.Y()
            Z_cut =vtx.Z()'''
    X = []
    Y = []
    Z = []
    for vtx in vtxarr:
        for itrk in range(vtx.N()):
            t = vtx.GetTrack(itrk)
            for iseg in range(t.N()):
                s = t.GetSegment(iseg)
                X.append(s.X())
                Y.append(s.Y())
                Z.append(s.Z())

    #if len(vtxarr)!=1 : trackcut = ROOT.TString("t.eX <= %f && t.eX >= %f && t.eY <= %f && t.eY >= %f && t.eZ >= %f && npl<50 && nseg<50" %(X_cut + 6000, X_cut - 6000, Y_cut + 6000, Y_cut - 6000, Z_cut))
    #if len(vtxarr) == 1: trackcut = ROOT.TString("t.eX <= %f && t.eX >= %f && t.eY <= %f && t.eY >= %f && t.eZ >= %f && npl<50 && nseg<50" %(X_cut + 5000, X_cut - 5000, Y_cut + 5000, Y_cut - 5000, Z_cut))
    trackcut = ROOT.TString("t.eX <= %f && t.eX >= %f && t.eY <= %f && t.eY >= %f && t.eZ >= %f && npl<50 && nseg>=2" %(max(X) + 100, min(X) - 100, max(Y) + 100, min(Y) - 100, min(Z)-100))
    return trackcut

def SetBrickParameters(brick, nplate=None, major=None, minor=None):
    """
    Sets brick identification parameters.
    Returns a tuple (_brick, _nplate, _major, _minor).
    """
    _brick = brick
    _nplate = nplate if nplate is not None else 0
    _major  = major  if major  is not None else 0
    _minor  = minor  if minor  is not None else 0

    return _brick, _nplate, _major, _minor

def SetShoweringParameters(filename="shower_parameters.txt", **kwargs):
    """
    Creates a dictionary of showering parameters.
    Only the ones that you want to modify must be passed,
    all the other ones will stay as default.

    Example:
        params = SetShoweringParameters(Radius = 100.0, Angle=0.05)
    """

    defaults = {
        #"nbrick": 143,
        #"cpcut": "",
        #"trkcut": "",
        #"firstsegment": 0,
        #"outdir": "..",
        #"EdbDebugLevel": 1,
        "Radius": 100.0,
        "Angle": 0.01,
        "Impact": 50,
        "Convergence": 500,
        "NPlates": 20,
        "NSegMin": 1,
        "StartingPlate": 3,
        "ConnectionDR": 80.0,
        "ConnectionDT": 0.016,
        "NPropagation": 3,
        "DebugLevel": 1,
        
    }

    #updates the parameters if not default ones
    params = {**defaults, **kwargs}

    print("\nShowering parameters set:")
    for k, v in params.items():
        print(f"  {k:15s} = {v}")
    print()

    #save parameters on a file
    with open(filename, "w") as f:
        f.write("------------------------------------------------------------\n")
        f.write(f"Run timestamp: {datetime.now()}\n")
        for k, v in params.items():
            f.write(f"{k:15s} = {v}\n")
        f.write("------------------------------------------------------------\n\n")
    print(f"Parameters saved in: {os.path.abspath(filename)}\n")

    return params


def IsLongTrack(test_track, NPlates, DebugLevel):
    if test_track.Npl() >= Nplates:
        if DebugLevel > 2: print(f"cutting track {test_track.ID()} because crosses {test_track.Npl()}, greater than Nplates parameter {Nplates}") 
        return False
    else: return True


def IsCloseToInjector(injector, test_track, StartingPlate, DebugLevel):
    if ROOT.TMath.Abs(injector.GetSegmentFirst().Plate()-test_track.GetSegmentFirst().Plate())<=3:
        if DebugLevel > 2: print(f"cutting track {test_track.ID()} because too close to injector track: track plate {test_track.GetSegmentFirst().Plate()}, injector plate {injector.GetSegmentFirst().Plate()}") 
        return False
    else: return True

'''
def IsInCylinder(injector, test_track, Angle, Radius, DebugLevel):

    # use this one only if you want to use a cone

    
    #General Function which returns True if the testing track is in a cylinder defined
    #by the injector track. In case of same starting Z position, a max distance cut (in Delta R)
    #of 20 microns is assumed (i.e. the cylinder is not totally closed at the start).
    #In case of Test Track == Injector the track has already been added.
    

    if DebugLevel > 3:
        print(f"IsInCylinder(test_track {test_track.ID()}, Injector {injector.ID()}, Radius {Radius}, Angle {Angle})")

    # cut tracks starting before the injector
    if injector.Z() > test_track.Z():
        return ROOT.kFALSE

    # coordinates and directions 
    x1 = ROOT.TVector3(
        injector.GetSegmentFirst().X(),
        injector.GetSegmentFirst().Y(),
        injector.GetSegmentFirst().Z()
    )
    x2 = ROOT.TVector3(
        test_track.GetSegmentFirst().X(),
        test_track.GetSegmentFirst().Y(),
        test_track.GetSegmentFirst().Z()
    )
    direction_x1 = ROOT.TVector3(injector.TX() * 1273, injector.TY() * 1273, 1273)

    # position difference vector
    u1 = x2 - x1 #to uncomment to use a cone

    #angle calculation between direction and difference
    direction_x1_norm = direction_x1.Mag() # to uncomment to use a cone
    #cosangle = direction_x1.Dot(u1) / (u1.Mag() * direction_x1_norm)
    #inclination = ROOT.TMath.ACos(cosangle)
    # This is the old version of angle calculation. It does not give the same results as in ROOT
    # when use TVector3.Angle(&TVector3). // For this IsInConeTube() we use therefore the ROOT calculation.
    inclination = u1.Angle(direction_x1) #use this and uncomment the previous direction_x1_norm and u1 if you want to use a cone instead of a cylinder 
    
    # --- if the two tracks have the same Z position ---
    if abs(injector.Z() - test_track.Z()) < 2.0:
        if injector.Z() == test_track.Z():
            if DebugLevel > 3:
                print("IsInConeTube(): Same Z position of TestingSegment and StartingSegment, set angle artificially to zero")
            inclination = 0.0

        if DebugLevel > 3:
            print("IsInConeTube(): Check for position distance for 20 microns if Testing Segment is in same Z as StartingSegment")
            print(
                f"IsInConeTube(): DeltaR_WithoutPropagation(injector, test_track) = "
                f"{math_utilities.dr(injector.GetSegmentFirst(), test_track.GetSegmentFirst())}"
            )

        if math_utilities.dr(injector.GetSegmentFirst(), test_track.GetSegmentFirst()) < 20:
            return ROOT.kTRUE
        else:
            return ROOT.kFALSE

    # --- verify if the track matches the angle parameter  ---
    if DebugLevel > 3:
        print(f"IsInConeTube(): Check if angle within Angle Parameter: Angle {Angle}, Angle Calcuated {inclination}")
    if inclination > Angle:
        if DebugLevel > 3:
            print(
                f"IsInConeTube(): Track does not match angle parameter {Angle}. Inclination {inclination}"
            )
        return ROOT.kFALSE

    # --- Check if the track is inside the cylinder ---
    TubeDistance = ((x2 - x1).Cross(direction_x1)).Mag() / direction_x1.Mag()

    if DebugLevel > 3:
        print(
            f"IsInConeTube(): Check if test track is inside the cylinder of radius {Radius}, "
            f"calculated {TubeDistance}"
        )

    if TubeDistance > Radius:
        if DebugLevel > 3:
            print(
                f"IsInConeTube(): test track is out of the cylinder. "
                f"Radius param {Radius}, calculated {TubeDistance}"
            )
        return ROOT.kFALSE

    if DebugLevel > 3:
        print(
            f"IsInConeTube(): test track is inside cylinder and matches parameters: "
            f"radius {Radius}, calculated {TubeDistance}, angle {Angle}, inclination {inclination}"
        )

    return ROOT.kTRUE
'''

def IsInCylinder(injector, test_track, Angle, Radius, DebugLevel):

    # this to use a cylinder

    if DebugLevel > 3:
        print(f"IsInCylinder(test_track {test_track.ID()}, Injector {injector.ID()}, Radius {Radius}, Angle {Angle})")

    if injector.Z() > test_track.Z():
        return ROOT.kFALSE

    x1 = ROOT.TVector3(
        injector.GetSegmentFirst().X(),
        injector.GetSegmentFirst().Y(),
        injector.GetSegmentFirst().Z()
    )
    x2 = ROOT.TVector3(
        test_track.GetSegmentFirst().X(),
        test_track.GetSegmentFirst().Y(),
        test_track.GetSegmentFirst().Z()
    )

    direction_x1 = ROOT.TVector3(injector.TX() * 1350, injector.TY() * 1350, 1350)
    direction_x2 = ROOT.TVector3(test_track.TX() * 1350, test_track.TY() * 1350, 1350)

    '''
    if abs(injector.Z() - test_track.Z()) < 2.0:
        if DebugLevel > 3:
            print("IsInCylinder(): Same Z position of TestingSegment and StartingSegment")

        #inclination = 0.0

        if DebugLevel > 3:
            print("IsInCylinder(): Check for position distance for 20 microns if Testing Segment is in same Z as StartingSegment")
            print(
                f"IsInCylinder(): DeltaR_WithoutPropagation(injector, test_track) = "
                f"{math_utilities.dr(injector.GetSegmentFirst(), test_track.GetSegmentFirst())}"
            )

        if math_utilities.dr(injector.GetSegmentFirst(), test_track.GetSegmentFirst()) < 20:
            return ROOT.kTRUE
        else:
            return ROOT.kFALSE
    '''
    TubeDistance = ((x2 - x1).Cross(direction_x1)).Mag() / direction_x1.Mag()

    # in cylinder
    if DebugLevel > 3:
        print(
            f"IsInCylinder(): Check if test track is inside the cylinder of radius {Radius}, "
            f"calculated {TubeDistance}"
        )

    if TubeDistance > Radius:
        if DebugLevel > 3:
            print(
                f"IsInCylinder(): test track is OUT of the cylinder. "
                f"Radius param {Radius}, calculated {TubeDistance}"
            )
        return ROOT.kFALSE

    if DebugLevel > 3:
        print(
            f"IsInCylinder(): test track is INSIDE cylinder: "
            f"radius {Radius}, calculated {TubeDistance}"
        )
    
    # matches angle
    inclination = direction_x1.Angle(direction_x2)
    # valid only for small angles
    # inclination = ROOT.TMath.Sqrt((test_track.TX()-injector.TX())**2 + (test_track.TY()-injector.TY())**2) 
    if DebugLevel > 3:
        print(
            f"IsInCylinder(): Check if angle within Angle Parameter: Angle {Angle}, Angle Calcuated {inclination}"
        )

    if inclination > Angle:
        if DebugLevel > 3:
            print(
                f"IsInCylinder(): Track DOES NOT match angle parameter. Inclination {inclination} > Angle {Angle}"
            )
        return ROOT.kFALSE

    else:
        if DebugLevel > 3:
            print(
                f"IsInCylinder(): Track matches angle parameter also: IS IN CYLINDER. "
                f"Inclination {inclination} <= Angle {Angle}"
            )

            print(
                f"IsInCylinder(): test track IS INSIDE cylinder and MATCHES angular parameters: "
                f"calculated radius {TubeDistance} <= radius par {Radius}; inclination {inclination} <= angle {Angle}"
            )

        return ROOT.kTRUE


def IsImpact (injector, test_track, Impact, DebugLevel):
    a, b, c = injector.TX(), injector.TY(), 1
    a1, b1, c1 = test_track.TX(), test_track.TY(), 1
    det = pow(a*b1 - b*a1, 2) + pow(b*c1 - c*b1, 2) + pow(c*a1 - a*c1, 2)
    inj_xvec = ROOT.TVector3(injector.GetSegmentFirst().X(), injector.GetSegmentFirst().Y(), injector.GetSegmentFirst().Z())
    shw_xvec = ROOT.TVector3(test_track.GetSegmentFirst().X(), test_track.GetSegmentFirst().Y(), test_track.GetSegmentFirst().Z())
    dx = inj_xvec - shw_xvec
    ez = 1/math.sqrt(1+pow(injector.TX(), 2)+pow(injector.TY(), 2))
    ex = injector.TX()*ez
    ey = injector.TY()*ez
    inj_evec = ROOT.TVector3(ex, ey, ez) #injector track versor

    if det == 0:
        calculated_imp = dx.Cross(inj_evec).Mag()
    else:
        det2 = dx.X()*(b*c1 - c*b1) + dx.Y()*(c*a1 - a*c1) + dx.Z()*(a*b1 - b*a1)
        calculated_imp = abs(det2 / math.sqrt(det))

    '''if det == 0:
        if DebugLevel > 3:
            print("IsImpact(): tracks are parallel (det=0)")
        return kFALSE'''    
    #if det==0: return dx.Cross(inj_evec).Mag()
    #det2 = dx.X()*(b*c1-c*b1) + dx.Y()*(c*a1-a*c1) + dx.Z()*(a*b1-b*a1)
    #calculated_imp = math.fabs(det2/math.sqrt(det))

    if DebugLevel > 3:
        print(
            f"IsImpact(): Check if test track matches the impact {Impact}, "
            f"calculated {calculated_imp}"
        )

    if calculated_imp > Impact:
        if DebugLevel > 3:
            print(
                f"IsImpact(): test track does not match the impact. "
                f"Impact param {Impact}, calculated {calculated_imp}"
            )
        return ROOT.kFALSE

    if calculated_imp <= Impact:
        if DebugLevel > 3:
            print(
                f"IsImpact(): test track matches the impact "
                f"Impact param {Impact}, calculated {calculated_imp}"
            )
        return ROOT.kTRUE



def IsConvergence(injector, test_track, Convergence, DebugLevel):
    calculated_conv = math_utilities.dr(test_track.GetSegmentFirst(), injector.GetSegmentFirst())

    if DebugLevel > 3:
        print(f"IsConvergence()    (test_track {test_track.ID()}, Injector {injector.ID()}, Convergence parameter {Convergence}, Calculated convergence {calculated_conv})")
    
    if calculated_conv > Convergence:
        if DebugLevel > 3:
             print(
                f"IsConvergence(): test track does not match the convergence. "
                f"Convergence param {Convergence}, calculated {calculated_conv}, rejected"
            )
        return ROOT.kFALSE
    
    if calculated_conv <= Convergence:
        if DebugLevel > 3:
             print(
                f"IsConvergence(): test track matches the convergence. "
                f"Convergence param {Convergence}, calculated {calculated_conv}, accepted"
            )
        return ROOT.kTRUE



def IsLongTrack(test_track, NPlates, DebugLevel):

    if DebugLevel > 3:
        print(
            f"IsLongTrack(): Check if test track matches the NPlates parameter {NPlates}, "
            f"track films crossed {test_track.Npl()}"
        ) 

    if test_track.Npl()>=NPlates:
        if DebugLevel > 3:
            print(
                f"IsLongTrack(): Test track plates {test_track.Npl()} >= NPlates parameter {NPlates}, discarded"
            ) 
        return ROOT.kFALSE

    if test_track.Npl()<NPlates:
        if DebugLevel > 3:
            print(
                f"IsLongTrack(): Test track plates {test_track.Npl()} < NPlates parameter {NPlates}, accepted"
            ) 
        return ROOT.kTRUE

def IsCloseToInjector(injector, test_track, StartingPlate, DebugLevel):
    distance = ROOT.TMath.Abs(injector.GetSegmentFirst().Plate()-test_track.GetSegmentFirst().Plate())

    if DebugLevel > 3:
        print(
            f"IsCloseToInjector(): Check if test track matches the StartingPlate parameter {StartingPlate}, "
            f"distance with the injector {distance}"
        ) 

    if distance <= StartingPlate:
        if DebugLevel > 3:
            print(
                f"IsCloseToInjector(): Test track plate - injector plate is {distance}, <= StartingPlate parameter {StartingPlate}, discarded"
            ) 
        return ROOT.kFALSE

    if distance > StartingPlate:
        if DebugLevel > 3:
            print(
                f"IsCloseToInjector(): Test track plate - injector plate is {distance}, > StartingPlate parameter {StartingPlate}, accepted"
            ) 
        return ROOT.kTRUE

def IsNSegMin(test_track, NSegMin, DebugLevel):

    if DebugLevel > 3:
        print(
            f"IsNSegMin(): Check if test track matches the NSegMin parameter {NSegMin}, "
            f"track nsegs {test_track.N()}"
        ) 

    if test_track.N() <= NSegMin:
        if DebugLevel > 3:
            print(
                f"IsNSegMin(): Test track segs {test_track.N()} <= NSegMin parameter {NSegMin}, discarded"
            ) 
        return ROOT.kFALSE

    if test_track.N() > NSegMin:
        if DebugLevel > 3:
            print(
                f"IsNSegMin(): Test track segs {test_track.N()} > NSegMin parameter {NSegMin}, accepted"
            ) 
        return ROOT.kTRUE

def SortByZ(shower_tracks):
    '''
    To sort the tracks in the shower array by Z,
    from the one closer to the injector to the furthest
    '''

    injector = shower_tracks[0]
    members = shower_tracks[1:]

    members_sorted = sorted(
        members,
        key=lambda tr: tr.GetSegmentFirst().Z()
    )

    return [injector] + members_sorted



def Showering(injector: ROOT.EdbTrackP, tracks: List[ROOT.EdbTrackP], params: Dict[str, Any]) -> List[ROOT.EdbTrackP]:

    """
    EM shower reconstruction algorithm:
      1) set the parameters
      2) verify if the tracks match the showering criteria
      3) makes and writes the shower list [injector track + members]
    """

    # --- reading the parameters (fallback to default) ---
    Angle         = params.get("Angle", None)
    Radius        = params.get("Radius", None)
    Impact        = params.get("Impact", None)
    Convergence   = params.get("Convergence", None)
    NPlates       = params.get("NPlates", None)
    NSegMin       = params.get("NSegMin", None)
    StartingPlate = params.get("StartingPlate", None)
    ConnectionDR  = params.get("ConnectionDR", None)
    ConnectionDT  = params.get("ConnectionDT", None)
    NPropagation  = params.get("NPropagation", None)
    DebugLevel    = int(params.get("DebugLevel", 1))

    print(
        f"Parameters read:\n"
        f"  Radius={Radius}, Angle={Angle}, Impact={Impact}, Convergence={Convergence},\n"
        f"  NPlates={NPlates},  NSegMin = {NSegMin}, StartingPlate={StartingPlate},\n"
        f"  ConnectionDR={ConnectionDR}, ConnectionDT={ConnectionDT}, NPropagation={NPropagation},\n"
        f"  DebugLevel={DebugLevel}\n"
    )

    # --- shower list ---
    Shower = []

    # always adding the injector
    Shower.append(injector)

    print(f"recostructing from injector")
    injector.PrintNice()

    for test_track in tracks:
        # skip to check the injector
        if (test_track.X() == injector.X() and test_track.Y() == injector.Y()):
            if DebugLevel > 4:
                print(f"skip the track because it is the injector \n"
                f"injector X {injector.X()}, test track X {test_track.X()}, injector Y {injector.Y()}, test track Y {test_track.Y()}")
            continue

        # parameters matching
        if not IsLongTrack(test_track, NPlates, DebugLevel):
            continue
        if not IsNSegMin(test_track, NSegMin, DebugLevel):
            continue
        if not IsCloseToInjector(injector, test_track, StartingPlate, DebugLevel):
            continue
        if not IsInCylinder(injector, test_track, Angle, Radius, DebugLevel):
            continue
        if not IsImpact(injector, test_track, Impact, DebugLevel):
            continue
        if not IsConvergence(injector, test_track, Convergence, DebugLevel):
            continue

        # (optional) propagation
        # if NPropagation is not None:
        #     if not FindPrecedingBTs():
        #         continue

        
        if DebugLevel > 4:
            print(
                f"Track {test_track.ID()} was added to the shower "
                f"generated by the injector {injector.ID()}"
            )

        Shower.append(test_track)

        '''if DebugLevel > 2:
            print(f"Showering()   printing shower generated by the injector")
            injector.PrintNice()
            for track in Shower:
                track.PrintNice()
            print(f"printed all {len(Shower)} tracks of the shower")
        
        print("Showering() Done")'''

    Shower = SortByZ(Shower)
    if DebugLevel >= 1:
        print(f"Showering()   printing shower generated by the injector having ID {injector.ID()}")
        #injector.PrintNice()
        for track in Shower:
            track.PrintNice()
        print(f"printed all {len(Shower)} tracks of the shower")
    
    print("Showering() Done")
    return Shower


def WriteShowers(showers, fname="showers.root", brick=None, cellx=None, celly=None):

    print(f"WriteShowers()    Writing all the reconstructed showers on the file {fname}")

    if brick is not None and cellx is not None and celly is not None:
        print(f"  → Brick: {brick}, Cell: ({cellx}, {celly})")
    elif brick is not None:
        print(f"  → Brick: {brick}")
    else:
        print("  → No brick or cell information provided")

    # ---------------------------------------
    # ROOT file opening
    # ---------------------------------------
    f = ROOT.TFile(fname, "RECREATE")
    tree = ROOT.TTree("showers", "showers")

    # ---------------------------------------
    # Main variables
    # ---------------------------------------
    shid     = array('i', [0])
    ntracks  = array('i', [0])
    sizeb    = array('i', [0])
    cell_x   = array('i', [cellx if cellx is not None else 999])
    cell_y   = array('i', [celly if celly is not None else 999])
    brickid  = array('i', [brick if brick is not None else 999])

    # Branches creation
    tree.Branch("shid", shid, "shid/I")
    tree.Branch("ntracks", ntracks, "ntracks/I")
    tree.Branch("sizeb", sizeb, "sizeb/I")
    tree.Branch("cell_x", cell_x, "cell_x/I")
    tree.Branch("cell_y", cell_y, "cell_y/I")
    tree.Branch("brick", brickid, "brick/I")

    # ---------------------------------------
    # TClonesArray creation
    # ---------------------------------------
    tracks   = ROOT.TClonesArray("EdbTrackP", 5000)
    segments = ROOT.TClonesArray("EdbSegP",   20000)

    tree.Branch("t", tracks)
    tree.Branch("s", segments)

    # ---------------------------------------
    # mapping tracks -> segs (? maybe not needed but it works)
    # ---------------------------------------
    track_firstseg = array('i', [0] * 5000)
    track_nseg     = array('i', [0] * 5000)

    tree.Branch("track_firstseg", track_firstseg, "track_firstseg[ntracks]/I")
    tree.Branch("track_nseg",     track_nseg,     "track_nseg[ntracks]/I")

    # ---------------------------------------
    # Loop over all the showers
    # ---------------------------------------
    for idx, shower in enumerate(showers):

        shid[0]    = idx
        ntracks[0] = len(shower)
        total_segments = 0

        # reset TClonesArray
        tracks.Clear("C")
        segments.Clear("C")

        seg_index = 0

        # looping on shower tracks
        for it, trk in enumerate(shower):

            # ========== track copy ==========
            newtrk = tracks.ConstructedAt(it)
            newtrk.Copy(trk)
            newtrk.ForceCOV(trk.COV())

            # ========== map saving ==========
            track_firstseg[it] = seg_index
            track_nseg[it]     = trk.N()

            # ========== seg copy ==========
            for iseg in range(trk.N()):
                s = trk.GetSegment(iseg)

                newseg = segments.ConstructedAt(seg_index)
                newseg.Copy(s)
                newseg.ForceCOV(s.COV())

                seg_index += 1
                total_segments += 1

        sizeb[0] = total_segments
        tree.Fill()

    # ---------------------------------------
    # File writing
    # ---------------------------------------
    tree.Write()
    f.Close()

    print(f"WriteShowers() → written {len(showers)} showers to {fname}")


def ReadShowers(filename="showers.root"):
    """
    Reads a ROOT file created by WriteShowers() e returns,
    for each shower, the list of tracks (EdbTrackP) with their segments (EdbSegP).

    Returns:
        showers_list = [
            [EdbTrackP, EdbTrackP, ...],   # shower 0
            [EdbTrackP, ...],             # shower 1
            ...
        ]
    """

    print(f"ReadShowers()    Reading showers from {filename}")

    f = ROOT.TFile.Open(filename)
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open file {filename}")

    tree = f.Get("showers")
    if not tree:
        raise RuntimeError("Tree 'showers' not found in file!")

    shid    = array('i', [0])
    ntracks = array('i', [0])
    sizeb   = array('i', [0])   

    tree.SetBranchAddress("shid",    shid)
    tree.SetBranchAddress("ntracks", ntracks)
    tree.SetBranchAddress("sizeb",   sizeb)

    tracks_array = ROOT.TClonesArray("EdbTrackP")
    tree.SetBranchAddress("t", tracks_array)

    
    # TClones with segs (not needed they are already in the track object)
    # segments_array   = ROOT.TClonesArray("EdbSegP")
    # track_firstseg   = array('i', [0]*2000)
    # track_nseg       = array('i', [0]*2000)
    # tree.SetBranchAddress("s", segments_array)
    # tree.SetBranchAddress("track_firstseg", track_firstseg)
    # tree.SetBranchAddress("track_nseg",     track_nseg)

    showers_out = []

    nentries = tree.GetEntries()
    print(f"ReadShowers()    Found {nentries} showers")

    for ientry in range(nentries):
        tree.GetEntry(ientry)

        nsh = ntracks[0]
        shower_tracks = []

        for it in range(nsh):
            trk_original = tracks_array.At(it)
            if not trk_original:
                continue

            # copy of the track, segments are inside track object
            newtrk = ROOT.EdbTrackP(trk_original)
            #newtrk.ForceCOV(trk_original.COV())

            shower_tracks.append(newtrk)

        showers_out.append(shower_tracks)

    f.Close()
    print("ReadShowers()    Done.")
    return showers_out


def ReadShowers(filename="showers.root"):
    """
    Reads a ROOT file created by WriteShowers() e returns,
    for each shower, the list of tracks (EdbTrackP) with their segments (EdbSegP).

    Returns:
        showers_list = [
            [EdbTrackP, EdbTrackP, ...],   # shower 0
            [EdbTrackP, ...],             # shower 1
            ...
        ]
    """

    print(f"ReadShowers()    Reading showers from {filename}")

    f = ROOT.TFile.Open(filename)
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open file {filename}")

    tree = f.Get("showers")
    if not tree:
        raise RuntimeError("Tree 'showers' not found in file!")

    shid    = array('i', [0])
    ntracks = array('i', [0])
    sizeb   = array('i', [0])   

    tree.SetBranchAddress("shid",    shid)
    tree.SetBranchAddress("ntracks", ntracks)
    tree.SetBranchAddress("sizeb",   sizeb)

    tracks_array = ROOT.TClonesArray("EdbTrackP")
    tree.SetBranchAddress("t", tracks_array)

    showers_out = []

    nentries = tree.GetEntries()
    print(f"ReadShowers()    Found {nentries} showers")

    for ientry in range(nentries):
        tree.GetEntry(ientry)

        nsh = ntracks[0]
        shower_tracks = []

        for it in range(nsh):
            trk_original = tracks_array.At(it)
            if not trk_original:
                continue

            # copy of the track, segments are inside track object
            newtrk = ROOT.EdbTrackP(trk_original)
            #newtrk.ForceCOV(trk_original.COV())

            shower_tracks.append(newtrk)

        showers_out.append(shower_tracks)

    f.Close()
    print("ReadShowers()    Done.")
    return showers_out


'''
def ReadShowers(filename="showers.root", cut = ""):
    """
    Reads a ROOT file created by WriteShowers() e returns,
    for each shower, the list of tracks (EdbTrackP) with their segments (EdbSegP).

    Returns a Shower Object
    
    cut es: "sizeb > 60 && ntracks > 1"

    returns: Shower Object
    """

    print(f"ReadShowers()    Reading showers from {filename}")

    f = ROOT.TFile.Open(filename)
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot open file {filename}")

    tree = f.Get("showers")
    if not tree:
        raise RuntimeError("Tree 'showers' not found in file!")

    # --- branches ---
    shid    = array('i', [0])
    ntracks = array('i', [0])
    sizeb   = array('i', [0])

    tree.SetBranchAddress("shid",    shid)
    tree.SetBranchAddress("ntracks", ntracks)
    tree.SetBranchAddress("sizeb",   sizeb)

    tracks_array = ROOT.TClonesArray("EdbTrackP")
    tree.SetBranchAddress("t", tracks_array)

    #cut
    entry_list = None
    if cut:
        print(f"ReadShowers()    Applying cut: {cut}")
        tree.Draw(">>elist", cut, "entrylist")
        entry_list = ROOT.gDirectory.Get("elist")
        tree.SetEntryList(entry_list)

        nentries = entry_list.GetN()
    else:
        nentries = tree.GetEntries()

    print(f"ReadShowers()    Selected {nentries} showers of total {tree.GetEntries()}")

    showers_out = []

    # loop
    for i in range(nentries):

        if entry_list:
            entry = tree.GetEntryNumber(i)
            tree.GetEntry(entry)
        else:
            tree.GetEntry(i)

        nsh = ntracks[0]
        shower_tracks = []

        for it in range(nsh):
            trk_original = tracks_array.At(it)
            if not trk_original:
                continue

            newtrk = ROOT.EdbTrackP(trk_original)
            shower_tracks.append(newtrk)

        # shower object
        sh = Shower(shid[0], shower_tracks)
        showers_out.append(sh)

    f.Close()
    print("ReadShowers()    Done.")

    return showers_out

    '''
