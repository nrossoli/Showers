import sys
import os

# ------------------------------------------------------------------
# 1) CAMBIA DIRECTORY PRIMA DI IMPORTARE LA LIBRERIA
# ------------------------------------------------------------------
original_dir = os.getcwd()
os.chdir("/")        # directory pulita, senza file .root

# ------------------------------------------------------------------
# 2) Aggiungi la libreria al PYTHONPATH
# ------------------------------------------------------------------
library_dir = "/eos/experiment/sndlhc/users/nrossoli"    # <-- tua home dove c’è library_test
sys.path.insert(0, library_dir)

# ------------------------------------------------------------------
# 3) IMPORTA LA LIBRERIA (che importa ROOT e fedrarootlogon)
# ------------------------------------------------------------------
import library_test

# Torna nella directory originale
os.chdir(original_dir)

print(">> Libreria importata correttamente!")


##########################################
ROOT = library_test.ROOT
##########################################

vertexpath = os.getcwd()
brick_folder = os.path.basename(os.getcwd())
string_brick = brick_folder[-2:]
current_brick = int(string_brick)
vertexfile = f"{brick_folder}.0.0.0.vtx.root"
trackfile = f"{brick_folder}.0.0.0.trk.root"
#injectorfile = 'ShowerRec/b'+string_brick+'.Tracks.NoPure.root'
injectorfile = 'b'+string_brick+'.Tracks.NoPure.root'
injectorvertexfile = 'ShowerRec/b'+string_brick+'.Vertex.NoPure.root'

def shower_reconstruction():
    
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

    #wanna reconstructed only evt == 1001 now just to test
    Showers = []

    injector_list = library_test.TakeInjectorArray(injectorfile)
    tracks = library_test.TakeInjectorArray(trackfile)

    '''for injector_t in injector_list:
        if injector_t.GetSegmentFirst().MCEvt()==1001 or injector_t.GetSegmentFirst().MCEvt()==1019:
            Shower = []
            print(f"Found injector having evt {injector_t.GetSegmentFirst().MCEvt()}")
            print("Injector Track ID:", injector_t.ID(), 'Injector Seg ID:', injector_t.GetSegmentFirst().ID(), 'Basetrack Plate', injector_t.GetSegmentFirst().Plate())
            Shower = library_test.Showering(injector_t, tracks, params)
            Showers.append(Shower)
            break
    '''
    break_index = 0
    for injector_t in injector_list:
        Shower = []
        print(f"Found injector having evt {injector_t.GetSegmentFirst().MCEvt()}")
        print("Injector Track ID:", injector_t.ID(), 'Injector Seg ID:', injector_t.GetSegmentFirst().ID(), 'Basetrack Plate', injector_t.GetSegmentFirst().Plate())
        Shower = library_test.Showering(injector_t, tracks, params)
        Showers.append(Shower)
        break_index += 1
        #if break_index > 0: break
    
    print(f"Showers reconstructed {len(Showers)}")
    library_test.WriteShowers(Showers, fname="showers.root",  brick=current_brick, cellx=None, celly=None)

shower_reconstruction()
