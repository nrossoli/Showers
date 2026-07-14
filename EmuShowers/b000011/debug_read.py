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
library_dir = "/eos/home-n/nrossoli"    # <-- tua home dove c’è library_test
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
showerfile = f"showers.root"
#injectorfile = 'ShowerRec/b'+string_brick+'.Tracks.NoPure.root'
injectorfile = 'b'+string_brick+'.Tracks.NoPure.root'
injectorvertexfile = 'ShowerRec/b'+string_brick+'.Vertex.NoPure.root'

showers = library_test.ReadShowers("showers.root")

print("Numero di sciami:", len(showers))

for i, sh in enumerate(showers):
    if i == 20:

        sizeb = 0

        print(f"Shower {i}, tracce = {len(sh)}")

        injector = sh[0]
        print("Injector track:", injector.ID(),
              "first segment:", injector.GetSegmentFirst().ID())

        for tr in sh:
            print("   track ID =", tr.ID(), "    segments =", tr.N())

            if tr.ID() == 4:
                for iseg in range(tr.N()):
                    s = tr.GetSegment(iseg)
                    print(f"    track ID =", tr.ID(), "    segment ID =", s.ID())

            for iseg in range(tr.N()):
                s = tr.GetSegment(iseg)
                sizeb += 1


        print("sizeb =", sizeb)



