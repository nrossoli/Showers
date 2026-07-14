import sys
import os

# Directory corrente dello script
this_dir = os.path.dirname(__file__)

# Risali di due livelli:
# b000011/analysis_test.py  -> ..
# library_test/             -> ..
# /eos/home-n/nrossoli      <--- QUESTO SERVE
library_root = os.path.abspath(os.path.join(this_dir, "..", ".."))

sys.path.insert(0, library_root)

import library_test
from library_test.shower_class import Shower
from library_test import shower_library
from library_test import math_utilities
ROOT = library_test.ROOT
print(">> Libreria library_test importata correttamente!")
import rootUtils as ut

#--------------------------------------------
#             ANALYSIS TESTA
#--------------------------------------------

radius_parameter = 200
theta_paramterer = 0.02
dTheta_parameter = 0.02
dR_parameter = 100

max_energy_bin = 3000
max_sizeb_bin = 3000
max_fasersizeb_bin = 1000

radius_bin = (200, 0, radius_parameter + 0.5)
plate_bin = (61, -0.5, 60.5)
theta_bin = (200, 0.0, theta_paramterer + 0.05)
phi_bin = (316, 0.0, 3.16)
energy_bin = (3000, 0.0, max_energy_bin)
seg_energy_bin = (1600, 0, 800)
tracks_bin = (300, 0, 600)
imp_bin = (500, 0, 1000)
sizeb_bin = (3000, 0, max_sizeb_bin)
fasersizeb_bin = (1000, 0, max_fasersizeb_bin)
normalized_bin = (140, -0.2, 1.2)

def shower_analysis():

    outfile_shower = ROOT.TFile("test_showeranalysis.root", "RECREATE")

    h= {}
    ut.bookHist(h, 'sizeb', "shower bt number; sizeb", *sizeb_bin)
    ut.bookHist(h, 'ntrks', "shower ntrks number; ntrks", *tracks_bin)
    ut.bookHist(h, 'Fasersizeb',  "shower bt number at +- 3 plate from the maximum; sizeb", *fasersizeb_bin)
    ut.bookHist(h, 'ff', "nsegs/navaplates(60-track.firstseg.plate); ff", 22, 0, 1.05)
    ut.bookHist(h, 'nseg', "nseg per track; nseg", *plate_bin)
    ut.bookHist(h, 'npl', "npl per track; npl", *plate_bin)

    for f in ['_track', '_seg']:
        ut.bookHist(h, 'radius' + f, "radius (radius of any shower seg); r(micron)", *radius_bin)
        ut.bookHist(h, 'plate' + f, "PlateInj - Plate (Plate of any shower segments); PlateInj - Plate", *plate_bin)
        ut.bookHist(h, 'angle' + f, "angle (angle of any shower seg at injector plate); angle(rad)", *theta_bin)
        ut.bookHist(h, 'imp' + f, "imp (imp of any shower seg); imp(micron)", *radius_bin)
        ut.bookHist(h, 'imp_convergency' + f, "imp convergency (convergency radius of any shower seg at injector plate); imp_convergency(micron)", 500, 0, 1000)

    # Example: read showers from file
    showers = shower_library.ReadShowers("showers.root")

    # Convert raw showers (lists of tracks) into Shower objects
    Showers = []
    for shid, tracks in enumerate(showers):
        sh = Shower(shid=shid, tracks=tracks)
        Showers.append(sh)

    print(f"Loaded {len(Showers)} shower objects.")

    # Example: print sizeb
    for sh in Showers:
        inj = sh.injector
        sizeb = sh.Sizeb()
        ntrks = sh.NTracks()
        h['sizeb'].Fill(sizeb)
        h['ntrks'].Fill(ntrks)
        print(f"Shower {sh.ID()} sizeb = {sh.Sizeb()} injector = {sh.injector.ID()} injector segment = {sh.injector.GetSegmentFirst().ID()} mcevent = {sh.MCEvt()}")
        for itrk in range(ntrks):
            shid = sh.ID()
            t = sh.GetTrack(itrk)
            t_radius = sh.Radius(t, mode = 'TRACK')
            #print('t_radius is', t_radius)
            t_plate = t.GetSegmentFirst().Plate()-sh.GetStartingPlate()
            t_angle = sh.Angle(t, mode = 'TRACK')
            t_ff = sh.FillFactor(t, from_plate = 60)
            t_nseg = t.N()
            t_npl = t.Npl()
            sizeb = sh.Sizeb()
            t_imp = sh.Impact(t, mode = 'TRACK')
            t_conv = sh.Convergence(t, mode = 'TRACK')
            fl = '_track'
            h['radius'+fl].Fill(t_radius)
            h['plate'+fl].Fill(t_plate)
            h['nseg'].Fill(t_nseg)
            h['npl'].Fill(t_npl)
            h['angle'+fl].Fill(t_angle)
            h['ff'].Fill(t_ff)
            h['imp'+fl].Fill(t_imp)
            h['imp_convergency'+fl].Fill(t_conv)
            for iseg in range(t_nseg):
                s = t.GetSegment(iseg)
                #print('s is', s)
                s_radius = sh.Radius(seg = s, mode = 'SEG')
                #if s_radius > 100: print('s_radius', s_radius)
                s_plate = s.Plate()-sh.GetStartingPlate()
                if s_plate < 5: print('s_plate', s_plate)
                s_angle = sh.Angle(seg = s, mode = 'SEG')
                #if s_angle > 0.005: print('s_angle', s_angle)
                s_imp = sh.Impact(seg = s, mode = 'SEG')
                #if s_imp > 50: print('s_imp', s_imp)
                s_conv = sh.Convergence(seg = s, mode = 'SEG')
                fl = '_seg'
                h['radius'+fl].Fill(s_radius)
                h['plate'+fl].Fill(s_plate)
                h['angle'+fl].Fill(s_angle)
                h['imp'+fl].Fill(s_imp)
                h['imp_convergency'+fl].Fill(s_conv)

            #print('trid', t.ID(), 'itrk', itrk)
        
        #if sh.ID() > 0: break
    
    outfile_shower.cd()
    for _h in h.values():
        _h.Write()
    outfile_shower.Close()


shower_analysis()

