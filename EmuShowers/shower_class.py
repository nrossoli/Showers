# shower_class.py

from .header import *
from . import math_utilities
from typing import List, Dict, Any
from datetime import datetime

class Shower:
    def __init__(self, shid, tracks):
        """
        shid : int
            ID dello shower (es. l'indice nello showers[]).
        tracks : list[EdbTrackP]
            Lista di tracce dello shower. tracks[0] è l'injector.
        """
        if not tracks or len(tracks) == 0:
            raise ValueError("Shower must contain at least one track.")

        self.shid = shid
        self.tracks = tracks

        # injector e members
        self.injector = tracks[0]
        self.members = tracks[1:]

        # quantita' derivate
        self.ntracks = len(tracks)
        self.nsegments = self._sizeb()

        

    # ----------------------------------------------------------
    # GETTERS
    # ----------------------------------------------------------

    def ID(self):
        """Return the shower ID."""
        return self.shid

    def MCEvt(self):
        """Return the shower MCEvt"""
        return self.injector.GetSegmentFirst().MCEvt()

    def GetStartingPlate(self):
        """Return shower starting plate """
        return self.injector.GetSegmentFirst().Plate()

    def GetStartingZ(self):
        """Return shower starting Z """
        return self.injector.GetSegmentFirst().Z()
    
    def GetInjector(self):
        return self.injector

    def GetTrack(self, i):
        """
        Return the track in the position i of the shower array.
        If i is out of range, returns None.
        """
        if 0 <= i < len(self.tracks):
            return self.tracks[i]
        print(f"[Shower {self.shid}] GetTrack(): index {i} out of range.")
        return None

    def GetTrackList(self):
        """Return the tracks in the shower as a list of EdbTrackP
            elemt [0] is the injector"""
        return self.tracks

    def NTracks(self):
        """ Return the number of tracks in the shower
            included the injector
        """
        return self.ntracks

    def Sizeb(self):
        """ Return the number of segments in the shower
            excluded the injector
        """
        return self.nsegments
    
    def Vertex(self):
        """ Return the vertex ID of the injector of the shower aka the vertex the shower is attached to 
            To apply this method be sure that the vertex is saved in the attribute DZ of the track first segment """
        return self.injector.GetSegmentFirst().DZ()

    def GetLastPlate(self):
        """
        Return the highest (maximum) plate number reached by the shower.
        """
        max_plate = None

        for tr in self.tracks:
            for i in range(tr.N()):
                seg_plate = tr.GetSegment(i).Plate()

                if max_plate is None or seg_plate > max_plate:
                    max_plate = seg_plate

        return max_plate

    def GetLastZ(self):
        """
        Return the highest Z value reached by the shower (max Z among all segments).
        """
        max_z = None

        for tr in self.tracks:
            for i in range(tr.N()):
                seg_z = tr.GetSegment(i).Z()

                if max_z is None or seg_z > max_z:
                    max_z = seg_z

        return max_z

    '''def GetXRange(self):
        # ------------------------------------------------
        # 
        # ------------------------------------------------
        xmin = min(xs) - 500
        xmax = max(xs) + 500
        ymin = min(ys) - 500
        ymax = max(ys) + 500

        print("Range X:", xmin, xmax)
        print("Range Y:", ymin, ymax)
    '''

    # doesn't work with every file
    def GetMCTrueEnergy(self, true_energy_file, tree_name = "vtx"):
        """
        Returns the true montecarlo energy for that event,
        true_energy_file is a file having the mcevent and electron energy
        """
        file = ROOT.TFile.Open(true_energy_file)
        tree = file.Get(tree_name)
        EventID = self.injector.GetSegmentFirst().MCEvt()
        TrueEnergy = 0
        for event in tree:
            HitEventID = event.evt
            if HitEventID == EventID:
                TrueEnergy = event.energy_lep
        file.Close()
        return TrueEnergy


    # ----------------------------------------------------------
    # INTERNAL COMPUTATION
    # ----------------------------------------------------------

    def _sizeb(self):
        return sum(tr.N() for tr in self.tracks if tr.ID() != self.injector.ID())


    # ----------------------------------------------------------
    # FUNCTIONS
    # ----------------------------------------------------------

    def SegmentInPlate(self, plate):
        """
        Return the number of segments of the shower that are in the given plate.
        Parameters:
            plate (int): the plate number (emulsion film index)  
        Returns:
            int: number of segments in that plate
        """
        count = 0

        for tr in self.tracks:
            if tr.ID() == self.injector.ID(): continue
            nseg = tr.N()
            for i in range(nseg):
                seg = tr.GetSegment(i)
                if seg.Plate() == plate:
                    count += 1

        return count

    def LongitudinalDepth(self, mode="Z"):
        """
        Return the longitudinal depth of the shower.
        Parameters:
            mode (str):
                "Z" -> depth in microns (maxZ - minZ)
                "Plate" -> depth in number of plates (maxPlate - minPlate)
        Returns:
            float or int: depth value
        """
        # Compute Z range and Plate range from segments
        Zs = []
        Plates = []

        for tr in self.tracks:
            if tr.ID() == self.injector.ID(): continue
            nseg = tr.N()
            for i in range(nseg):
                seg = tr.GetSegment(i)
                Zs.append(seg.Z())
                Plates.append(seg.Plate())

        if len(Zs) == 0:
            print("No segments in the list")
            return None

        minZ, maxZ = min(Zs), max(Zs)
        minPlate, maxPlate = min(Plates), max(Plates)

        # Depth in Z
        if mode.upper() == "Z":
            return abs(maxZ - minZ)

        # Depth in plates
        if mode.upper() == "PLATE":
            return abs(maxPlate - minPlate)

        # Wrong mode
        raise ValueError(
            f"LongitudinalDepth(): unknown mode '{mode}'. Use 'Z' or 'Plate'."
        )

    def Impact(self, track=None, seg=None, mode='TRACK'):
        """
        Return the minimum distance of the shower injector 
        with a track or a segment.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: impact value
        """
        mode = mode.upper()

        # TRACK mode
        if mode == "TRACK":
            if track is None:
                raise ValueError("Shower.Impact(): mode='TRACK' but track=None")
            return math_utilities.Impact(self.injector, test_track=track, mode='TRACK')

        # SEG mode
        if mode == "SEG":
            if seg is None:
                raise ValueError("Shower.Impact(): mode='SEG' but seg=None")
            return math_utilities.Impact(self.injector, test_seg=seg, mode='SEG')

        # Wrong mode
        raise ValueError(
            f"Shower.Impact(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )

    def Convergence(self, track=None, seg=None, mode='TRACK'):
        """
        Return the convergence of the shower injector 
        with a track or a segment.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: convergence value
        """
        mode = mode.upper()

        # TRACK mode
        if mode == "TRACK":
            if track is None:
                raise ValueError("Shower.Convergence(): mode='TRACK' but track=None")
            return math_utilities.Convergence(self.injector, test_track=track, mode='TRACK')

        # SEG mode
        if mode == "SEG":
            if seg is None:
                raise ValueError("Shower.Convergence(): mode='SEG' but seg=None")
            return math_utilities.Convergence(self.injector, test_seg=seg, mode='SEG')

        # Wrong mode
        raise ValueError(
            f"Shower.Convergence(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )
    
    def Radius(self, track=None, seg=None, mode='TRACK'):
        """
        Return the radius of the shower injector 
        with a track or a segment.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: Radius value
        """
        mode = mode.upper()

        # TRACK mode
        if mode == "TRACK":
            if track is None:
                raise ValueError("Shower.Radius(): mode='TRACK' but track=None")
            return math_utilities.Radius(self.injector, test_track=track, mode='TRACK')

        # SEG mode
        if mode == "SEG":
            if seg is None:
                raise ValueError("Shower.Radius(): mode='SEG' but seg=None")
            return math_utilities.Radius(self.injector, test_seg=seg, mode='SEG')

        # Wrong mode
        raise ValueError(
            f"Shower.Radius(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )


    def Angle2D(self, track=None, seg=None, mode='TRACK'):
        """
        Return the azimuthal angle of the shower injector 
        with a track or a segment.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: Angle2D value
        """
        mode = mode.upper()

        # TRACK mode
        if mode == "TRACK":
            if track is None:
                raise ValueError("Shower.Angle2D(): mode='TRACK' but track=None")
            return math_utilities.Angle2D(self.injector, test_track=track, mode='TRACK')

        # SEG mode
        if mode == "SEG":
            if seg is None:
                raise ValueError("Shower.Angle2D(): mode='SEG' but seg=None")
            return math_utilities.Angle2D(self.injector, test_seg=seg, mode='SEG')

        # Wrong mode
        raise ValueError(
            f"Shower.Angle2D(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )
    
    def Angle(self, track=None, seg=None, mode='TRACK'):

        """
        Return the inclination angle of the shower injector 
        with a track or a segment.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: Angle value
        """
        mode = mode.upper()

        # TRACK mode
        if mode == "TRACK":
            if track is None:
                raise ValueError("Shower.Angle(): mode='TRACK' but track=None")
            return math_utilities.Angle(self.injector, test_track=track, mode='TRACK')

        # SEG mode
        if mode == "SEG":
            if seg is None:
                raise ValueError("Shower.Angle(): mode='SEG' but seg=None")
            return math_utilities.Angle(self.injector, test_seg=seg, mode='SEG')

        # Wrong mode
        raise ValueError(
            f"Shower.Angle(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )


    def ConeAngle(self, track=None, seg=None, mode='TRACK'):
        """
        Return the cone angle of the shower injector 
        with a track or a segment.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: Angle value
        """
        mode = mode.upper()

        # TRACK mode
        if mode == "TRACK":
            if track is None:
                raise ValueError("Shower.ConeAngle(): mode='TRACK' but track=None")
            return math_utilities.ConeAngle(self.injector, test_track=track, mode='TRACK')

        # SEG mode
        if mode == "SEG":
            if seg is None:
                raise ValueError("Shower.ConeAngle(): mode='SEG' but seg=None")
            return math_utilities.ConeAngle(self.injector, test_seg=seg, mode='SEG')

        # Wrong mode
        raise ValueError(
            f"Shower.ConeAngle(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )


    def Spherocity(self, mode='TRACK'):
        """
        Return the spherocity of the shower tracks or segs.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: Spherocity value
        """
        mode = mode.upper()

        vecs = []

        #TRACK mode
        if mode == "TRACK":
            for t in self.tracks:
                if t.ID() == self.injector.ID(): continue
                vecs.append([np.cos(t.Phi()), np.sin(t.Phi())])
            return math_utilities.Spherocity(vecs, self.injector)

        #SEG mode
        if mode == "SEG":
            for t in self.tracks:
                if t.ID() == self.injector.ID(): continue
                nseg = t.N()
                for i in range(nseg):
                    seg = t.GetSegment(i)
                    vecs.append([np.cos(seg.Phi()), np.sin(seg.Phi())])
            return math_utilities.Spherocity(vecs, self.injector) 

        #Wrong mode
        raise ValueError(
            f"Shower.Spherocity(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        ) 
        
    def MeanCos2(self, mode='TRACK'):
        """
        Return the MeanCos2 of the shower tracks or segs.

        Parameters:
            track : EdbTrackP   (used if mode='TRACK')
            seg   : EdbSegP     (used if mode='SEG')
            mode  : 'TRACK' or 'SEG'

        Returns:
            float: MeanCos2 value
        """
        mode = mode.upper()

        angles = []

        #TRACK mode
        if mode == "TRACK":
            for t in self.tracks:
                if t.ID() == self.injector.ID(): continue
                angles.append(t.Phi())
            return math_utilities.MeanCos2(angles, self.injector)

        #SEG mode
        if mode == "SEG":
            for t in self.tracks:
                if t.ID() == self.injector.ID(): continue
                nseg = t.N()
                for i in range(nseg):
                    seg = t.GetSegment(i)
                    angles.append(seg.Phi())
            return math_utilities.MeanCos2(angles, self.injector) 

        #Wrong mode
        raise ValueError(
            f"Shower.MeanCos2(): unknown mode '{mode}'. Use 'TRACK' or 'SEG'."
        )
    
    def FillFactor(self, track, from_plate = 57):
        '''
        Calculates the fill factor of the tracks in the shower
        returns float: FillFactor
        '''
        track_plate = track.GetSegmentFirst().Plate()
        nseg = track.N()
        nava = from_plate - track_plate + 1
        FF = float(nseg)/float(nava)
        return FF

    def Purity(self):
        '''
        Calculates the purity of the shower as
        purity = sizeb(electron)/sizeb(total)
        electron track has seg.Flag()==1
        background track has seg.Flag()==0
        '''
        sizeb_e = 0
        sizeb_tot = 0
        for t in self.tracks:
            if t.ID() == self.injector.ID(): continue
            nseg = t.N()
            for i in range(nseg):
                s = t.GetSegment(i)
                if s.Flag()==1: sizeb_e += 1
                sizeb_tot +=1
        purity = sizeb_e/sizeb_tot
        return purity

    def GetShowerCore(self):
        
        #old way -- new way with the smooth still to update

        """
        Identify the core of the shower: the 7 plates centered on the plate
        with the maximum number of segments.

        Returns:
            dict with:
                - "core_plates": list of plates [Pmax-3 ... Pmax+3]
                - "central_plate": Pmax
                - "segments_per_plate": {plate: n_segments}
        """

        # Determine the full plate range of the shower
        first_plate = self.injector.GetSegmentFirst().Plate()
        last_plate  = self.GetLastPlate()

        # Build segment count per plate
        
        seg_per_plate = {}
        for pl in range(first_plate, last_plate + 1):
            seg_per_plate[pl] = self.SegmentInPlate(pl)

        
        # Find plate with maximum number of segments
        central_plate = max(seg_per_plate, key=lambda p: seg_per_plate[p])

        
        # Define core = central_plate ± 3
        core_plates = list(range(central_plate - 3, central_plate + 4))

        return {
            "core_plates": core_plates,
            "central_plate": central_plate,
            "segments_per_plate": seg_per_plate
        }

    def GetCoreSizeb(self):
        """
        Return the total number of segments contained in the shower core.
        The core is defined as ±3 plates around the plate with the maximum
        number of segments (7 plates total).

        Returns:
            int: number of segments in the core
        """
        core_info = self.FindShowerCore()
        core_plates = core_info["core_plates"]

        sizeb_core = 0
        for pl in core_plates:
            sizeb_core += self.SegmentInPlate(pl)

        return sizeb_core


    # ----------------------------------------------------------
    # DISPLAYING
    # ----------------------------------------------------------

    def Display2D(self, cut_func=None, ColorBackground=True, mode='XY'):
        '''
        Method to be called to draw the 2D of the shower:
        mode XY -> XY plane
        mode XZ -> XZ plane
        mode YZ -> YZ plane
        cut_func is a cut function that must be written and passed to the Display2D if you want to draw the shower with cuts
        ColorBackground if you want to color background tracks as red
        returns a canvas
        Example: 
        def cut(tr):
            return tr.ID() == 474
        c = shower.Display2D(cut_func = cut, ColorBackground=True, mode='XY')
        c.Draw()
        '''

        # ------------------------------------------------
        # 1) Collects the segments and applies the cut
        # ------------------------------------------------

        inj_segs, sig_segs, bg_segs = [], [], []
        xs_all, ys_all, zs_all = [], [], []

        for idx, tr in enumerate(self.tracks):

            # --- Applying the cut ---------------------
            if cut_func is not None and idx != 0:
                if not cut_func(tr):
                    continue
            # ----------------------------------------------------

            for i in range(tr.N()):
                seg = tr.GetSegment(i)
                x, y, z = seg.X(), seg.Y(), seg.Z()
                flag = seg.Flag()

                xs_all.append(x)
                ys_all.append(y)
                zs_all.append(z)

                if idx == 0:
                    inj_segs.append(seg)
                elif flag == 1:
                    sig_segs.append(seg)
                else:
                    bg_segs.append(seg)

        if not xs_all:
            print("Display2D(): Enpty shower after the cuts")
            return None


        # ------------------------------------------------
        # Set Axis Range
        # ------------------------------------------------
        if mode == "XY":
            xmin = min(xs_all) - 500
            xmax = max(xs_all) + 500
            ymin = min(ys_all) - 500
            ymax = max(ys_all) + 500
            xtitle, ytitle = "X(um)", "Y(um)"

        else:
            zmin = min(zs_all) - 3000
            zmax = max(zs_all) + 1000

            if mode == "XZ":
                xmin, xmax = zmin, zmax
                ymin = min(xs_all) - 500
                ymax = max(xs_all) + 500
                xtitle, ytitle = "Z(um)", "X(um)"

            elif mode == "YZ":
                xmin, xmax = zmin, zmax
                ymin = min(ys_all) - 500
                ymax = max(ys_all) + 500
                xtitle, ytitle = "Z(um)", "Y(um)"

            else:
                raise ValueError("mode must be 'XY', 'XZ', or 'YZ'")

        # ------------------------------------------------
        # 3) Create the frame and the canvas
        # ------------------------------------------------
        cname = f"c_sh_{self.ID()}_{mode}"
        c = ROOT.TCanvas(cname, cname, 900, 900)

        frame = ROOT.TH2F(
            f"Display2D_{mode}",
            f"Shower {self.ID()} ({mode});{xtitle};{ytitle}",
            200, xmin, xmax,
            200, ymin, ymax
        )
        frame.SetStats(0)
        frame.Draw("")

        # ------------------------------------------------
        # 4) Draws segments as lines (using ROOT.TLines) with 150 um of z lenght and calculting the x and y extremes of the seg with x +- dx where dx is tx*L. Same for y
        # ------------------------------------------------
        L = 150
        lines = []

        def draw_segment(seg, color, width=2):

            X = seg.X()
            Y = seg.Y()
            Z = seg.Z()
            TX = seg.TX()
            TY = seg.TY()

            X1 = X - TX * L
            Y1 = Y - TY * L
            Z1 = Z - L

            X2 = X + TX * L
            Y2 = Y + TY * L
            Z2 = Z + L

            if mode == "XY":
                p1 = (X1, Y1)
                p2 = (X2, Y2)
            elif mode == "XZ":
                p1 = (Z1, X1)
                p2 = (Z2, X2)
            elif mode == "YZ":
                p1 = (Z1, Y1)
                p2 = (Z2, Y2)

            line = ROOT.TLine(p1[0], p1[1], p2[0], p2[1])
            line.SetLineColor(color)
            line.SetLineWidth(width)
            line.Draw("SAME")
            lines.append(line)

        col_inj = ROOT.kGreen+2
        col_sig = ROOT.kBlue
        col_bg  = ROOT.kRed
        col_all = ROOT.kBlue

        #Draw the injector
        for seg in inj_segs:
            draw_segment(seg, col_inj, 3)

        #Draw signal and bkg
        if ColorBackground:
            for seg in sig_segs:
                draw_segment(seg, col_sig, 2)
            for seg in bg_segs:
                draw_segment(seg, col_bg, 2)
        else:
            for seg in sig_segs:
                draw_segment(seg, col_all, 2)
            for seg in bg_segs:
                draw_segment(seg, col_all, 2)

        # ------------------------------------------------
        # 5) Legend writing
        # ------------------------------------------------
        leg = ROOT.TLegend(0.70, 0.75, 0.88, 0.88)
        leg.AddEntry(0, "Injector", "l").SetLineColor(col_inj)

        if ColorBackground:
            leg.AddEntry(0, "Signal", "l").SetLineColor(col_sig)
            leg.AddEntry(0, "Background", "l").SetLineColor(col_bg)
        else:
            leg.AddEntry(0, "Shower segments", "l").SetLineColor(col_all)

        leg.Draw()

        c.Update()

        ############################## 
        #VERY IMPORTANT: 
        #append the objects to the canvas otherwise root deletes them while drawing and you see an empty canva
        ##############################
        c._lines = lines
        c._frame = frame
        c._leg = leg
        print("nsegs drawn", len(c._lines))
        return c

    ### definitive version to be used from terminal, with Z as principal axis

    def Display3D(self, cut_func=None, ColorBackground=True):
        '''
        #### USE THIS METHOD ONLY FROM TERMINAL TPolyLine3D is not compatible with SWAN ####
        Method to be called to draw the 3D display of the shower:
        cut_func is a cut function that must be written and passed to the Display3D if you want to draw the shower with cuts
        ColorBackground if you want to color background tracks as red
        returns a canvas
        Example: 
        def cut(tr):
            return tr.ID() == 474
        c = shower.Display3D(cut_func = cut, ColorBackground=True)
        c.Draw()
        '''
        # --------------------------
        # 1)Collecting segments and applying the cut
        # --------------------------
        inj_segs = []
        sig_segs = []
        bg_segs  = []

        for idx, tr in enumerate(self.tracks):
            
            #cut
            if cut_func is not None and idx != 0:
                if not cut_func(self, tr):
                    continue

            for i in range(tr.N()):
                seg = tr.GetSegment(i)

                if idx == 0:
                    inj_segs.append(seg)
                elif seg.Flag() == 1:
                    sig_segs.append(seg)
                else:
                    bg_segs.append(seg)

        if len(inj_segs + sig_segs + bg_segs) == 0:
            print("Display3D(): empty shower after cuts")
            return None

        # --------------------------
        # 2) Axis Range
        # --------------------------

        allXp = [s.Z() for s in inj_segs + sig_segs + bg_segs]
        allYp = [s.Y() for s in inj_segs + sig_segs + bg_segs]
        allZp = [s.X() for s in inj_segs + sig_segs + bg_segs]

        xmin, xmax = min(allXp), max(allXp)
        ymin, ymax = min(allYp), max(allYp)
        zmin, zmax = min(allZp), max(allZp)

        #margin
        dx = (xmax - xmin) * 0.3
        dy = (ymax - ymin) * 0.3
        dz = (zmax - zmin) * 0.3

        xmin -= dx; xmax += dx
        ymin -= dy; ymax += dy
        zmin -= dz; zmax += dz

        # --------------------------
        # 3) Create canvas and TH3F as frame
        # --------------------------
        cname = f"c_sh_{self.ID()}_3D"
        c = ROOT.TCanvas(cname, cname, 1000, 900)

        h = ROOT.TH3F("Display3D",
                    f"Shower {self.ID()} (3D);Z(um);Y(um);X(um)",
                    20, xmin, xmax,
                    20, ymin, ymax,
                    20, zmin, zmax)
        h.SetStats(0)
        h.Draw("BOX")     # <---- Need this to create a TView3D

        # --------------------------
        # 4) Function to create a TPolyLine3D starting from segments. The lebght along Z of the segment is fixed at L value
            #Note that I always choose the Z as principal axis so the coordinates are (Z,Y,X) not (X,Y,Z) for a better visualization
        # --------------------------
        L = 150

        def make_line(seg, color, width):

            X, Y, Z = seg.X(), seg.Y(), seg.Z()
            TX, TY  = seg.TX(), seg.TY()

            X1 = X - TX * L
            Y1 = Y - TY * L
            Z1 = Z - L

            X2 = X + TX * L
            Y2 = Y + TY * L
            Z2 = Z + L

            p1 = (Z1, Y1, X1)
            p2 = (Z2, Y2, X2)

            pl = ROOT.TPolyLine3D(2)
            pl.SetPoint(0, p1[0], p1[1], p1[2])
            pl.SetPoint(1, p2[0], p2[1], p2[2])
            pl.SetLineColor(color)
            pl.SetLineWidth(width)
            pl.Draw("SAME")
            return pl


        col_inj = ROOT.kGreen+2
        col_sig = ROOT.kBlue
        col_bg  = ROOT.kRed
        col_all = ROOT.kBlue

        # --------------------------
        # 6) Drawing segments
        # --------------------------
        lines = []

        # Injector
        for seg in inj_segs:
            lines.append(make_line(seg, col_inj, 3))

        # Signal and background
        if ColorBackground:
            for seg in sig_segs:
                lines.append(make_line(seg, col_sig, 2))
            for seg in bg_segs:
                lines.append(make_line(seg, col_bg, 2))
        else:
            for seg in sig_segs + bg_segs:
                lines.append(make_line(seg, col_all, 2))

        # --------------------------
        # 7) Drawing legend
        # --------------------------
        leg = ROOT.TLegend(0.70, 0.75, 0.88, 0.88)
        leg.AddEntry(lines[0], "Injector", "l")

        if ColorBackground:
            if len(sig_segs) > 0:
                leg.AddEntry(lines[len(inj_segs)], "Signal", "l")
            if len(bg_segs) > 0:
                leg.AddEntry(lines[len(inj_segs) + len(sig_segs)], "Background", "l")
        else:
            leg.AddEntry(lines[1], "Shower segments", "l")

        leg.Draw()

        ############################## 
        #VERY IMPORTANT: 
        #append the objects to the canvas otherwise root deletes them while drawing and you see an empty canva
        ##############################
        c._h     = h
        c._lines = lines
        c._leg   = leg

        c.Update()
        return c

    
    def Display3D_SWAN(self, cut_func=None, ColorBackground=True):
        '''
        #### USE THIS METHOD FROM SWAN to draw a 3D display of the shower ####
        Method to be called to draw the 3D display of the shower:
        cut_func is a cut function that must be written and passed to the Display3D_SWAN if you want to draw the shower with cuts
        ColorBackground if you want to color background tracks as red
        returns a canvas
        Example: 
        def cut(sh, tr):
            return tr.ID() == 474
        fig = Display3D_SWAN(cut_func = cut, ColorBackground=True)
        fig.show()
        '''
        import plotly.graph_objects as go
        # --------------------------
        # 1) Collect segments and applying the cut
        # --------------------------
        inj_lines = []
        sig_lines = []
        bg_lines  = []

        for idx, tr in enumerate(self.tracks):

            if cut_func is not None and idx != 0:
                if not cut_func(self, tr):
                    continue

            for i in range(tr.N()):
                seg = tr.GetSegment(i)

                X, Y, Z = seg.X(), seg.Y(), seg.Z()
                TX, TY  = seg.TX(), seg.TY()
                L = 150

                X1 = X - TX * L
                Y1 = Y - TY * L
                Z1 = Z - L

                X2 = X + TX * L
                Y2 = Y + TY * L
                Z2 = Z + L

                if idx == 0:
                    inj_lines.append((X1,Y1,Z1,X2,Y2,Z2,X,Y,Z))
                elif seg.Flag() == 1:
                    sig_lines.append((X1,Y1,Z1,X2,Y2,Z2,X,Y,Z))
                else:
                    bg_lines.append((X1,Y1,Z1,X2,Y2,Z2,X,Y,Z))

        if not (inj_lines or sig_lines or bg_lines):
            print("Display3D_SWAN(): empty shower after cuts")
            return None

        # ============================================================
        # 2) Function that creates a 3D trace (similat to ROOT.TLine) having HOOVER = CENTROID
        # ============================================================
        def make_trace(lines, color, name, width=3):
            if len(lines) == 0:
                return None

            xs = []; ys = []; zs = []
            hover = []

            for X1,Y1,Z1,X2,Y2,Z2,Xc,Yc,Zc in lines:

                # --- Rotating axis using Z as the main one ---
                p1 = (Z1, Y1, X1)
                p2 = (Z2, Y2, X2)
                pc = (Zc, Yc, Xc)

                # segments start (point 1)
                xs.append(p1[0])
                ys.append(p1[1])
                zs.append(p1[2])

                # Tooltip to write the segment centroid when you click it on the display
                hover.append(f"segment:<br>X={pc[2]:.1f}<br>Y={pc[1]:.1f}<br>Z={pc[0]:.1f}")

                # segments end (point 2)
                xs.append(p2[0])
                ys.append(p2[1])
                zs.append(p2[2])

                # No hover on the 2nd point
                hover.append("")

                # Separator
                xs.append(None)
                ys.append(None)
                zs.append(None)
                hover.append(None)

            return go.Scatter3d(
                x=xs, y=ys, z=zs,
                mode='lines',
                line=dict(color=color, width=width),
                name=name,
                hoverinfo='text',
                hovertext=hover
            )

        # --------------------------
        # 3) Create traces
        # --------------------------
        tr_inj = make_trace(inj_lines, 'green', 'Injector', width=4)

        if ColorBackground:
            tr_sig = make_trace(sig_lines, 'blue', 'Signal', width=3)
            tr_bg  = make_trace(bg_lines, 'red', 'Background', width=2)
        else:
            tr_sig = make_trace(sig_lines + bg_lines, 'blue', 'Shower', width=3)
            tr_bg = None

        traces = [t for t in [tr_inj, tr_sig, tr_bg] if t is not None]

        # --------------------------
        # 4) Set axis ranges
        # --------------------------
        plot_x = []; plot_y = []; plot_z = []

        for X1,Y1,Z1,X2,Y2,Z2,Xc,Yc,Zc in (inj_lines + sig_lines + bg_lines):
            plot_x += [Z1, Z2]
            plot_y += [Y1, Y2]
            plot_z += [X1, X2]

        margin_xy = 500
        margin_z = 1000
        x_min, x_max = min(plot_x)-margin_xy, max(plot_x)+margin_xy
        y_min, y_max = min(plot_y)-margin_xy, max(plot_y)+margin_xy
        z_min, z_max = min(plot_z)-margin_z, max(plot_z)+margin_z

        # --------------------------
        # 5) Layout
        # --------------------------
        fig = go.Figure(data=traces)
        
        fig.update_layout(
            title=f"Shower {self.ID()} - 3D Display (segment lines)",
            scene=dict(
                xaxis=dict(title='Z [µm]', range=[x_min, x_max],
                        showbackground=False, gridcolor='lightgrey'),
                yaxis=dict(title='Y [µm]', range=[y_min, y_max],
                        showbackground=False, gridcolor='lightgrey'),
                zaxis=dict(title='X [µm]', range=[z_min, z_max],
                        showbackground=False, gridcolor='lightgrey'),
                aspectmode='cube'
            ),
            height=800,
            width=900,
            showlegend=True
        )

        return fig

    def Display3D_Vertex_SWAN(self, cut_func=None, ColorBackground=True, vertex_file=None):
        '''
        #### USE THIS METHOD FROM SWAN to draw a 3D display of the shower with the vertex (if you want) ####
        Method to be called to draw the 3D display of the shower and the vertex in case there is:
        cut_func is a cut function that must be written and passed to the Display3D_SWAN if you want to draw the shower with cuts
        ColorBackground if you want to color background tracks as red
        vertex_file is the file where there is the vertex you took the injector from, the vertex ID in the file must be the same of injector.DZ()
        returns a canvas
        Example: 
        def cut(sh, tr):
            return tr.ID() == 474
        fig = Display3D_Vertex_SWAN(sh, cut_func = cut, ColorBackground=True, vertex_file = 'b000021.0.0.0.vtx.root')
        fig.show()
        '''
        import plotly.graph_objects as go
        # ============================================================
        # 1) Collect shower segments (injector, signal, background)
        # ============================================================
        inj_lines = []
        sig_lines = []
        bg_lines  = []

        for idx, tr in enumerate(self.tracks):

            # Apply cut on tracks (except injector)
            if cut_func is not None and idx != 0:
                if not cut_func(self, tr):
                    continue

            for i in range(tr.N()):
                seg = tr.GetSegment(i)

                X, Y, Z = seg.X(), seg.Y(), seg.Z()
                TX, TY  = seg.TX(), seg.TY()
                L = 150

                X1 = X - TX * L
                Y1 = Y - TY * L
                Z1 = Z - L

                X2 = X + TX * L
                Y2 = Y + TY * L
                Z2 = Z + L

                if idx == 0:
                    inj_lines.append((X1,Y1,Z1, X2,Y2,Z2, X,Y,Z))
                elif seg.Flag() == 1:
                    sig_lines.append((X1,Y1,Z1, X2,Y2,Z2, X,Y,Z))
                else:
                    bg_lines.append((X1,Y1,Z1, X2,Y2,Z2, X,Y,Z))

        if not (inj_lines or sig_lines or bg_lines):
            print("Display3D_SWAN(): empty shower after cuts")
            return None


        # ============================================================
        # 2) Load vertex + attached track segments 
        # ============================================================
        vtx_lines = []
        vtx_marker = None
        vertexrec = None
        dproc_v   = None
        ali_v     = None
        scancond_v = None

        if vertex_file is not None:

            print("Loading vertex from:", vertex_file)

            # FEDRA vertexing parameters
            DZmax = 3000.
            ProbMinV = 0.001
            ImpMax = 3.5
            UseMom = False
            UseSegPar = False
            QualityMode = 0
            gEDBDEBUGLEVEL = 0

            vertexrec = ROOT.EdbVertexRec()
            dproc_v   = ROOT.EdbDataProc()
            ali_v     = dproc_v.PVR()
            scancond_v= ROOT.EdbScanCond()
            ali_v.SetScanCond(scancond_v)

            vertexrec.SetPVRec(ali_v)
            vertexrec.eDZmax = DZmax
            vertexrec.eProbMin = ProbMinV
            vertexrec.eImpMax = ImpMax
            vertexrec.eUseMom = UseMom
            vertexrec.eUseSegPar = UseSegPar
            vertexrec.eQualityMode = QualityMode

            # Select the correct vertex
            vid = int(self.injector.DZ())
            taglio = f"vID=={vid}"
            print("Applying vertex cut:", taglio)

            dproc_v.ReadVertexTree(vertexrec, vertex_file, taglio)
            vtxarr = ali_v.eVTX

            if len(vtxarr) > 0:
                vtx = vtxarr.At(0)
                print(f"Vertex found: X={vtx.X():.1f} Y={vtx.Y():.1f} Z={vtx.Z():.1f}")

                # Save vertex marker information for Plotly
                VX, VY, VZ = vtx.X(), vtx.Y(), vtx.Z()
                # Axis rotation Z->X, Y->X, X->Y
                vtx_marker = (VZ, VX, VY)

                # Now extract vertex-attached tracks:
                ntrks = vtx.N()
                for itrk in range(ntrks):
                    tr = vtx.GetTrack(itrk)
                    # Avoid double-drawing the injector track
                    if tr.ID() == self.injector.ID():
                        continue

                    for i in range(tr.N()):
                        seg = tr.GetSegment(i)
                        X,Y,Z = seg.X(), seg.Y(), seg.Z()
                        TX,TY = seg.TX(), seg.TY()
                        L = 150

                        X1 = X - TX * L
                        Y1 = Y - TY * L
                        Z1 = Z - L

                        X2 = X + TX * L
                        Y2 = Y + TY * L
                        Z2 = Z + L

                        vtx_lines.append((X1,Y1,Z1, X2,Y2,Z2, X,Y,Z))

            else:
                print("No vertex found for", taglio)


        # ============================================================
        # 3) Function to construct Plotly 3D line traces
        # ============================================================
        def make_trace(lines, color, name, width=3):
            if len(lines) == 0:
                return None

            xs=[]; ys=[]; zs=[]
            hover=[]

            for X1,Y1,Z1,X2,Y2,Z2,Xc,Yc,Zc in lines:

                # Axis rotation
                # Desired mapping: Plotly = (Z, X, Y)
                p1 = (Z1, X1, Y1)
                p2 = (Z2, X2, Y2)
                pc = (Zc, Xc, Yc)

                '''p1 = (Z1, Y1, X1)
                p2 = (Z2, Y2, X2)
                pc = (Zc, Yc, Xc)'''

                # Start point
                xs.append(p1[0])
                ys.append(p1[1])
                zs.append(p1[2])
                hover.append(
                    f"X={pc[1]:.1f}<br>"      # physical X
                    f"Y={pc[2]:.1f}<br>"      # physical Y
                    f"Z={pc[0]:.1f}"          # physical Z
                )

                #hover.append(f"X={pc[2]:.1f}<br>Y={pc[1]:.1f}<br>Z={pc[0]:.1f}")

                # End point
                xs.append(p2[0])
                ys.append(p2[1])
                zs.append(p2[2])
                hover.append("")

                # Separator
                xs.append(None)
                ys.append(None)
                zs.append(None)
                hover.append(None)

            return go.Scatter3d(
                x=xs, y=ys, z=zs,
                mode='lines',
                line=dict(color=color, width=width),
                name=name,
                hoverinfo='text',
                hovertext=hover
            )

        # ============================================================
        # 4) Build traces for plotly (injector, signal, background, vertex tracks)
        # ============================================================
        tr_inj = make_trace(inj_lines, 'green', 'Injector', width=4)

        if ColorBackground:
            tr_sig = make_trace(sig_lines, 'blue', 'Signal', width=3)
            tr_bg  = make_trace(bg_lines,  'red',  'Background', width=2)
        else:
            tr_sig = make_trace(sig_lines + bg_lines, 'blue', 'Shower', width=3)
            tr_bg = None

        tr_vtx = make_trace(vtx_lines, 'orange', 'Vertex tracks', width=4)

        traces = [t for t in [tr_inj, tr_sig, tr_bg, tr_vtx] if t is not None]


        # ============================================================
        # 5) Marking the vertex with a dot
        # ============================================================
        if vtx_marker is not None:
            ZX, ZY, ZZ = vtx_marker
            traces.append(
                go.Scatter3d(
                    x=[ZX], y=[ZY], z=[ZZ],
                    mode='markers',
                    marker=dict(size=4, color='black'),
                    name='Vertex'
                )
            )


        # ============================================================
        # 6) Build axis ranges
        # ============================================================
        plot_x=[]; plot_y=[]; plot_z=[]
        for X1,Y1,Z1,X2,Y2,Z2,Xc,Yc,Zc in (inj_lines + sig_lines + bg_lines + vtx_lines):
            plot_x += [Z1, Z2]   # Plotly X = Z
            plot_y += [X1, X2]   # Plotly Y = X
            plot_z += [Y1, Y2]   # Plotly Z = Y
            
            '''
            plot_x += [Z1, Z2]
            plot_y += [Y1, Y2]
            plot_z += [X1, X2]
            '''

        margin_xy = 500
        margin_z = 1000
        x_min, x_max = min(plot_x)-2000, max(plot_x)+2000
        y_min, y_max = min(plot_y)-margin_xy, max(plot_y)+margin_xy
        z_min, z_max = min(plot_z)-margin_z, max(plot_z)+margin_z


        # ============================================================
        # 7) Layout and Camera buttons
        # ============================================================
        
        fig = go.Figure(data=traces)

        # default 3D camera
        cam_free = dict(
            eye=dict(x=1.8, y=-1.8, z=1.4),
            up=dict(x=0.0, y=0.0, z=+1.0)
        )

        # ZX
        cam_ZX = dict(
            eye=dict(x=0.0, y=0.0, z=3.0),
            up=dict(x=0.0, y=1.0, z=0.0)
        )

        #ZY
        cam_ZY = dict(
            eye=dict(x=0.0, y=-3.0, z=0.0),
            up=dict(x=0.0, y=0.0, z=1.0)
        )


        #XY
        cam_XY = dict(
            eye=dict(x=3.0, y=0.0, z=0.0),
            up=dict(x=0.0, y=0.0, z=1.0)
        )

        fig.update_layout(
            title=f"Shower {self.ID()} - 3D Display",
            height=880,
            width=1080,
            margin=dict(l=40, r=80, b=40, t=50),

            scene=dict(
                xaxis=dict(
                    title=dict(text='Z [µm]', font=dict(size=16)),
                    tickfont=dict(size=11),
                    gridcolor="lightgrey",
                    showbackground=False
                ),
                yaxis=dict(
                    title=dict(text='X [µm]', font=dict(size=16)),
                    tickfont=dict(size=11),
                    gridcolor="lightgrey",
                    showbackground=False
                ),
                zaxis=dict(
                    title=dict(text='Y [µm]', font=dict(size=16)),
                    tickfont=dict(size=11),
                    gridcolor="lightgrey",
                    showbackground=False
                ),
                aspectmode='cube',
                camera=cam_free
            ),

            showlegend=True,
            legend=dict(
                x=1.02,
                y=0.98,
                xanchor="left",
                yanchor="top",
                bgcolor="rgba(255,255,255,0.5)",
                bordercolor="rgba(0,0,0,0.3)",
                borderwidth=1
            ),

            # Buttons menu
            updatemenus=[
                dict(
                    type="buttons",
                    direction="down",
                    x=-0.03,
                    y=0.95,
                    pad=dict(r=0, t=0),
                    showactive=True,
                    buttons=[
                        dict(label="3D", method="relayout", args=[{"scene.camera": cam_free}]),
                        dict(label="ZX", method="relayout", args=[{"scene.camera": cam_ZX}]),
                        dict(label="ZY", method="relayout", args=[{"scene.camera": cam_ZY}]),
                        dict(label="XY", method="relayout", args=[{"scene.camera": cam_XY}]),
                    ]
                )
            ]
        )

        #don't know if it's actually needed to delete the c++ objects
        del vertexrec 
        del dproc_v 
        del ali_v    
        del scancond_v
        
        return fig


        '''
            def Display2D(self, ColorInjector = True, ColorBackground = False, mode = 'XY'):


            def Display3D(self, ColorInjector = True, ColorBackground = False, mode = ''):
            
        '''



        # ----------------------------------------------------------
        # REPRESENTATION
        # ----------------------------------------------------------

        def __repr__(self):
            return (f"<Shower ID={self.shid} injector={self.injector.ID()} "
                    f"tracks={self.ntracks} segments={self.nsegments}>")

