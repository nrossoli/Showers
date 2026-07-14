#math_utilities 

from .header import *

#---------------------------------------------------
#   FUNCTIONS FOR TRACK CALCULATIONS
#---------------------------------------------------


#s1 is the starting segment, s2 is the testing segment
def dr(s1, s2):
    if s1.Z() == s2.Z():
        return ROOT.TMath.Sqrt((s1.X() - s2.X())**2 + (s1.Y() - s2.Y())**2)
    zorig = s1.Z()
    s1.PropagateTo(s2.Z())
    dR = ROOT.TMath.Sqrt((s1.X() - s2.X())**2 + (s1.Y() - s2.Y())**2)
    s1.PropagateTo(zorig)
    return dR

def Impact (injector, test_track = None, test_seg = None, mode = 'TRACK'):
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Impact(): mode='TRACK' but test_track=None")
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
            return calculated_imp
        else:
            det2 = dx.X()*(b*c1 - c*b1) + dx.Y()*(c*a1 - a*c1) + dx.Z()*(a*b1 - b*a1)
            calculated_imp = abs(det2 / math.sqrt(det))
        return calculated_imp
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Impact(): mode='SEG' but test_seg=None")
        a, b, c = injector.TX(), injector.TY(), 1
        a1, b1, c1 = test_seg.TX(), test_seg.TY(), 1
        det = pow(a*b1 - b*a1, 2) + pow(b*c1 - c*b1, 2) + pow(c*a1 - a*c1, 2)
        inj_xvec = ROOT.TVector3(injector.GetSegmentFirst().X(), injector.GetSegmentFirst().Y(), injector.GetSegmentFirst().Z())
        shw_xvec = ROOT.TVector3(test_seg.X(), test_seg.Y(), test_seg.Z())
        dx = inj_xvec - shw_xvec
        ez = 1/math.sqrt(1+pow(injector.TX(), 2)+pow(injector.TY(), 2))
        ex = injector.TX()*ez
        ey = injector.TY()*ez
        inj_evec = ROOT.TVector3(ex, ey, ez) #injector track versor
        if det == 0:
            calculated_imp = dx.Cross(inj_evec).Mag()
            return calculated_imp
        else:
            det2 = dx.X()*(b*c1 - c*b1) + dx.Y()*(c*a1 - a*c1) + dx.Z()*(a*b1 - b*a1)
            calculated_imp = abs(det2 / math.sqrt(det))
        return calculated_imp    
    else:
        raise ValueError("Impact(): mode must be 'TRACK' or 'SEG'")

def Convergence(injector, test_track = None, test_seg = None, mode = 'TRACK'):
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Angle(): mode='TRACK' but test_track=None")
        seg = test_track.GetSegmentFirst()
        calculated_conv = dr(seg, injector.GetSegmentFirst())
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Angle(): mode='SEG' but test_seg=None")
        calculated_conv = dr(test_seg, injector.GetSegmentFirst())    
    else:
        raise ValueError("Angle(): mode must be 'TRACK' or 'SEG'")
    #if DebugLevel > 3:
    #    print(f"IsConvergence()    (test_track {test_track.ID()}, Injector {injector.ID()})")
    return calculated_conv

def Radius(injector, test_track = None, test_seg = None, mode = 'TRACK'):
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Angle(): mode='TRACK' but test_track=None")
        seg = test_track.GetSegmentFirst()
        x_cor = injector.GetSegmentFirst().X() + (seg.Z()-injector.GetSegmentFirst().Z())*injector.TX()
        y_cor = injector.GetSegmentFirst().Y() + (seg.Z()-injector.GetSegmentFirst().Z())*injector.TY()
        radius = ROOT.TMath.Sqrt((seg.X() - x_cor)*(seg.X() - x_cor)+(seg.Y() - y_cor)*(seg.Y() - y_cor))
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Angle(): mode='SEG' but test_seg=None")
        x_cor = injector.GetSegmentFirst().X() + (test_seg.Z()-injector.GetSegmentFirst().Z())*injector.TX()
        y_cor = injector.GetSegmentFirst().Y() + (test_seg.Z()-injector.GetSegmentFirst().Z())*injector.TY()
        radius = ROOT.TMath.Sqrt((test_seg.X() - x_cor)*(test_seg.X() - x_cor)+(test_seg.Y() - y_cor)*(test_seg.Y() - y_cor))
    else:
        raise ValueError("Angle(): mode must be 'TRACK' or 'SEG'")
    return radius

'''
def Angle(inj, test_track = None, test_seg = None, mode = 'TRACK'):
    #good way to calculate angular dist for small angles
    injTX = inj.TX()
    injTY = inj.TY()
    injZ = inj.GetSegmentFirst().Z()
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Angle(): mode='TRACK' but test_track=None")
        if abs(injZ - test_track.Z())<2.0: angle = 0.0
        else:
            ttx = test_track.TX()
            tty = test_track.TY()
            angle = ROOT.TMath.Sqrt((ttx-injTX)**2 + (tty-injTY)**2)
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Angle(): mode='SEG' but test_seg=None")
        if abs(injZ - test_seg.Z())<2.0: angle = 0.0
        else:
            stx = test_seg.TX()
            sty = test_seg.TY()
            angle = ROOT.TMath.Sqrt((stx-injTX)**2 + (sty-injTY)**2)
    else:
        raise ValueError("Angle(): mode must be 'TRACK' or 'SEG'")
    return angle
'''

def Angle(inj, test_track=None, test_seg=None, mode='TRACK'):
    # general angular distance between direction vectors
    injTX = inj.TX()
    injTY = inj.TY()
    v_inj = ROOT.TVector3(injTX, injTY, 1).Unit()
    injZ = inj.GetSegmentFirst().Z()
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Angle(): mode='TRACK' but test_track=None")
        #if abs(injZ - test_track.Z()) < 2.0:
        #    angle =  0.0
        
        ttx = test_track.TX()
        tty = test_track.TY()
        v_obj = ROOT.TVector3(ttx, tty, 1).Unit()
        angle = v_inj.Angle(v_obj)
        # valid only for small angles
        # angle = ROOT.TMath.Sqrt((ttx-injTX)**2 + (tty-injTY)**2) 
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Angle(): mode='SEG' but test_seg=None")
        #if abs(injZ - test_seg.Z()) < 2.0:
        #    angle = 0.0
        
        stx = test_seg.TX()
        sty = test_seg.TY()
        v_obj = ROOT.TVector3(stx, sty, 1).Unit()
        angle = v_inj.Angle(v_obj)
        # valid only for small angles
        # angle = ROOT.TMath.Sqrt((stx-injTX)**2 + (sty-injTY)**2) 
    else:
        raise ValueError("Angle(): mode must be 'TRACK' or 'SEG'")
    return angle

def ConeAngle(inj, test_track = None, test_seg = None, mode = 'TRACK'):
    #coneangle
    x1 = ROOT.TVector3(inj.GetSegmentFirst().X(),inj.GetSegmentFirst().Y(),inj.GetSegmentFirst().Z())
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Angle(): mode='TRACK' but test_track=None")
        seg = test_track.GetSegmentFirst()
        x2 = ROOT.TVector3(seg.X(), seg.Y(), seg.Z())
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Angle(): mode='SEG' but test_seg=None")
        x2 = ROOT.TVector3(test_seg.X(), test_seg.Y(), test_seg.Z())
    else:
        raise ValueError("Angle(): mode must be 'TRACK' or 'SEG'")
    direction_x1 = ROOT.TVector3(inj.TX()*1350,inj.TY()*1350,1350)
    u1=x2-x1
    #direction_x1_norm= direction_x1.Mag()
    if inj.GetSegmentFirst().Z()==x2.Z(): angle = 0.0
    else: angle=u1.Angle(direction_x1)
    return angle

def Angle2D(inj, test_track = None, test_seg = None, mode = 'TRACK'):
    x1 = ROOT.TVector2(inj.X(), inj.Y())
    if mode.upper() == 'TRACK':
        if test_track is None:
            raise ValueError("Angle2D(): mode='TRACK' but test_track=None")
        seg = test_track.GetSegmentFirst()
        x2 = ROOT.TVector2(seg.X(), seg.Y())
    elif mode.upper() == 'SEG':
        if test_seg is None:
            raise ValueError("Angle2D(): mode='SEG' but test_seg=None")
        x2 = ROOT.TVector2(test_seg.X(), test_seg.Y())
    else:
        raise ValueError("Angle2D(): mode must be 'TRACK' or 'SEG'")
    direction_x1 = ROOT.TVector2(inj.TX(), inj.TY())  # Direzione della traccia dell'iniettore
    u1 = x2 - x1 
    if u1.Mod() == 0: return 0 
    angle = u1.DeltaPhi(direction_x1)
    return ROOT.TMath.Abs(angle) 

def Spherocity(vecs, injector):
    '''
    vecs must be the list having the cos(phi) and sin(phi)
    of all the tracks or segments of the shower
    -----> do this in the main script
    -----> vecs.append([np.cos(track.Phi()), np.sin(track.Phi())])
    -----> vecs.append([np.cos(seg.Phi()), np.sin(seg.Phi())])
    ''' 
    ref_angle = (np.cos(injector.Phi()), np.sin(injector.Phi()))
    norm = np.pi**2/4.
    vectorial_product = np.abs((np.cross(vecs, ref_angle)))
    num = sum(vectorial_product)
    denom = np.sum(np.linalg.norm(vecs, axis=1))
    return norm*(num/denom)**2
    
def MeanCos2(angles, injector):
    '''
    angles must be the list having phi
    of all the tracks or segments of the shower
    -----> do this in the main script
    -----> angles.append(track.Phi())
    -----> angles.append(seg.Phi())
    ''' 
    angles = np.array(angles)
    cos_diff = np.cos(angles-injector.Phi())
    cos_squared = cos_diff**2
    cos_squared_mean = np.mean(cos_squared)
    return cos_squared_mean


