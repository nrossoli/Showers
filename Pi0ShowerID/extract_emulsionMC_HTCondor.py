
#!/usr/bin/env python3

import ROOT as r
import pandas as pd
import numpy as np
import argparse
import uproot
import matplotlib.pyplot as plt

eospath = "/eos/user/t/tismith/SWAN_projects/emulsion_EMshower_studies/HTCondor_output"

parser = argparse.ArgumentParser()
parser.add_argument('--inputfile', dest="inputfile", type=str, default=None, help='Input file from HTCondor')
#/eos/experiment/sndlhc/users/dancc/NUSIM/nue_inBrick21/98/sndLHC.Genie-TGeant4.root
args = parser.parse_args()

ch = r.TChain('cbmsim')
eos = "root://eosuser.cern.ch/"

path = args.inputfile
path_parts = path.split('/')
second_last_dir = path_parts[-2]
file_path = path + f"{second_last_dir}"
print(second_last_dir)
ch.Add(str(path))

class root2csv_HTCondor:
    """
    Extract nue MC events from root and save as csv. Both MCtracks and EmDetPoints are saved. 
    Visibility cut is applied. 
    """
    def __init__(self, directory):
        self.directory = directory 

    def extract_MCtracks(self, ch):
        data_dict = {}
        for N, event in enumerate(ch):
            data_points = {
                "start_pos": [], #start position of MC track
                "MotherID": [], #ID code of mother particle
                "TrackID": [], 
                "Eventnumber": [], 
                "px": [], 
                "py": [], 
                "pz": [], 
                # "Energy": [],
                # "tx": [],
                # "ty": [],
                "pdg_code": [], 
                # "ProcID": [],
                # "passes_viscut": []
            }

            for i, track in enumerate(event.MCTrack):
                data_points["pdg_code"].append(track.GetPdgCode())
                px, py, pz = track.GetPx(), track.GetPy(), track.GetPz()
                data_points["px"].append(px)
                data_points["py"].append(py)
                data_points["pz"].append(pz)
                # tx, ty = px/pz, py/pz
                # data_points["tx"].append(tx)
                # data_points["ty"].append(ty)
                # data_points["Energy"].append(track.GetEnergy())
                mother_id = track.GetMotherId()
                data_points["MotherID"].append(mother_id)
                data_points["Eventnumber"].append(N)
                # data_points["ProcID"].append(track.GetProcID())
                data_points["start_pos"].append([track.GetStartX(), track.GetStartY(), track.GetStartZ()])
                data_points["TrackID"].append(i)
                # viscut = self.visibility_cuts(track, tx, ty)
                # data_points["passes_viscut"].append(viscut)

            if not len(data_dict):
                for key in data_points:
                    data_dict[key] = data_points[key]
            for key in data_points:
                data_dict[key] += data_points[key]

        return data_dict

    def EventLoop(self, ch):
        data_dict = {}
        start, end = 0, ch.GetEntries()

        for N in range(start, end):
            ch.GetEntry(N)
            # if N % 100 == 0:
            #     print(f"Event {N}")

            signal = self.extractData_emDetPoints(ch, N)

            if not len(data_dict):
                for key in signal:
                    data_dict[key] = signal[key]
            for key in signal:
                data_dict[key] += signal[key]

        return data_dict 

    def extractData_emDetPoints(self, ch, N):
        data_points = {
            "start_pos": [], #start position of MC track
            "MotherID": [], #ID code of mother particle
            # "MotherPDG": [],
            # "Process": [], #process through which this particle was created
            "TrackID": [], 
            # "track_px": [], 
            # "track_py": [], 
            # "track_pz": [], 
            "Eventnumber": [], 
            # "px": [], 
            # "py": [], 
            # "pz": [], 
            # "tx": [],
            # "ty": [],
            "detectorID": [], 
            # "time": [], 
            "pdg_code": [], #each particle is assigned an id nr., called pdg_code, you can find the tables online
            # "Energy": [], 
            "coordX": [], 
            "coordY": [], 
            "coordZ": [], 
            # "ProcID": [],
            # "is_negpz": []
            # "is_negTrackID": [],
            # "passes_viscut": []
            }

        for hit in ch.EmulsionDetPoint:
            trackID = hit.GetTrackID() 

            if trackID >= 0: 
                mctrack = ch.MCTrack[trackID]
                mother_id = ch.MCTrack[hit.GetTrackID()].GetMotherId()
                # if (mother_id == 0) and (trackID != 1):
                #     continue

                ProcID = mctrack.GetProcID()
                mother_pdg = ch.MCTrack[ch.MCTrack[hit.GetTrackID()].GetMotherId()].GetPdgCode()
                # data_points["is_negTrackID"].append(False)
                # data_points["track_px"].append(mctrack.GetPx())
                # data_points["track_py"].append(mctrack.GetPy())
                # data_points["track_pz"].append(mctrack.GetPz())
                # data_points["MotherPDG"].append(mother_pdg)
                data_points["MotherID"].append(mother_id)
                # data_points["Process"].append(mctrack.GetProcName())
                data_points["start_pos"].append([mctrack.GetStartX(), mctrack.GetStartY(), mctrack.GetStartZ()])
                # data_points["ProcID"].append(ProcID)
                        
            elif trackID < 0:
                # data_points["track_px"].append(float('nan'))
                # data_points["is_negTrackID"].append(True)
                # data_points["track_py"].append(float('nan'))
                # data_points["track_pz"].append(float('nan'))
                data_points["MotherID"].append(float('nan'))
                # data_points["MotherPDG"].append(float('nan'))
                # data_points["Process"].append(float('nan'))
                data_points["start_pos"].append(float('nan'))
                # data_points["ProcID"].append(float('nan'))

            data_points["detectorID"].append(hit.GetDetectorID())
            data_points["TrackID"].append(hit.GetTrackID())
            # px, py, pz = hit.GetPx(), hit.GetPy(), hit.GetPz()
            # tx, ty = px/pz, py/pz
            # data_points["px"].append(px)
            # data_points["py"].append(py)
            # if pz<0:
            #     data_points["is_negpz"].append(True)
            # elif pz >= 0:
            #     data_points["is_negpz"].append(False)
            # data_points["pz"].append(pz)
            # data_points["tx"].append(tx)
            # data_points["ty"].append(ty)
            # data_points["time"].append(hit.GetTime())
            data_points["pdg_code"].append(hit.PdgCode())
            # data_points["Energy"].append(hit.GetEnergy())
            data_points["coordX"].append(hit.GetX())
            data_points["coordY"].append(hit.GetY())
            data_points["coordZ"].append(hit.GetZ())
            data_points["Eventnumber"].append(N)

            # viscut = self.visibility_cuts(hit, tx, ty)
            # data_points["passes_viscut"].append(viscut)

        return data_points

    def get_nuShower(self, data_event): #gets everything coming from the nue that doesn't belong to the electron shower
        def get_Shower_fromNu(shower, primary_id=0): 
            data_dict = {1: [primary_id]}
            ids_list = []
            for i in range(1,100):
                parents = data_dict[i]
                daughters = [int(x) for x in shower.loc[(shower["MotherID"].isin(parents)), "TrackID"].unique()]
                if not daughters:
                    break
                data_dict[i+1] = daughters
                ids_list.extend(daughters)
            return data_dict, ids_list

        data_event_shower = data_event[data_event["TrackID"]!=0]
        shower_dict_primary, ids_list_primary = get_Shower_fromNu(data_event_shower)
        # mask = ((data_event["TrackID"]==0) | (data_event["TrackID"].isin(ids_list_primary)))
        mask = (data_event["TrackID"].isin(ids_list_primary))
        
        return data_event[mask]

    def get_primaryPi_shower(self, data): #identify tracks belonging to all particles of the primary pi0 with the highest energy  
        dfs_list = []
        for event, group in data.groupby("Eventnumber"):
            primary_Pi0s = group[(group["MotherID"]==0)&(group["pdg_code"]==111)]
            if primary_Pi0s.empty: continue
            primary_trackid = primary_Pi0s.at[primary_Pi0s["pz"].idxmax(), "TrackID"]
            primary = primary_Pi0s[primary_Pi0s["TrackID"] == primary_trackid]
            HS_rest = group[group["TrackID"]!=primary_trackid]

            pi0_shower = {1: [primary_trackid]}
            for i in range(1,500):
                if pi0_shower.get(i):
                    parents_pi0 = pi0_shower[i]
                    daughters_pi0 = [int(x) for x in HS_rest.loc[HS_rest["MotherID"].isin(parents_pi0), "TrackID"].unique()]

                    if daughters_pi0:
                        pi0_shower[i+1] = daughters_pi0
            pi0_shower_list = [item for sublist in pi0_shower.values() for item in sublist]
            data_pi_shower = group[group["TrackID"].isin(pi0_shower_list)]
            dfs_list.append(data_pi_shower)
            
        return pd.concat(dfs_list, ignore_index=True)

    def get_eShower(self, data_event):
        def get_Shower_frome(shower, primary_id=1): #this only gets a small fraction of the shower, but can be used as starting point
            data_dict = {1: [primary_id]}
            ids_list = [primary_id]
            for i in range(1,100):
                parents = data_dict[i]
                daughters = [int(x) for x in shower.loc[(shower["MotherID"].isin(parents)), "TrackID"].unique()]
                if not daughters:
                    break
                data_dict[i+1] = daughters
                ids_list.extend(daughters)
            return data_dict, ids_list

        data_event_shower = data_event[data_event["TrackID"]!=0]
        shower_dict_primary, ids_list_primary = get_Shower_frome(data_event_shower)
        # mask = ((data_event["TrackID"]==0) | (data_event["TrackID"].isin(ids_list_primary)))
        mask = (data_event["TrackID"].isin(ids_list_primary))
        return data_event[mask]

    def visibility_cuts(self, data, tx, ty):
        theta3d = np.sqrt((tx)**2+(ty)**2)
        if theta3d > 1: #doesn't pass cut
            return False
        elif theta3d <= 1:
            return True

    def main(self, ch):
        #save info extracted from root file
        data_MCTracks = self.extract_MCtracks(ch)
        data_EMdetpoints = self.EventLoop(ch)
        filename = "emulsionMC_" + f"{self.directory}" 
        df1 = pd.DataFrame(data_MCTracks)
        df2 = pd.DataFrame(data_EMdetpoints)
        df = pd.concat([df1, df2], ignore_index=True)

        #get nu shower
        temp = df[df["TrackID"]==0]
        df = df[df["TrackID"]>=0]
        df["film"] = df["detectorID"].astype("Int64")-21000
        # data_nuShower = df.groupby("Eventnumber", group_keys=False).apply(self.get_nuShower)
        data_pi0shower = self.get_primaryPi_shower(df)
        # data_nuShower["HitsPerTrack"] = data_nuShower.groupby(["Eventnumber", "TrackID"])["TrackID"].transform("size")
        df_return = pd.concat([data_pi0shower, temp], ignore_index=True)
        df_return.to_csv(f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/HS_Files/{filename}_pi0.csv")
        print(f"Saved csv data to {filename}_HS.csv! Whoooop")

        #get e shower
        data_eShower = df.groupby("Eventnumber", group_keys=False).apply(self.get_eShower)
        data_eShower = data_eShower[data_eShower["pdg_code"]!=22] #remove photons
        df_return = pd.concat([data_eShower, temp], ignore_index=True)
        df_return.to_csv(f"/eos/user/t/tismith/SWAN_projects/emulsion_EMshower_studies/HTCondor_output/emulsionMC_{self.directory}_EM_test.csv")
        print(f"Saved csv data to emulsionMC_{self.directory}_EM.csv! Whoooop")

r2c = root2csv_HTCondor(second_last_dir)
r2c.main(ch)
