import pandas as pd
import matplotlib.pyplot as plt
import numpy as np
from ast import literal_eval
import ast
import argparse
from scipy.optimize import curve_fit
import ROOT as r
det_limits = {1: -25, 2: 9, 3: 14, 4: 36, 5: 302, 6: 313}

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
        
from Pi0_studies_lib import characterize_HS, transverse_properties, global_data, global_data_gammagamma
from extract_emulsionMC_HTCondor import root2csv_HTCondor
HS = characterize_HS(det_limits)
TS = transverse_properties([])
GD = global_data()
GD_gg = global_data_gammagamma()
r2c = root2csv_HTCondor(second_last_dir)

class InjectorFit_and_GlobalData:
    def __init__(self, directory):
        self.directory = directory

    def read_nuShower_csv(self):
        file = f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/HS_Files/emulsionMC_{self.directory}_pi0.csv"
        df = pd.read_csv(file, index_col=0)
        df["dir"] = self.directory
        df["start_pos"] = df["start_pos"].apply(literal_eval)
        return df

    def get_showerIDs(self, df, GS_temp):
        """
        Create flags in the dataframe to easily extract the origin of a particle. 
        """
        # GS_temp = pd.read_csv(f"GammaShowerIDs/Pi0_GammaShowerIDs_{self.directory}.csv", converters={'Eventnumber': ast.literal_eval, 'Pi0_id': ast.literal_eval, 
        #                                                             'Gamma_ids': ast.literal_eval, 'Shower1_ids': ast.literal_eval, 
        #                                                             'Shower2_ids': ast.literal_eval})

        df["is_primaryPi0"] = False
        df["is_gammaShower1"] = False
        df["is_gammaShower2"] = False
        df["is_gamma"] = False
        for event, group in GS_temp.groupby("Eventnumber"):
            idx = df.index[df["Eventnumber"]==event]

            pi0 = group["Pi0_id"].iloc[0]
            gammas = group["Gamma_ids"].iloc[0]
            shower1, shower2 = group["Shower1_ids"].iloc[0], group["Shower2_ids"].iloc[0]
            pi0_shower = [pi0] + gammas + shower1 + shower2

            df.loc[idx, "is_primaryPi0"]   = (df.loc[idx, "TrackID"] == pi0)
            df.loc[idx, "is_gamma"]        = df.loc[idx, "TrackID"].isin(gammas)
            df.loc[idx, "is_gammaShower1"] = df.loc[idx, "TrackID"].isin(shower1)
            df.loc[idx, "is_gammaShower2"] = df.loc[idx, "TrackID"].isin(shower2)
            df.loc[idx, "is_primaryPi0_shower"] = df.loc[idx, "TrackID"].isin(pi0_shower)
        return df

    def get_pi0Injector(self, data, df, GS):
        '''
        Fit the barycenters of the Pi0 shower per film. Only the first 20 films because there are large fluctuations
        farther downstream due to the shower development and dying off.
        Apply some cuts:
        nr. of films >= 20
        nr. of hits >= 100
        starting film <= 30
        '''
        def linfit(x, t, c):
            return c+t*x
        
        data = data[data["pdg_code"]!=22]
        results = []
        resX_list, resY_list = [], []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
            nfilms = group["film"].nunique()
            hitcount = group["TrackID"].nunique()
            if (nfilms<20) or (hitcount<100): continue

            pi0_id = GS.loc[(GS["dir"]==directory)&(GS["Eventnumber"]==event), "Pi0_id"].iloc[0]
            shower = group[group["TrackID"]!=pi0_id].sort_values("film")
            shower = shower.dropna(subset=["bX_perfilm", "bY_perfilm", "film"])
            start_film = shower["starting_film"].iloc[0]
            if start_film < shower["film"].min():
                start_film = shower["film"].min()
            if start_film>30: continue
            if shower.empty: continue    

            X0, Y0 = shower.loc[shower["film"]==start_film, "bX_perfilm"].iloc[0], shower.loc[shower["film"]==start_film, "bY_perfilm"].iloc[0]
            pi0 = df[(df["dir"]==directory)&(df["Eventnumber"]==event)&(df["TrackID"]==pi0_id)]
            p0_tX, p0_tY = pi0["px"].iloc[0]/pi0["pz"].iloc[0], pi0["py"].iloc[0]/pi0["pz"].iloc[0]
            
            def get_bXbY(shower):
                bX, bY = [], []
                for i in shower["film"].sort_values().unique():
                    bX.append(shower.loc[shower["film"]==i, "bX_perfilm"].iloc[0])
                    bY.append(shower.loc[shower["film"]==i, "bY_perfilm"].iloc[0])
                return bX, bY
            
            films_fit = shower["film"].unique()
            bX, bY = get_bXbY(shower)
            if nfilms>20: 
                films_fit = shower.loc[shower["film"]<(start_film+20), "film"].unique()
                bX, bY = get_bXbY(shower[shower["film"]<(start_film+20)])
            poptX, _ = curve_fit(linfit, films_fit, bX, p0=[p0_tX, X0])
            poptY, _ = curve_fit(linfit, films_fit, bY, p0=[p0_tY, Y0])
        
            tX, cX = poptX[0], poptX[1]
            tY, cY = poptY[0], poptY[1]

            fitX, fitY = cX+tX*films_fit, cY+tY*films_fit
            resX, resY = (fitX-bX)/bX, (fitY-bY)/bY
            
            resX_list.extend(resX)
            resY_list.extend(resY)

            results.append({
                "dir": directory,
                "Eventnumber": event,
                "Pi0_fitX": [tX/1350, cX], 
                "Pi0_fitY": [tY/1350, cY]
            })

        df_results = pd.DataFrame(results)
        return data.merge(df_results, on=["dir", "Eventnumber"], how="left"), resX_list, resY_list

    def comprise_global_dataset(self, pi0_shower, df_global, df, GS): 
        """
        Comprise a dataset with global values per event to avoid memory issues, such as: pi0 energy, barycenters, ...
        """
        results = []
        for (directory, event), group in pi0_shower.groupby(["dir", "Eventnumber"]):
            starting_film = group.dropna(subset=["starting_film"])
            if starting_film.empty: continue
            starting_film = starting_film["starting_film"].iloc[0]
            hitcount = len(group[group["pdg_code"]!=22])
            df_global_event = df_global[(df_global["dir"]==directory)&(df_global["Eventnumber"]==event)]
            piE = df_global_event["piE"].iloc[0]
            nuE = df_global_event["nuE"].iloc[0]
            start_pos = group["start_pos"].iloc[0]
            if not start_pos: continue
            group = group.dropna(subset=["Pi0_fitX", "Pi0_fitY"])
            if group.empty: continue
            fitX = group["Pi0_fitX"].iloc[0]
            fitY = group["Pi0_fitY"].iloc[0]

            pi0_id = GS.loc[(GS["dir"]==directory)&(GS["Eventnumber"]==event), "Pi0_id"]
            if pi0_id.empty: continue
            pi0 = df[(df["dir"]==directory)&(df["Eventnumber"]==event)&(df["TrackID"]==pi0_id.iloc[0])]
            pi0_tx, pi0_ty = (pi0["px"].iloc[0]/pi0["pz"].iloc[0]), (pi0["py"].iloc[0]/pi0["pz"].iloc[0])
            # int_vtxX, int_vtxY, int_vtxZ = pi0["start_pos"].iloc[0], pi0["start_pos"].iloc[1], pi0["start_pos"].iloc[2]
            # print(int_vtxX)
            # int_vtxX = int_vtxX*1E+4+473000-14400
            # int_vtxY = int_vtxY*1E+4-158000+6100
            int_vtxX, int_vtxY, int_vtxZ = pi0["start_pos"].iloc[0][0]*1E+4+473000-14400, pi0["start_pos"].iloc[0][1]*1E+4-158000+6100, pi0["start_pos"].iloc[0][2]
            Zcoord_file = pd.read_csv("/eos/user/t/tismith/SWAN_projects/Pi0_studies/film_zCoord.csv").drop(columns="Unnamed: 0")
            Zdiffmin_id = (Zcoord_file["Z_MC"]-int_vtxZ).abs().idxmin()
            starting_film_event = Zcoord_file["film"].iloc[Zdiffmin_id]

            results.append({
                "dir": directory,
                "Eventnumber": event,
                "starting_film": starting_film,
                "hitcount": hitcount,
                "piE": piE,
                "nuE": nuE,
                "startX": start_pos[0]*1E+4+473000-14400,
                "startY": start_pos[1]*1E+4-158000+6100,
                # "startZ": start_pos[2],
                "startZ_coord": start_pos[2],
                "startZ_film": group["starting_film"].iloc[0],
                "tX": fitX[0],
                "tY": fitY[0],
                "tX_pi0": pi0_tx,
                "tY_pi0": pi0_ty,
                "intvtxX": int_vtxX,
                "intvtxY": int_vtxY,
                "intvtxZ_coord": int_vtxZ,
                "intvtxZ_film": starting_film_event
            })
        return pd.DataFrame(results) 

    def save_globaldata(self):
        print("Starting save_globaldata function.")
        pi0_shower = self.read_nuShower_csv() 
        # print("Starting get_primaryPi_shower function.")
        # pi0_shower = HS.get_primaryPi_shower(df)
        GS_temp = self.get_gamma_showers(pi0_shower) #saves the trackIDs of entire shower and tags gamma showers
        pi0_shower = self.get_showerIDs(pi0_shower, GS_temp) #adds the showerIDs to the df
        pi0_shower = pi0_shower[pi0_shower["is_primaryPi0_shower"] == True]
        print("Starting get_starting_film function.")
        pi0_shower = HS.get_starting_film(pi0_shower, GS_temp)
        # convert into emulsion coord. system
        pi0_shower["coordX"] = pi0_shower["coordX"]*1E+4+473000-14400
        pi0_shower["coordY"] = pi0_shower["coordY"]*1E+4-158000+6100

        df_lb = TS.get_lambda_bary(pi0_shower) #get global (over all films) lambda and bary of primary pi0 shower
        pi0_shower = pi0_shower.merge(df_lb, on=["Eventnumber", "dir"], how="left")

        #apply an intial fiducial cut of 2000 µm
        valid_indices = []
        for (directory, event), group in pi0_shower.groupby(["dir", "Eventnumber"]):
            group = group.dropna(subset=["bX", "bY"])
            if group.empty: continue
            bX_global, bY_global = group["bX"].iloc[0], group["bY"].iloc[0]
            shift = 2000
            maskX = (group["coordX"]<(bX_global+shift))&(group["coordX"]>(bX_global-shift))
            maskY = (group["coordY"]<(bY_global+shift))&(group["coordY"]>(bY_global-shift))
            maskXY = maskX&maskY
            group_valid = group[maskXY].index
            valid_indices.extend(group_valid)
        pi0_shower_fiducial = pi0_shower.loc[valid_indices]
        shower_lb_film = TS.get_lb_perfilm(pi0_shower_fiducial) #get lambda bary per film
        shower_lb_film = shower_lb_film.rename(columns={"lX": "lX_perfilm", "lY": "lY_perfilm", "bX": "bX_perfilm", "bY": "bY_perfilm"})
        pi0_shower = pi0_shower_fiducial.merge(shower_lb_film, on=["Eventnumber", "film", "dir"], how="left")

        print("Starting get_pi0Injector function.")
        pi0_shower, resX, resY = self.get_pi0Injector(pi0_shower, df, GS_temp) #linearly fit barycenters

        #these functions are a little superfluous but add some important variables to the df and I'm too lazy to change it
        print("Starting get_DaughterPDGS_Multiplicities function.")
        df_global = GD.get_DaughterPDGS_Multiplicities(df, plot_pdgs=False, plot_multiplicities=False)
        print("Starting get_pi0_frac function.")
        df_global = GD.get_pi0_frac(df, df_global)

        #make dataset with evenwise global parameters
        print("Starting comprise_global_dataset function.")
        df_tosave = self.comprise_global_dataset(pi0_shower, df_global, df, GS_temp)

        df_tosave.to_csv(f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/GlobalData/GlobalData_{self.directory}.csv")
        print(f"Saved global data for directory {self.directory}, yipee.")

    def get_gamma_showers(self, data):
        print("Starting get_gamma_showers function.")
        results_dict = []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
            primary = group[group["MotherID"]==0]
            primary_id = primary["TrackID"].iloc[0]
            gammas = group[(group["MotherID"]==primary_id)&(group["pdg_code"]==22)]
            gammas_ids = gammas["TrackID"].unique().tolist()
            if len(gammas_ids) != 2: continue
            shower_rest = data[~data["TrackID"].isin([primary_id, gammas_ids])]

            def get_shower(trackid, shower):
                return_list = [trackid]
                for i in range(0,500):
                    parents = [return_list[i]]
                    daughters = [int(x) for x in shower.loc[shower["MotherID"].isin(parents), "TrackID"].unique()]
                    if daughters:
                        return_list.extend(daughters)
                    else: break
                return return_list

            gamma_showers_dict = {}
            for i in range(0,2):
                trackid = gammas_ids[i]
                gamma_shower = get_shower(trackid, shower_rest)
                gamma_showers_dict[i] = gamma_shower
                
            shower1_list = gamma_showers_dict[0]
            shower2_list = gamma_showers_dict[1]
            
            results_dict.append({
                "Eventnumber": event,
                "dir": directory,
                "Pi0_id": primary_id,
                "Gamma_ids": gammas_ids,
                "Shower1_ids": shower1_list,
                "Shower2_ids": shower2_list
            }) 
            
        df_results = pd.DataFrame(results_dict)
        df_results.to_csv(f"/eos/user/t/tismith/SWAN_projects/Pi0_studies/GammaShowerIDs/Pi0_GammaShowerIDs_{directory}.csv")
        print("Saved shower IDs.")
        return df_results
      
# r2c.main(ch) #extract data from MC root file and save
Injector = InjectorFit_and_GlobalData(second_last_dir) #initiate injector class
Injector.save_globaldata() #get injector and save global data   