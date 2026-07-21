import pandas as pd
import matplotlib.pyplot as plt
from scipy.stats import binned_statistic, linregress
import numpy as np
import ROOT as r
from scipy.optimize import curve_fit
from ast import literal_eval
import ast
import math


det_limits = {1: -25, 2: 9, 3: 14, 4: 36, 5: 302, 6: 313}
default_colors = plt.rcParams['axes.prop_cycle'].by_key()['color']

def get_pdg_name(pdg):
    particle = r.TDatabasePDG.Instance().GetParticle(int(pdg))
    if particle:
        return particle.GetName()
    else:
        print("PDG code not found :/")
        
class characterize_HS:
    def __init__(self, detector_limits):
        self.det_limitsX = [detector_limits[1], detector_limits[2]]
        self.det_limitsY = [detector_limits[3], detector_limits[4]]
        self.det_limitsZ = [detector_limits[5], detector_limits[6]]
        
    def characterize_HS_total(self, data): #identify tracks belonging to all pi0 or pi+/-, that themselves originate from the primary neutrino interaction
        first_daughters = data[data["MotherID"]==0]
        pi0 = first_daughters[first_daughters["pdg_code"]==111]
        pi_pm = first_daughters[(first_daughters["pdg_code"]==211)|(first_daughters["pdg_code"]==-211)]
        pi0_dict = {1: pi0["TrackID"].unique().tolist()}
        pi_pm_dict = {1: pi_pm["TrackID"].unique().tolist()}
        combined_pi_ids = np.union1d(pi0["TrackID"].unique(), pi_pm["TrackID"].unique())
        shower = data[~data["TrackID"].isin(combined_pi_ids)]
        for i in range(1,500):
            if pi0_dict.get(i):
                parents_pi0 = pi0_dict[i]
                daughters_pi0 = [int(x) for x in shower.loc[shower["MotherID"].isin(parents_pi0), "TrackID"].unique()]

                if daughters_pi0:
                    pi0_dict[i+1] = daughters_pi0

            if pi_pm_dict.get(i):
                parents_pi_pm = pi_pm_dict[i]
                daughters_pi_pm = [int(x) for x in shower.loc[shower["MotherID"].isin(parents_pi_pm), "TrackID"].unique()]
                if daughters_pi_pm:
                    pi_pm_dict[i+1] = daughters_pi_pm
        return pi0_dict, pi_pm_dict

    def plot_pion_shower_total(self, data, pi0_shower_list, pi_pm_shower_list, coord1, coord2): #plot showers belonging to all pi0 or pi+/-, that themselves originate from the primary neutrino interaction
        data = data[(data["pdg_code"]==11)|(data["pdg_code"]==-11)]
        coord_names = {"coordX": "X", "coordY": "Y", "coordZ": "Z"}
        det_limits_temp = {"coordX": self.det_limitsX, "coordY": self.det_limitsY, "coordZ": self.det_limitsZ}
        pi0_shower = data[data["TrackID"].isin(pi0_shower_list)]
        pi_pm_shower = data[data["TrackID"].isin(pi_pm_shower_list)]

        plt.scatter(pi_pm_shower[coord1], pi_pm_shower[coord2], alpha=0.4, label="Pi+/- showers")
        plt.scatter(pi0_shower[coord1], pi0_shower[coord2], alpha=0.4, label="Pi0 showers")
        plt.xlim(det_limits_temp[coord1][0], det_limits_temp[coord1][1])
        plt.ylim(det_limits_temp[coord2][0], det_limits_temp[coord2][1])
        plt.legend(fontsize=14)
        plt.xlabel(coord_names[coord1] + " (cm)", fontsize=16)
        plt.ylabel(coord_names[coord2] + " (cm)", fontsize=16)
        plt.title(f"Event {event}, hadron showers", fontsize=16)
        plt.show()
        
    def characterize_HS_components(self, data, pdg_code): #identify tracks belonging to all particles of a specific type (pi0, pi+, pi-), that themselves originate from the primary neutrino interaction
        first_daughters = data[data["MotherID"]==0]
        pi0 = first_daughters[first_daughters["pdg_code"]==pdg_code]
        pi0_showers_list = pi0["TrackID"].unique().tolist()
        HS_rest = data[~data["TrackID"].isin(pi0["TrackID"].unique())]

        def get_shower(trackid, HS):
            return_dict = {1: [trackid]}
            for i in range(1,500):
                if return_dict.get(i):
                    parents = return_dict[i]
                    daughters = [int(x) for x in HS.loc[HS["MotherID"].isin(parents), "TrackID"].unique()]
                    if daughters:
                        return_dict[i+1] = daughters
                else: break
            return return_dict

        pi0_showers_dict = {}
        for i in range(len(pi0_showers_list)):
            trackid = pi0_showers_list[i]
            pi0_shower = get_shower(trackid, HS_rest)
            pi0_showers_dict[trackid] = pi0_shower
        return pi0_showers_dict

    def plot_pion_showers_components(self, data, shower_dict, coord1, coord2, pdg_code): #plot showers belonging to particle of specific type (pi0, pi+, pi-), that themselves originate from the primary neutrino interaction
        data = data[(data["pdg_code"]==11)|(data["pdg_code"]==-11)]
        coord_names = {"coordX": "X", "coordY": "Y", "coordZ": "Z"}
        det_limits_temp = {"coordX": self.det_limitsX, "coordY": self.det_limitsY, "coordZ": self.det_limitsZ}
        
        if not shower_dict:
            print(f"No {get_pdg_name(pdg_code)} shower found :(")
            return False
        
        plotted_smth = False
        for i, (key, item) in enumerate(shower_dict.items()):
            shower_list = [item2 for sublist in item.values() for item2 in sublist]
            shower = data[data["TrackID"].isin(shower_list)]
            shower = shower.dropna()
            if not shower.empty:
                plotted_smth = True
                plt.scatter(shower[coord1], shower[coord2], alpha=0.4, label=f"Shower {i}")
         
        if not plotted_smth:
            plt.close()
            print(f"Only invalid MCTracks found for {pdg_names[pdg_code]} shower :(")
            return False

        plt.legend(fontsize=14)
        plt.xlim(det_limits_temp[coord1][0], det_limits_temp[coord1][1])
        plt.ylim(det_limits_temp[coord2][0], det_limits_temp[coord2][1])
        plt.xlabel(coord_names[coord1] + " (cm)", fontsize=16)
        plt.ylabel(coord_names[coord2] + " (cm)", fontsize=16)
        plt.title(f"Event {event}, {get_pdg_name(pdg_code)} showers", fontsize=16)
        plt.show()

    def get_primaryPi_shower(self, data): #identify tracks belonging to all particles of the primary pi0 with the highest energy  
        dfs_list = []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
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
    
    def get_primarye_shower(self, data): #identify tracks belonging to all particles of the primary e   
        dfs_list = []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
            primary_e = group[(group["MotherID"]==0)&(group["pdg_code"].isin([11,-11]))]
            if primary_e.empty: continue
            primary_trackid = primary_e["TrackID"].iloc[0]
            shower_rest = group[group["TrackID"]!=primary_trackid]

            e_shower = {1: [primary_trackid]}
            for i in range(1,500):
                if e_shower.get(i):
                    parents_e = e_shower[i]
                    daughters_e = [int(x) for x in shower_rest.loc[shower_rest["MotherID"].isin(parents_e), "TrackID"].unique()]

                    if daughters_e:
                        e_shower[i+1] = daughters_e
            e_shower_list = [item for sublist in e_shower.values() for item in sublist]
            data_e_shower = group[group["TrackID"].isin(e_shower_list)]
            dfs_list.append(data_e_shower)
            
        return pd.concat(dfs_list, ignore_index=True)
    
    def get_starting_film(self, data, GS):
        '''
        Gets the starting film of a Pi0 shower. Defined as the first registered sequence of at least
        two films with hits. 
        '''
        results = []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
#             group = group.dropna(subset=["film"])
#             starting_films = group["film"].unique().tolist()
#             starting_films = [x for x in starting_films if not math.isnan(x)]
#             if not starting_films: continue
#             if len(starting_films)==1: 
#                 starting_film = starting_films[0]
#             for i in range(len(starting_films)-1):
#                 if starting_films[i] == starting_films[i+1]-1:
#                     starting_film = starting_films[i]
#                     break
                    
            GS_event = GS[(GS["dir"]==directory)&(GS["Eventnumber"]==event)]
            if GS_event.empty: continue
            gamma_id = GS_event["Gamma_ids"].iloc[0][0]
            gamma_startZcoord = group.loc[group["TrackID"]==gamma_id, "start_pos"].iloc[0][2]
            Zcoord_file = pd.read_csv("/eos/user/t/tismith/SWAN_projects/Pi0_studies/film_zCoord.csv").drop(columns="Unnamed: 0")
            Zdiffmin_id = (Zcoord_file["Z_MC"]-gamma_startZcoord).abs().idxmin()
            starting_film = Zcoord_file["film"].iloc[Zdiffmin_id]
            
            results.append({
                "Eventnumber": event,
                "dir": directory,
                "starting_film": starting_film
            })
        df_results = pd.DataFrame(results)
        return data.merge(df_results, on=["Eventnumber", "dir"], how="left")
    
class transverse_properties:
    def __init__(self, HScomponents_list):
        self.HScomponents = HScomponents_list
        
    def get_bXY_lXY(self, data):
        dataX, dataY = data["coordX"], data["coordY"]
        bins, edgesX, edgesY = np.histogram2d(dataX, dataY, bins=(100,100))
        
#         centersX = (edgesX[:-1] + edgesX[1:]) / 2
#         centersY = (edgesY[:-1] + edgesY[1:]) / 2
#         weightsX = np.sum(bins, axis=1)
#         weightsY = np.sum(bins, axis=0)
        
#         baryX = np.average(centersX, weights=weightsX)
#         baryY = np.average(centersY, weights=weightsY)
        
#         idx_max = np.unravel_index(bins.argmax(), bins.shape)
#         baryX, baryY = edgesX[idx_max[0]], edgesY[idx_max[1]]
        lX, lY = dataX.max()-dataX.min(), dataY.max()-dataY.min()
        baryX, baryY = dataX.mean(), dataY.mean()
        return baryX, baryY, lX, lY

    def get_lambda_bary(self, data):    
        results = []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
            group_nona = group.dropna(subset=["coordX", "coordY"])
            if not group_nona.empty:         
                group_nona = group_nona[~group_nona["pdg_code"].isin([22,-22])] #remove photons
                bX, bY, lX, lY = self.get_bXY_lXY(group_nona) 
                results.append({
                    "Eventnumber": event, 
                    "dir": directory,
                    "bX": bX,
                    "bY": bY,
                    "lX": lX,
                    "lY": lY
                })

                if self.HScomponents:
                    for item in self.HScomponents:
                        shower_dict_individual = HS.characterize_HS_components(group, pdg_code=item)
                        if shower_dict_individual:
                            daughter_pions = group[group["TrackID"].isin(shower_dict_individual.keys())]
                            largest_pion = daughter_pions.loc[daughter_pions["pz"].idxmax(), "TrackID"]
                            shower_dict_individual = shower_dict_individual[largest_pion]
                            shower_list = [item for sublist in shower_dict_individual.values() for item in sublist]
                            pdg_name = get_pdg_name(item)
                            temp = group[group["TrackID"].isin(shower_list)].dropna(subset=["coordX", "coordY"])
                            temp = temp[~temp["pdg_code"].isin([22,-22])]
                            bX, bY, lX, lY = self.get_bXY_lXY(temp)
                            results.append({
                                "bX_" + pdg_name: bX,
                                "bY_" + pdg_name: bY,
                                "lX_" + pdg_name: lX,
                                "lY_" + pdg_name: lY
                            })
                            
        df_results = pd.DataFrame(results)
        return df_results

    def get_lb_perfilm(self, data):   
        data = data[data["pdg_code"]!=22]
        results = []
        for (directory, event, film), group in data.groupby(["dir", "Eventnumber", "film"]):
            group_nona = group.dropna(subset=["coordX", "coordY"])
            if not group_nona.empty:                
                bX, bY, lX, lY = self.get_bXY_lXY(group_nona) 
                results.append({
                    "Eventnumber": event, 
                    "dir": directory,
                    "film": film,
                    "bX": bX,
                    "bY": bY,
                    "lX": lX,
                    "lY": lY
                })                            

        df_results = pd.DataFrame(results)
        return df_results  
    
    def get_lambda_longitudinal(self, data):
        results = []
        for (directory, event, film), group in data.groupby(["dir", "Eventnumber", "film"]):
            group_nona = group.dropna(subset="film")
            starting_film = data.loc[data["Eventnumber"]==event, "film"].min()
            df_temp = self.get_lambda_bary(group_nona)
            results.append({
                "Eventnumber": event,
                "dir": directory,
#                 "film": film-starting_film,
                "film": film,
                "lX": df_temp["lX"].mean(),
                "lY": df_temp["lY"].mean()
            })
        return pd.DataFrame(results)        

    def plot_lambda_longitudinal(self, data):
        def get_bins(data, coord):
            film, l, nbins = data["film"], data[coord], 60
            bin_means, bin_edges, _ = binned_statistic(film, l, statistic='mean', bins=nbins)
            bin_std, _, _ = binned_statistic(film, l, statistic='std', bins=nbins)
            bin_count, _, _ = binned_statistic(film, l, statistic='count', bins=nbins)

            bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
            bin_error = bin_std / np.sqrt(bin_count)
            return bin_centers, bin_means, bin_error

        fig, ax = plt.subplots(1,2,figsize=(12,4.5))
    #     lambda_lon = get_lambda_longitudinal(df)
        for i, coord in enumerate(["lX", "lY"]):
    #         bin_centers, bin_means, bin_error = get_bins(lambda_lon, coord)
    #         ax[i].errorbar(bin_centers, bin_means, yerr=bin_error, fmt='o', label="Total HS",
    #                     capsize=3, markersize=4)

            for pdg in self.HScomponents:
                filtered_events = []
                for event, group in df.groupby("Eventnumber"):
                    shower_dict_individual = HS.characterize_HS_components(group, pdg_code=pdg)
                    shower_list = [item for sublist in shower_dict_individual.values() for item in sublist]
                    df_temp = group[group["TrackID"].isin(shower_list)]
                    filtered_events.append(df_temp)
                df_temp = pd.concat(filtered_events)
                lambda_lon_temp = self.get_lambda_longitudinal(df_temp)
                bin_centers, bin_means, bin_error = get_bins(lambda_lon_temp, coord)
                mean = np.round(np.mean(bin_means[~np.isnan(bin_means)]), 2)
                ax[i].errorbar(bin_centers, bin_means, yerr=bin_error, fmt='o', label=f"{get_pdg_name(pdg)}, " r" $\lambda_X$ = " f"{mean} cm",
                            capsize=3, markersize=4)

            ax[i].set_xlabel("Film", fontsize=16)
            ax[i].set_ylim(-0.2,1.25)
            ax[i].legend()
        ax[0].set_ylabel(r"$\lambda_X$ (cm)", fontsize=16)
        ax[1].set_ylabel(r"$\lambda_Y$ (cm)", fontsize=16)
        ax[0].set_title(r"Longitudinal development of $\lambda_X$", fontsize=16)
        ax[1].set_title(r"Longitudinal development of $\lambda_Y$", fontsize=16)
        ax[0].grid(alpha=0.3)
        ax[1].grid(alpha=0.3)
        plt.show()

    def plot_lambda(self, data):
        fig, ax = plt.subplots(1,2,figsize=(12,4.5))
        bins=np.arange(0,30,1)
        lX, lY = data["lX"], data["lY"]
        meanX, meanY = np.round(lX.mean(), 2), np.round(lY.mean(), 2)
        ax[0].hist(lX, bins=bins, histtype="step", label=r"$\bar{\lambda}_X$ = " f"{meanX} cm")
        ax[1].hist(lY, bins=bins, histtype="step", label=r"$\bar{\lambda}_Y$ = " f"{meanY} cm")

        if self.HScomponents:
            for item in self.HScomponents:
                pdg_name = get_pdg_name(item)
                lX, lY = data["lX_" + pdg_name], data["lY_" + pdg_name]
                meanX, meanY = np.round(lX.mean(), 2), np.round(lY.mean(), 2)
                ax[0].hist(lX, bins=bins, histtype="step", label=f"{pdg_name} " r"$\bar{\lambda}_X$" f" = {meanX} cm")
                ax[1].hist(lY, bins=bins, histtype="step", label=f"{pdg_name} " r"$\bar{\lambda}_Y$ = " f"{meanY} cm")

        if "lX_em" in data.columns:
            lX, lY = data["lX_em"], data["lY_em"]
            meanX, meanY = np.round(lX.mean(), 2), np.round(lY.mean(), 2)
            ax[0].hist(lX, bins=bins, histtype="step", label="EM " r"$\bar{\lambda}_X$" f" = {meanX} cm")
            ax[1].hist(lY, bins=bins, histtype="step", label="EM " r"$\bar{\lambda}_Y$ = " f"{meanY} cm")

        ax[0].set_xlabel(r"$\lambda_X$ (cm)", fontsize=16)
        ax[1].set_xlabel(r"$\lambda_Y$ (cm)", fontsize=16)
        ax[0].set_ylabel("Counts", fontsize=16)
        ax[0].set_title(r"Histogram of shower width $\lambda_X$", fontsize=16)
        ax[1].set_title(r"Histogram of shower width $\lambda_Y$", fontsize=16)
        ax[0].legend(fontsize=14)
        ax[1].legend(fontsize=14)
        plt.show()

    def plot_bary(self, data):
        fig, ax = plt.subplots(1,2,figsize=(12,4.5))
        bX, bY = data["bX"], data["bY"]
        meanX, meanY = np.round(bX.mean(), 2), np.round(bY.mean(), 2)
        ax[0].hist(bX, bins=np.arange(-26,8,1), histtype="step", label=r"$\text{bary}_X$ = " f"{meanX} cm")
        ax[1].hist(bY, bins=np.arange(13,37,1), histtype="step", label=r"$\text{bary}_Y$ = " f"{meanY} cm")

        if self.HScomponents:
            for item in self.HScomponents:
                pdg_name = get_pdg_name(item)
                bX, bY = data["bX_" + pdg_name], data["bY_" + pdg_name]
                meanX, meanY = np.round(bX.mean(), 2), np.round(bY.mean(), 2)
                ax[0].hist(bX, bins=np.arange(-26,8,1), histtype="step", label=f"{pdg_name} " r"$\text{bary}_X$ = " f"{meanX} cm")
                ax[1].hist(bY, bins=np.arange(13,37,1), histtype="step", label=f"{pdg_name} " r"$\text{bary}_Y$ = " f"{meanY} cm")

        ax[0].set_xlabel(r"$\text{bary}_X$ (cm)", fontsize=16)
        ax[1].set_xlabel(r"$\text{bary}_Y$ (cm)", fontsize=16)
        ax[0].set_ylabel("Counts", fontsize=16)
        ax[0].set_title(r"Histogram of shower position $\text{bary}_X$", fontsize=16)
        ax[1].set_title(r"Histogram of shower position $\text{bary}_Y$", fontsize=16)
        ax[0].legend(fontsize=14)
        ax[1].legend(fontsize=14)
        ax[0].set_ylim(0,100)
        ax[1].set_ylim(0,100)
        plt.show()
        
class global_data:        
    def get_DaughterPDGS_Multiplicities(self, data, plot_pdgs, plot_multiplicities):
        pdgs, pions_list = [], []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
            daughters = group[group["MotherID"]==0].drop_duplicates(subset="TrackID")
            pdgs.extend(daughters["pdg_code"])
            pions_list.append({
                "Eventnumber": event,
                "dir": directory,
                "Pi0_multiplicity": len(daughters[daughters["pdg_code"]==111]),
                "Pi-_multiplicity": len(daughters[daughters["pdg_code"]==-211]),
                "Pi+_multiplicity": len(daughters[daughters["pdg_code"]==211])
            })

        df_pdg = pd.DataFrame(pdgs, columns=["daughter_pdgs"])
        multiplicities = pd.DataFrame(pions_list)

        def plot_DaughterPDGs(data):
            data["daughter_pdgs"].value_counts().rename(index=get_pdg_name).plot(kind='barh')
            plt.gca().invert_yaxis()
            plt.xlabel("Occurrences", fontsize=16)
            plt.ylabel(r"Daughters of $\nu_e$", fontsize=16)
            plt.title(r"Occurrence of daughters from $\nu_e$, 700 events", fontsize=16)
            plt.show()

        def plot_Multiplicities(data):
            bins = np.arange(0,20,1)
            plt.hist(data["Pi0_multiplicity"], histtype="step", bins=bins, linewidth=1.5, label="Pi0")
            plt.hist(data["Pi+_multiplicity"], histtype="step", bins=bins, linewidth=1.5, label="Pi+")
            plt.hist(data["Pi-_multiplicity"], histtype="step", bins=bins, linewidth=1.5, label="Pi-")
            plt.legend(fontsize=16)
            plt.xlabel("Multiplicity", fontsize=16)
            plt.ylabel("Counts", fontsize=16)
            plt.title("Multiplicity of Pi0/+/- per event", fontsize=16)
            plt.show()

        if plot_pdgs:
            plot_DaughterPDGs(df_pdg)
        if plot_multiplicities:
            plot_Multiplicities(multiplicities)
        else: return multiplicities
        
    def get_pi0_frac(self, data, data_global):
        results = []
        for (directory, event), group in data.groupby(["dir", "Eventnumber"]):
            nu = group[group["TrackID"]==0]
            nuE = nu["pz"].max()
            pi0 = group[(group["MotherID"]==0)&(group["pdg_code"]==111)]
            pi0 = pi0[pi0["pz"]>0]
            pi0_max = pi0["pz"].max()
            pi0_tot = pi0["pz"].sum()
            if (pi0_max < 0) or (pi0_tot <0):
                continue
            results.append({
                "Eventnumber": event,
                "dir": directory,
                "piE": pi0_max,
                "pi0_frac": pi0_max/pi0_tot,
                "pi0_tot": pi0_tot,
                "nuE": nuE,
                "pi0_frac_nue": pi0_max/nuE
            })

        temp = pd.DataFrame(results)
        return data_global.merge(temp, on=["dir", "Eventnumber"], how="left")
    
    def get_lambda_pi0(self, data, data_global, data_shower):
        data_list = [] 
        for (directory, event), group in data_shower.groupby(["dir", "Eventnumber"]):
            df_event = data[(data["Eventnumber"]==event)&(data["dir"]==directory)]
            primary = df_event[df_event["TrackID"]==0]
            primary_Pi0s = group[(group["MotherID"]==0)&(group["pdg_code"]==111)]
            if primary_Pi0s.empty: continue
            primary_trackid = primary_Pi0s.at[primary_Pi0s["pz"].idxmax(), "TrackID"]
            primary_pi = primary_Pi0s[primary_Pi0s["TrackID"] == primary_trackid]
            data_list.append({
                "Eventnumber": event,
                "dir": directory,
                "starting_film": group["starting_film"].iloc[0],
                "lX": group["lX"].iloc[0],
                "lY": group["lY"].iloc[0]
            })
        temp = pd.DataFrame(data_list)
        return data_global.merge(temp, on=["dir", "Eventnumber"], how="left")
    
    def get_hitcount_gammaenergy(self, data, data_shower, GS):
        results = []
        for (directory, event), group in data_shower.groupby(["dir", "Eventnumber"]):
            group = group[group["pdg_code"]!=22]
            temp = GS[(GS["dir"]==directory)&(GS["Eventnumber"]==event)]
            if temp.empty: continue
            ids1 = temp["Shower1_ids"].iloc[0]
            ids2 = temp["Shower2_ids"].iloc[0]
            shower1 = group[group["TrackID"].isin(ids1)]
            shower2 = group[group["TrackID"].isin(ids2)]
            results.append({
                "Eventnumber": event,
                "dir": directory,
                "hitcount_tot": len(group),
                "hitcount1": len(shower1),
                "hitcount2": len(shower2)
            })

        data = data.merge(pd.DataFrame(results), on=["dir", "Eventnumber"], how="left")
        return data
    
    #get angle between gammas
    def get_gamma_angle(self, data, data_global, data_shower):
        results_list = []
        for (directory, event), group in data_shower.groupby(["dir", "Eventnumber"]):
            primary = group[group["MotherID"]==0]
            pi0 = group.loc[group["MotherID"]==0, "TrackID"].unique().tolist()
            nue = data_global[(data_global["Eventnumber"]==event)&(data_global["dir"]==directory)&(data_global["TrackID"]==0)]
            gammas = group.loc[group["MotherID"].isin(pi0), "TrackID"].unique().tolist()
            if len(gammas) != 2: continue
            gamma1, gamma2 = group[group["TrackID"]==gammas[0]], group[group["TrackID"]==gammas[1]]
            tX1, tY1 = gamma1["tx"].iloc[0], gamma1["ty"].iloc[0]
            tX2, tY2 = gamma2["tx"].iloc[0], gamma2["ty"].iloc[0]
            v1, v2 = np.array([tX1, tY1, 1]), np.array([tX2, tY2, 1])
            cos_theta = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.arccos(cos_theta)
            results_list.append({
                "Eventnumber": event,
                "dir": directory,
                "angle_gg": angle})
        temp = pd.DataFrame(results_list)
        return data.merge(temp, on=["dir", "Eventnumber"], how="left")
    
    def get_epi0_angle(self, data, data_global, data_shower, GS):
        results_list = []
        for (directory, event), group in data_shower.groupby(["dir", "Eventnumber"]):
            global_group = data_global[(data_global["Eventnumber"]==event)&(data_global["dir"]==directory)]
            electron = global_group[(global_group["TrackID"]==1)&(global_group["MotherID"]==0)]
            pi0_id = GS.loc[(GS["Eventnumber"]==event)&(GS["dir"]==directory), "Pi0_id"]
            if pi0_id.empty: continue
            pi0 = group[group["TrackID"]==pi0_id.iloc[0]]

            tX_e, tY_e = electron["tx"].iloc[0], electron["ty"].iloc[0]
            tX_pi0, tY_pi0 = pi0["tx"].iloc[0], pi0["ty"].iloc[0]
            v1, v2 = np.array([tX_e, tY_e, 1]), np.array([tX_pi0, tY_pi0, 1])
            cos_theta = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.arccos(cos_theta)

            results_list.append({
                "Eventnumber": event,
                "dir": directory,
                "angle_epi0": angle})
        temp = pd.DataFrame(results_list)
        return data.merge(temp, on=["dir", "Eventnumber"], how="left")
    
class global_data_gammagamma:
    def get_maindata(self, data, data_shower, GS):
        results = []
        for (directory, event), group in data_shower.groupby(["dir", "Eventnumber"]):
            #get angle
            temp2 = GS[(GS["Eventnumber"]==event)&(GS["dir"]==directory)]
            if temp2.empty: 
                continue
            shower1 = group[group["TrackID"].isin(temp2["Shower1_ids"].iloc[0])]
            shower2 = group[group["TrackID"].isin(temp2["Shower2_ids"].iloc[0])]
            shower1 = shower1[shower1["pdg_code"]!=22]
            shower2 = shower2[shower2["pdg_code"]!=22]
            shower1 = shower1.dropna(subset=["bX_perfilm", "bY_perfilm", "film"])
            shower2 = shower2.dropna(subset=["bX_perfilm", "bY_perfilm", "film"])
            minfilm1, minfilm2 = shower1["film"].min(), shower2["film"].min()
            bX1, bY1, bZ1 = shower1["bX_perfilm"], shower1["bY_perfilm"], shower1["film"]
            bX2, bY2, bZ2 = shower2["bX_perfilm"], shower2["bY_perfilm"], shower2["film"]
            if (len(bX1.value_counts()) < 2) or (len(bX2.value_counts()) < 2) or (len(bY1.value_counts()) < 2) or (len(bY2.value_counts()) < 2):
                continue
            sX1, X1, _, _, _ = linregress(bZ1, bX1)
            sY1, Y1, _, _, _ = linregress(bZ1, bY1)

            sX2, X2, _, _, _ = linregress(bZ2, bX2)
            sY2, Y2, _, _, _ = linregress(bZ2, bY2)

            v1, v2 = np.array([sX1, sY1, 1]), np.array([sX2, sY2, 1])
            cos_theta = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.arccos(np.clip(cos_theta, -1.0, 1.0))

            #get vertex
            diff_slope = sX1 - sX2
            with np.errstate(divide='ignore', invalid='ignore'):
                z_vertex = np.where(np.abs(diff_slope) > 1e-9, (X2 - X1) / diff_slope, np.nan)
            x_vertex = sX1*z_vertex+X1
            y_vertex = sY1*z_vertex+Y1
            vertex = np.array([x_vertex, y_vertex, z_vertex])

            gamma1 = group[group["TrackID"] == temp2["Gamma_ids"].iloc[0][0]]
            gamma2 = group[group["TrackID"] == temp2["Gamma_ids"].iloc[0][1]]
            if gamma1.empty or gamma2.empty: 
                continue
            df_g1 = TS.get_lambda_bary(shower1)
            df_g1 = df_g1.rename(columns={"bX": "bX_g1", "bY": "bY_g1", "lX": "lX_g1", "lY": "lY_g1"})
            gamma1 = gamma1.merge(df_g1, on=["dir", "Eventnumber"], how="left")
            df_g2 = TS.get_lambda_bary(shower2)
            df_g2 = df_g2.rename(columns={"bX": "bX_g2", "bY": "bY_g2", "lX": "lX_g2", "lY": "lY_g2"})
            gamma2 = gamma2.merge(df_g2, on=["dir", "Eventnumber"], how="left")
            lX_g1, lX_g2 = np.max([gamma1["lX_g1"].iloc[0], gamma2["lX_g2"].iloc[0]]), np.min([gamma1["lX_g1"].iloc[0], gamma2["lX_g2"].iloc[0]])
            lY_g1, lY_g2 = np.max([gamma1["lY_g1"].iloc[0], gamma2["lY_g2"].iloc[0]]), np.min([gamma1["lY_g1"].iloc[0], gamma2["lY_g2"].iloc[0]])
            g1X, g1Y = gamma1["bX"].iloc[0], gamma1["bY"].iloc[0]
            g2X, g2Y = gamma2["bX"].iloc[0], gamma2["bY"].iloc[0]
            res1 = np.sqrt((g1X-vertex[0])**2+(g1Y-vertex[1])**2)
            res2 = np.sqrt((g2X-vertex[0])**2+(g2Y-vertex[1])**2)

            pi0 = group[group["TrackID"] == temp2["Pi0_id"].iloc[0]]
            if pi0.empty: 
                continue
            pi0_X, pi0_Y = pi0["bX"].iloc[0], pi0["bY"].iloc[0]
            res3 = np.sqrt((pi0_X-vertex[0])**2+(pi0_Y-vertex[1])**2)

            temp = data[(data["Eventnumber"]==event)&(data["dir"]==directory)]
            if temp.empty: 
                continue
            else: 
                nuE, piE = temp["nuE"].iloc[0], temp["piE"].iloc[0]
                lX, lY = temp["lX"].iloc[0], temp["lY"].iloc[0]

            results.append({
                "Eventnumber": event,
                "dir": directory,
                "angle": angle,
                "res3": res3,
                "nuE": nuE,
                "piE": piE,
                "lX": lX,
                "lY": lY,
                "lX_g1": lX_g1,
                "lX_g2": lX_g2,
                "lY_g1": lY_g1,
                "lY_g2": lY_g2,
                "hitcount1": len(shower1),
                "hitcount2": len(shower2),
                "starting_film": pi0["starting_film"].iloc[0]
            })
        df_results = pd.DataFrame(results)
        return df_results
    
    def get_epi0_anglevertex_reconstructed(self, data, data_global, data_shower, data_shower_e, GS):
        results_list = []
        for (directory, event), group in data_shower.groupby(["dir", "Eventnumber"]):
            #get angle
            pi0_shower = group.dropna(subset=["bX_perfilm", "bY_perfilm", "film"])
            bX_pi0, bY_pi0, bZ_pi0 = pi0_shower["bX_perfilm"], pi0_shower["bY_perfilm"], pi0_shower["film"]
            if (len(bX_pi0.value_counts()) < 2) or (len(bY_pi0.value_counts()) < 2):
                continue
            sX_pi0, X_pi0, _, _, _ = linregress(bZ_pi0, bX_pi0)
            sY_pi0, Y_pi0, _, _, _ = linregress(bZ_pi0, bY_pi0)
            
            e_shower = data_shower_e[(data_shower_e["Eventnumber"]==event)&(data_shower_e["dir"]==directory)]
            e_shower = e_shower.dropna(subset=["bX_perfilm", "bY_perfilm", "film"])
            bX_e, bY_e, bZ_e = e_shower["bX_perfilm"], e_shower["bY_perfilm"], e_shower["film"]
            if (len(bX_e.value_counts()) < 2) or (len(bY_e.value_counts()) < 2):
                continue
            sX_e, X_e, _, _, _ = linregress(bZ_e, bX_e)
            sY_e, Y_e, _, _, _ = linregress(bZ_e, bY_e)
            
            v1, v2 = np.array([sX_pi0, sY_pi0, 1]), np.array([sX_e, sY_e, 1])
            cos_theta = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.arccos(np.clip(cos_theta, -1.0, 1.0))
            
            #get vertex and residual
            diff_slope = sX_pi0 - sX_e
            with np.errstate(divide='ignore', invalid='ignore'):
                z_vertex = np.where(np.abs(diff_slope) > 1e-9, (X_e - X_pi0) / diff_slope, np.nan)
            x_vertex = sX_pi0*z_vertex+X_pi0
            y_vertex = sY_pi0*z_vertex+Y_pi0
            vertex = np.array([x_vertex, y_vertex, z_vertex])
            
            ids = GS[(GS["Eventnumber"]==event)&(GS["dir"]==directory)]
            if ids.empty: continue
            pi0 = group[group["TrackID"] == ids["Pi0_id"].iloc[0]]
            if pi0.empty: continue
            pi0_X, pi0_Y = pi0["bX"].iloc[0], pi0["bY"].iloc[0]
            res_pi0 = np.sqrt((pi0_X-vertex[0])**2+(pi0_Y-vertex[1])**2)
            
            e = e_shower[(e_shower["TrackID"]==1)&(e_shower["MotherID"]==0)&(e_shower["pdg_code"].isin([11,-11]))]
            if e.empty: continue
            e_X, e_Y = e["bX"].iloc[0], e["bY"].iloc[0]
            res_e = np.sqrt((e_X-vertex[0])**2+(e_Y-vertex[1])**2)
            
            results_list.append({
                "Eventnumber": event,
                "dir": directory,
                "angle_epi0": angle,
                "res_pi0": res_pi0,
                "res_e": res_e})
        temp = pd.DataFrame(results_list)
        return data.merge(temp, on=["dir", "Eventnumber"], how="left")
    
HS = characterize_HS(det_limits)
TS = transverse_properties([])
GD = global_data()
GD_gg = global_data_gammagamma()