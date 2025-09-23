import sys
sys.path.append("../Include")

import numpy as np
import pandas as pd

from Functions import *

import polars as pl
pl.Config.set_tbl_rows(100)
pl.Config.set_tbl_cols(-1)
pl.Config.set_fmt_float(fmt = "full")

import h5py

from datetime import datetime

import matplotlib as mpl
import matplotlib.pyplot as plt
props = dict(boxstyle = "round", facecolor = "wheat", alpha = 0.5)
plt.rc("axes", labelsize = 12)
cmap = "inferno"

cmap_custom_fom_cbar = mpl.colors.ListedColormap(["black", "orange"])   
bounds_custom_fom_cbar = [0, 0.6, 1.0]
norm_custom_fom_cbar = mpl.colors.BoundaryNorm(bounds_custom_fom_cbar, cmap_custom_fom_cbar.N)

cmap_custom_overlap_cbar = mpl.colors.ListedColormap(["orange", "purple", "black"])   
bounds_custom_overlap_cbar = [0, 10, 46.5, 100]
norm_custom_overlap_cbar = mpl.colors.BoundaryNorm(bounds_custom_overlap_cbar, cmap_custom_overlap_cbar.N)

from pathlib import Path
import re

from icecube import dataio, hdfwriter, simclasses
from icecube.icetray import I3Tray, OMKey
from icecube.tableio import I3TableWriter
from icecube.hdfwriter import I3HDFTableService

############################################################################

primaries = ["Fe"]
energies = ["7.0"]

output_root_dir = "/Users/antoninkravka/Desktop/akravka"

le_dataset_num = {"p": "22570", "Fe": "22586"}
he_dataset_num = {
    "p": {
        "7.5": "22899",
        "7.6": "22900",
        "7.7": "22919",
        "7.8": "22920",
        "7.9": "22921"
    },
    "Fe": {
        "7.5": "22888",
        "7.6": "22891",
        "7.7": "22892",
        "7.8": "22893",
        "7.9": "22894"
    }
} 

keys = ["I3TopInjectorInfo", "MCPrimary", "IceTopComponentPulses_Electron", "IceTopComponentPulses_ElectronFromChargedMesons", "IceTopComponentPulses_Gamma", "IceTopComponentPulses_GammaFromChargedMesons", "IceTopComponentPulses_Muon", "IceTopMCTree"]

############################################################################

no_bins = 70
charge_limits = [-2.5, 1.5]

############################################################################

# bins = np.arange(charge_limits[0], charge_limits[1], (charge_limits[1] - charge_limits[0])/no_bins)

df_best_results = []

for primary in primaries:

    for energy in energies:

        if primary == "proton": primary_particle_dirname = "p"
        else: primary_particle_dirname = primary

        output_dir = f"{output_root_dir}/{primary_particle_dirname}/{energy}"
        makedirs(output_dir, exist_ok = True)

        print(f"{primary}/{energy}")

        df_header = pl.read_parquet(f"Detector_IC86_2018_SIBYLL2.3d_{primary}_{energy}-parquet/MCPrimary.parquet").rename({
            "x": "x_c",
            "y": "y_c",
            "z": "z_c",
            "time": "t_c",
            "zenith": "prim_zenith",
            "azimuth": "prim_azimuth",
            "energy": "prim_energy",
        }).select(["Run", "Event", "SubEvent", "x_c", "y_c", "z_c", "t_c", "prim_zenith", "prim_azimuth", "prim_energy", "weights"])

        df_cp_mu = pl.read_parquet(f"{output_dir}/Detector_IC86_2018_SIBYLL2.3d_{primary}_{energy}-parquet/IceTopComponentPulses_Muon.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])

        df_cp_el = pl.read_parquet(f"{output_dir}/Detector_IC86_2018_SIBYLL2.3d_{primary}_{energy}-parquet/IceTopComponentPulses_Electron.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])

        df_cp_mu = df_header.join(df_cp_mu, on = ["Run", "Event", "SubEvent"], how = "inner")
        df_cp_em = df_header.join(df_cp_em, on = ["Run", "Event", "SubEvent"], how = "inner")

        i3file_gcd = dataio.I3File("/cvmfs/icecube.opensciencegrid.org/users/aleszczynska/gcd-files/GeoCalibDetectorStatus_2018.Run131694.T00S1.Pass2_V1b_Snow181104.i3.gz")

        for frame in i3file_gcd:

            if "I3Geometry" in frame: tank_info_table = frame["I3Geometry"].omgeo
            if "I3Calibration" in frame: 
                vem_calibration = frame["I3Calibration"].vem_cal
                tank_vem_cal_table = {omkey: cal.pe_per_vem/cal.corr_factor for omkey, cal in vem_calibration}

        def Coordinates(string, om):

            omkey = OMKey(string, om)
            tank_info = tank_info_table[omkey]

            x = tank_info.position[0]
            y = tank_info.position[1]
            z = tank_info.position[2] 

            return x, y, z

        def Vem_Cal(string, om, charge):

            omkey = OMKey(string, om)
            tank_vem_cal = tank_vem_cal_table[omkey]

            charge_vem = charge/tank_vem_cal

            return charge_vem

        df_cp_mu = df_cp_mu.with_columns(
            x = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[0], return_dtype = pl.Float32),
            y = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[1], return_dtype = pl.Float32),
            charge_vem =  pl.struct(["string", "om", "charge"]).map_elements(lambda col: Vem_Cal(col["string"], col["om"], col["charge"]), return_dtype = pl.Float32)
        ).with_columns(
            r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[0],
            delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2],
            primary_zenith_degrees = np.degrees(pl.col("prim_zenith")),
            log10_charge_vem = np.log10(pl.col("charge_vem"))
        ).with_columns(
            t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
        )

        df_cp_em = df_cp_em.with_columns(
            x = pl.struct(["string","om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[0], return_dtype = pl.Float32),
            y = pl.struct(["string","om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[1], return_dtype = pl.Float32),
            charge_vem =  pl.struct(["string", "om", "charge"]).map_elements(lambda col: Vem_Cal(col["string"], col["om"], col["charge"]), return_dtype = pl.Float32)
        ).with_columns(
            r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[0],
            delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2],
            primary_zenith_degrees = np.degrees(pl.col("prim_zenith")),
            log10_charge_vem = np.log10(pl.col("charge_vem"))
        ).with_columns(
            t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
        )

        df_cp_mu = df_cp_mu.select(["primary_zenith_degrees", "r_sp", "t_rec", "log10_charge_vem", "weights"]).rename({"primary_zenith_degrees": "prim_zenith"})
        df_cp_em = df_cp_em.select(["primary_zenith_degrees", "r_sp", "t_rec", "log10_charge_vem", "weights"]).rename({"primary_zenith_degrees": "prim_zenith"})

        theta_ranges = [0, 27, 40, 53, 65]
        r_cuts = np.arange(0, 1050, 50)
        t_cuts = np.arange(0, 2050, 50)
        log10_charge_cuts = np.arange(-1.0, 1.1, 0.1)

        for theta_1, theta_2 in zip(theta_ranges[:-1], theta_ranges[1:]):

            r_cuts_selected_theta = []
            t_cuts_selected_theta = []
            log10_charge_cuts_1_selected_theta = []
            log10_charge_cuts_2_selected_theta = []
            mu_rates_theta = []
            mu_fractions_theta = []

            theta_mask = (pl.col("prim_zenith") >= theta_1) & (pl.col("prim_zenith") < theta_2)
            df_cp_mu_theta = df_cp_mu.filter(theta_mask)
            df_cp_em_theta = df_cp_em.filter(theta_mask)

            for r_cut in tqdm(r_cuts, total = len(r_cuts)):

                r1_mask = (pl.col("r_sp") >= r_cut)
                df_cp_mu_r1 = df_cp_mu_theta.filter(r1_mask)
                df_cp_em_r1 = df_cp_em_theta.filter(r1_mask)
                if df_cp_mu_r1.is_empty() and df_cp_em_r1.is_empty(): continue

                for t_cut in t_cuts:

                    t1_mask = (pl.col("t_rec") <= t_cut)
                    df_cp_mu_t1 = df_cp_mu_r1.filter(t1_mask)
                    df_cp_em_t1 = df_cp_em_r1.filter(t1_mask)  
                    if df_cp_mu_t1.is_empty() and df_cp_em_t1.is_empty(): continue            
                        
                    for k, log10_charge_cut_1 in enumerate(log10_charge_cuts[:-1]):
                    
                        c1_mask = (pl.col("log10_charge_vem") >= log10_charge_cut_1)
                        df_cp_mu_c1 = df_cp_mu_t1.filter(c1_mask)
                        df_cp_em_c1 = df_cp_em_t1.filter(c1_mask)
                        if df_cp_mu_c1.is_empty() and df_cp_em_c1.is_empty(): continue

                        for log10_charge_cut_2 in log10_charge_cuts[k+1:]:

                            c2_mask = (pl.col("log10_charge_vem") <= log10_charge_cut_2)
                            df_cp_mu_c2 = df_cp_mu_c1.filter(c2_mask)
                            df_cp_em_c2 = df_cp_em_c1.filter(c2_mask)  
                            if df_cp_mu_c2.is_empty() and df_cp_em_c2.is_empty(): continue

                            sum_weights_mu = df_cp_mu_c2.select(pl.sum("weights")).item() or 0.0
                            sum_weights_em = df_cp_em_c2.select(pl.sum("weights")).item() or 0.0

                            if (sum_weights_mu + sum_weights_em) == 0: continue

                            mu_rate, mu_fraction = Calculate_Muon_Rate_and_Fraction(sum_weights_mu, sum_weights_em)

                            if mu_fraction < 90: continue

                            r_cuts_selected_theta.append(r_cut)
                            t_cuts_selected_theta.append(t_cut)
                            log10_charge_cuts_1_selected_theta.append(log10_charge_cut_1)
                            log10_charge_cuts_2_selected_theta.append(log10_charge_cut_2)
                            mu_rates_theta.append(mu_rate)
                            mu_fractions_theta.append(mu_fraction)

            df_results_theta = pl.DataFrame({
                "r_cuts": r_cuts_selected_theta,
                "t_cuts": t_cuts_selected_theta,
                "log10_charge_cuts_1": log10_charge_cuts_1_selected_theta,
                "log10_charge_cuts_2": log10_charge_cuts_2_selected_theta,
                "mu_rates": mu_rates_theta,
                "mu_fractions": mu_fractions_theta
            }).cast({
                "r_cuts": pl.UInt16,
                "t_cuts": pl.UInt16,
                "log10_charge_cuts_1": pl.Float32,
                "log10_charge_cuts_2": pl.Float32,
                "mu_rates": pl.Float32,
                "mu_fractions": pl.Float32,
            })

            if df_results_theta.is_empty(): continue

            df_best_result_theta = df_results_theta.sort(
                by = ["mu_rates", "r_cuts", "t_cuts", "log10_charge_cuts_1", "log10_charge_cuts_2", "mu_fractions"],
                descending = [True, False, True, False, True, True]
            ).head(1).with_columns(
                primary = pl.lit(primary),
                energy = pl.lit(energy).cast(pl.Float32).round(1),
                theta = pl.lit((theta_1 + theta_2)/2).cast(pl.Float32)
            ).select(["primary", "energy", "theta", "r_cuts", "t_cuts", "log10_charge_cuts_1", "log10_charge_cuts_2", "mu_fractions", "mu_rates"])

            df_best_results.append(df_best_result_theta)

            print(df_best_result_theta)

df_best_results = pl.concat(df_best_results)

df_best_results.write_parquet("/home/akravka/Signal_Analysis/best_cuts_new.parquet")

df = pl.read_parquet("/home/akravka/Signal_Analysis/best_cuts_new.parquet")

df_proton = df.filter(pl.col("primary") == "proton")
df_iron = df.filter(pl.col("primary") == "Fe")

energy_proton = np.round(df_proton.get_column("energy").to_numpy(), 1)
theta_proton = df_proton.get_column("theta").to_numpy()
r_cuts_proton = df_proton.get_column("r_cuts").to_numpy()
t_cuts_proton = df_proton.get_column("t_cuts").to_numpy()
charge_cuts_1_proton = 10**(df_proton.get_column("log10_charge_cuts_1").to_numpy())
charge_cuts_2_proton = 10**(df_proton.get_column("log10_charge_cuts_2").to_numpy())

energy_iron = np.round(df_iron.get_column("energy").to_numpy(), 1)
theta_iron = df_iron.get_column("theta").to_numpy()
r_cuts_iron = df_iron.get_column("r_cuts").to_numpy()
t_cuts_iron = df_iron.get_column("t_cuts").to_numpy()
charge_cuts_1_iron = 10**(df_iron.get_column("log10_charge_cuts_1").to_numpy())
charge_cuts_2_iron = 10**(df_iron.get_column("log10_charge_cuts_2").to_numpy())

fig, axs = plt.subplots(4, 1, sharex = True, figsize = (15, 10))

axs[0].scatter(energy_proton[theta_proton == 13.5], r_cuts_proton[theta_proton == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[0].scatter(energy_proton[theta_proton == 33.5], r_cuts_proton[theta_proton == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[0].scatter(energy_proton[theta_proton == 46.5], r_cuts_proton[theta_proton == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[0].scatter(energy_proton[theta_proton == 59], r_cuts_proton[theta_proton == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[0].set_ylabel("lower distance cut [m]")

axs[1].scatter(energy_proton[theta_proton == 13.5], t_cuts_proton[theta_proton == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[1].scatter(energy_proton[theta_proton == 33.5], t_cuts_proton[theta_proton == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[1].scatter(energy_proton[theta_proton == 46.5], t_cuts_proton[theta_proton == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[1].scatter(energy_proton[theta_proton == 59], t_cuts_proton[theta_proton == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[1].legend()
axs[1].set_ylabel("upper time cut [ns]")

axs[2].scatter(energy_proton[theta_proton == 13.5], charge_cuts_1_proton[theta_proton == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[2].scatter(energy_proton[theta_proton == 33.5], charge_cuts_1_proton[theta_proton == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[2].scatter(energy_proton[theta_proton == 46.5], charge_cuts_1_proton[theta_proton == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[2].scatter(energy_proton[theta_proton == 59], charge_cuts_1_proton[theta_proton == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[2].set_ylabel("lower signal cut [VEM]")

axs[3].scatter(energy_proton[theta_proton == 13.5], charge_cuts_2_proton[theta_proton == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[3].scatter(energy_proton[theta_proton == 33.5], charge_cuts_2_proton[theta_proton == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[3].scatter(energy_proton[theta_proton == 46.5], charge_cuts_2_proton[theta_proton == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[3].scatter(energy_proton[theta_proton == 59], charge_cuts_2_proton[theta_proton == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[3].set_ylabel("upper signal cut [VEM]")

axs[3].set_xlabel(r"$\log_{10}(E/$GeV)")
plt.tight_layout()
fig.savefig(f"/home/akravka/signal_cuts_energy_all_zenith_all_proton_new.png")


fig, axs = plt.subplots(4, 1, sharex = True, figsize = (15, 10))

axs[0].scatter(energy_iron[theta_iron == 13.5], r_cuts_iron[theta_iron == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[0].scatter(energy_iron[theta_iron == 33.5], r_cuts_iron[theta_iron == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[0].scatter(energy_iron[theta_iron == 46.5], r_cuts_iron[theta_iron == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[0].scatter(energy_iron[theta_iron == 59], r_cuts_iron[theta_iron == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[0].set_ylabel("lower distance cut [m]")

axs[1].scatter(energy_iron[theta_iron == 13.5], t_cuts_iron[theta_iron == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[1].scatter(energy_iron[theta_iron == 33.5], t_cuts_iron[theta_iron == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[1].scatter(energy_iron[theta_iron == 46.5], t_cuts_iron[theta_iron == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[1].scatter(energy_iron[theta_iron == 59], t_cuts_iron[theta_iron == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[1].legend()
axs[1].set_ylabel("upper time cut [ns]")

axs[2].scatter(energy_iron[theta_iron == 13.5], charge_cuts_1_iron[theta_iron == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[2].scatter(energy_iron[theta_iron == 33.5], charge_cuts_1_iron[theta_iron == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[2].scatter(energy_iron[theta_iron == 46.5], charge_cuts_1_iron[theta_iron == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[2].scatter(energy_iron[theta_iron == 59], charge_cuts_1_iron[theta_iron == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[2].set_ylabel("lower signal cut [VEM]")

axs[3].scatter(energy_iron[theta_iron == 13.5], charge_cuts_2_iron[theta_iron == 13.5], color = "red", marker = "o", label = rf"$\theta \in (0^\circ,$ $27^\circ)$")
axs[3].scatter(energy_iron[theta_iron == 33.5], charge_cuts_2_iron[theta_iron == 33.5], color = "blue", marker = "v", label = rf"$\theta \in (27^\circ,$ $40^\circ)$")
axs[3].scatter(energy_iron[theta_iron == 46.5], charge_cuts_2_iron[theta_iron == 46.5], color = "black", marker = "+", label = rf"$\theta \in (40^\circ,$ $53^\circ)$")
axs[3].scatter(energy_iron[theta_iron == 59], charge_cuts_2_iron[theta_iron == 59], color = "orange", marker = "^", label = rf"$\theta \in (53^\circ,$ $65^\circ)$")
axs[3].set_ylabel("upper signal cut [VEM]")

axs[3].set_xlabel(r"$\log_{10}(E/$GeV)")
plt.tight_layout()
fig.savefig(f"/home/akravka/signal_cuts_energy_all_zenith_all_iron_new.png")