import sys
sys.path.append("./Include")

import numpy as np
import pandas as pd

from Functions import *

import polars as pl
pl.Config.set_tbl_rows(200)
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
bounds_custom_overlap_cbar = [0, 10, 25, 100]
norm_custom_overlap_cbar = mpl.colors.BoundaryNorm(bounds_custom_overlap_cbar, cmap_custom_overlap_cbar.N)

from pathlib import Path
import re

from icecube import dataio, hdfwriter, simclasses
from icecube.icetray import I3Tray, OMKey
from icecube.tableio import I3TableWriter
from icecube.hdfwriter import I3HDFTableService

############################################################################

parquet_root_dir = "/data/user/akravka/MPD/IceTop/Data"

primaries = ["p", "Fe"]
energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

############################################################################

no_bins = 70
charge_limits = [-2.5, 1.5]

############################################################################

bins = np.arange(charge_limits[0], charge_limits[1], (charge_limits[1] - charge_limits[0])/no_bins)

dfs = []

for string in range(1, 82):

    for om in [61, 63]:

        for primary in primaries:

            for energy in energies:

                print(f"{primary}/{energy}")

                parquet_dir = f"{parquet_root_dir}/{primary}/{energy}"
                makedirs(parquet_dir, exist_ok = True)

                df_header = pl.read_parquet(f"{parquet_dir}/Detector_IC86_corsika_icetop_{primary}_{energy}-parquet/MCPrimary.parquet").rename({
                    "x": "x_c",
                    "y": "y_c",
                    "z": "z_c",
                    "time": "t_c",
                    "zenith": "prim_zenith",
                    "azimuth": "prim_azimuth",
                    "energy": "prim_energy",
                    "type": "prim_type"
                }).select(["Run", "Event", "SubEvent", "x_c", "y_c", "z_c", "t_c", "prim_zenith", "prim_azimuth", "prim_energy", "prim_type", "weights"])

                df_header = Fix_Event_Number(df_header, header = True)

                df_cp_mu = pl.read_parquet(f"{parquet_dir}/Detector_IC86_corsika_icetop_{primary}_{energy}-parquet/IceTopComponentPulses_Muon.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])
                df_cp_mu = Fix_Event_Number(df_cp_mu)

                df_cp_el = pl.read_parquet(f"{parquet_dir}/Detector_IC86_corsika_icetop_{primary}_{energy}-parquet/IceTopComponentPulses_Electron.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])
                df_cp_el = Fix_Event_Number(df_cp_el)
                df_cp_el_chm = pl.read_parquet(f"{parquet_dir}/Detector_IC86_corsika_icetop_{primary}_{energy}-parquet/IceTopComponentPulses_ElectronFromChargedMesons.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])
                df_cp_el_chm = Fix_Event_Number(df_cp_el_chm)
                df_cp_gamma = pl.read_parquet(f"{parquet_dir}/Detector_IC86_corsika_icetop_{primary}_{energy}-parquet/IceTopComponentPulses_Gamma.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])
                df_cp_gamma = Fix_Event_Number(df_cp_gamma)
                df_cp_gamma_chm = pl.read_parquet(f"{parquet_dir}/Detector_IC86_corsika_icetop_{primary}_{energy}-parquet/IceTopComponentPulses_GammaFromChargedMesons.parquet").filter(pl.col("charge") > 0).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])
                df_cp_gamma_chm = Fix_Event_Number(df_cp_gamma_chm)

                df_cp_em = pl.concat([df_cp_el, df_cp_el_chm, df_cp_gamma, df_cp_gamma_chm]).sort(by = ["Run", "Event", "SubEvent", "string", "om"])

                df_cp_mu = df_header.join(df_cp_mu, on = ["Run", "Event", "SubEvent"], how = "inner")
                df_cp_em = df_header.join(df_cp_em, on = ["Run", "Event", "SubEvent"], how = "inner")
                df_cp = pl.concat([df_cp_mu, df_cp_em])

                i3file_gcd = dataio.I3File("/cvmfs/icecube.opensciencegrid.org/users/aleszczynska/gcd-files/GeoCalibDetectorStatus_2018.Run131694.T00S1.Pass2_V1b_Snow181104.i3.gz")

                for frame in i3file_gcd:

                    if "I3Geometry" in frame: tank_info_table = frame["I3Geometry"].omgeo
                    if "I3Calibration" in frame: 
                        vem_calibration = frame["I3Calibration"].vem_cal
                        tank_vem_cal_table = {omkey: cal.pe_per_vem/cal.corr_factor for omkey, cal in vem_calibration}
                        test1 = {omkey: cal.pe_per_vem for omkey, cal in vem_calibration}
                        test2 = {omkey: cal.corr_factor for omkey, cal in vem_calibration}
                        print(test2)
                        sys.exit(0)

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

                df_cp = df_cp.filter((pl.col("string") == string) & (pl.col("om") == om)).with_columns(
                    x = pl.struct(["string","om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[0], return_dtype = pl.Float32),
                    y = pl.struct(["string","om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[1], return_dtype = pl.Float32),
                    charge_vem =  pl.struct(["string", "om", "charge"]).map_elements(lambda col: Vem_Cal(col["string"], col["om"], col["charge"]), return_dtype = pl.Float32)
                ).with_columns(
                    r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[0],
                    delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2]
                ).with_columns(
                    t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
                )

                dfs.append(df_cp)

        df_cp = pl.concat(dfs)

        fig, ax = plt.subplots()
        ax.hist(df_cp.get_column("charge").to_numpy(), bins = np.arange(0, 500, 1), histtype = "step")
        plt.tight_layout()
        fig.savefig(f"/home/akravka/s{string}_d{om}")
        plt.close(fig)



        


        