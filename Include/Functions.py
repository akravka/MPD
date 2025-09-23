#!/usr/bin/python

from os import walk, makedirs, remove, rmdir
from os.path import join, exists
from shutil import rmtree, copytree

import sys
import gc
import tables
import simweights
import joblib

from icecube import dataio, topsimulator, dataclasses
from icecube.icetray import OMKey, I3Frame

from datetime import datetime
from tqdm import tqdm

import uproot

import numpy as np
np.seterr(all = 'ignore')
import pandas as pd
import polars as pl

from scipy.optimize import curve_fit
from scipy.stats import chi2 as chi2_dist, exponnorm, gaussian_kde
from scipy.special import ndtr
from scipy.signal import find_peaks

from Parameters_Constants import *
import json

# -----------------------------------------------------------
# General data management
# -----------------------------------------------------------

def Copy_and_Overwrite(from_path, to_path):
    
    if exists(to_path): rmtree(to_path)
    copytree(from_path, to_path)

# -----------------------------------------------------------
# Geometry computations
# -----------------------------------------------------------

def Distance_from_Shower_Axis(x, x_c, y, y_c, n_x = False, n_y = False, theta = False, phi = False):

    if n_x is not False and n_y is not False: 

        n_x = n_x
        n_y = n_y

    elif theta is not False and phi is not False:

        n_x = np.sin(theta)*np.cos(phi)
        n_y = np.sin(theta)*np.sin(phi)

    abs_x_sq = np.power((x - x_c), 2) + np.power((y - y_c), 2)

    n_prod_x = n_x * (x - x_c) + n_y * (y - y_c)

    r_sp = np.sqrt(abs_x_sq - np.power(n_prod_x, 2))

    return r_sp

def Polar_Coordinates(x, x_c, y, y_c, theta, phi):

    x_sp = (x - x_c)*np.cos(theta)*np.cos(phi) + (y - y_c)*np.cos(theta)*np.sin(phi)
    y_sp = - (x - x_c)*np.sin(phi) + (y - y_c)*np.cos(phi)

    r_sp = np.sqrt(np.power(x_sp, 2) + np.power(y_sp, 2))
    csi = np.arctan2(y_sp, x_sp)
    delta = r_sp*np.tan(theta)*np.cos(csi)

    return r_sp, csi, delta

def IceTop_Tank_Coordinates():

    i3file_gcd = dataio.I3File("/cvmfs/icecube.opensciencegrid.org/users/aleszczynska/gcd-files/GeoCalibDetectorStatus_2018.Run131694.T00S1.Pass2_V1b_Snow181104.i3.gz")

    for frame in i3file_gcd:
        if "I3Geometry" in frame: tank_info_table = frame["I3Geometry"].omgeo

    tank_id_array = []
    tank_coords_array = []

    for i in range(1, 82):

        for j in range(61, 65):

            tank_omkey = OMKey(i, j)
            tank_info = tank_info_table[tank_omkey]

            x = tank_info.position[0]
            y = tank_info.position[1]
            z = tank_info.position[2] 

            tank_id = [i, j]
            tank_coords = [x, y, z]

            tank_id_array.append(tank_id)
            tank_coords_array.append(tank_coords)

    return tank_id_array, tank_coords_array

# -----------------------------------------------------------
# Time computations
# -----------------------------------------------------------

def Timestamp(i3Time, unit = "s"):

    i3Time_string_array = str(i3Time).split(".")

    i3Time_string_seconds = i3Time_string_array[0]
    timestamp_seconds = int(datetime.timestamp(datetime.strptime(i3Time_string_seconds, "%Y-%m-%d %H:%M:%S")))

    fractions_string_array = i3Time_string_array[1].split(",")

    if unit == "s": remainder = 0
    elif unit == "ms": remainder = int(fractions_string_array[0])
    elif unit == "us": remainder = int(f"{fractions_string_array[0]}{fractions_string_array[1]}")
    elif unit == "ns": remainder = int(f"{fractions_string_array[0]}{fractions_string_array[1]}{fractions_string_array[2]}")

    return timestamp_seconds, remainder

def Shower_Front_Shape(R):

    a = 0.0004823
    b = 19.41
    sigma = 83.5

    delta_t = (a*(R**2)) + (b*(1 - np.exp(-(R**2)/(2*(sigma**2)))))

    return delta_t

def Time_Model(t_0, x, x_c, y, y_c, n_x, n_y):

    c = 0.299792458

    dot_product = (x - x_c)*n_x + (y - y_c)*n_y

    R = Distance_from_Shower_Axis(x, x_c, y, y_c, n_x, n_y)

    delta_t = Shower_Front_Shape(R)

    t = t_0 + dot_product/c + delta_t

    return t

# -----------------------------------------------------------
# MPD data management
# -----------------------------------------------------------

def List_of_CORSIKA_Files(path_to_files, had_model, primary, energy, first_file_id = False, file_ids = False, n_directory = False, n_total = False):

    if n_directory and n_total: return "Set a value to EITHER n_directory OR n_total (not both)!"

    i = 0

    list_of_files = []

    for root_dir, sub_dirs, files in walk(path_to_files):

        flag = 0

        if "Condor_files" in root_dir or "Eva" in root_dir: continue

        had_model_list = had_model if isinstance(had_model, list) else [had_model]
        primary_list = primary if isinstance(primary, list) else [primary]
        energy_list = energy if isinstance(energy, list) else [energy]

        if not any(h in root_dir for h in had_model_list) or not any(p in root_dir for p in primary_list) or not any(f"logE{e}" in root_dir for e in energy_list): continue

        for file in sorted(files):

            if first_file_id not in file and flag == 0: continue
            elif first_file_id in file and flag == 0: flag = 1

            if not file_ids: pass 
            elif isinstance(file_ids, str): 

                if file_ids not in file: continue 

            elif isinstance(file_ids, list):

                if all([str(x) not in file for x in file_ids]): continue

            else: print("Need a string or a list!")

            list_of_files.append(join(root_dir, file))
            i +=  1

            if n_directory and i == n_directory: 
                i = 0
                break

            if n_total and i == n_total: 
                return sorted(list_of_files)

    if not list_of_files: return "No files found!"
    else: return sorted(list_of_files)

def Shower_Params(File_Name):
    
    if "QGSJET" in File_Name: model = "QGSJET"
    elif "SIBYLL" in File_Name: model = "SIBYLL"
    elif "EPOS" in File_Name: model = "EPOS"

    split_file_name = File_Name.split("_")

    primary = split_file_name[-2]

    run = split_file_name[-4][3:]

    params = {"model": model, "primary": primary, "run": run}
    
    return params

def Open_File_Create_Dataframe(file, var_names, r_cut = 0, t_cut = 0, E_cut = 0):

    with uproot.open(f"{file}:tMPD_shower1") as f:

        logE = f["LogPrimE"].array(library = "np")[0]
        zenith = f["Zenith"].array(library = "np")[0]
        azimuth = f["Azimuth"].array(library = "np")[0]

        data = f.arrays(var_names, f"(r_f_SP >= {r_cut}) & (ct_rec/{c} >= {t_cut}) & (Ef > {E_cut}) & (zMUADDI > 0)", library = "np")

    data = pl.DataFrame(data)
        
    shower_params = Shower_Params(file)
    data = data.with_columns(
        model = pl.lit(shower_params["model"]),
        primary = pl.lit(shower_params["primary"]),
        logE = logE,
        zenith = zenith,
        azimuth = azimuth,
        Run = pl.lit(shower_params["run"]).cast(pl.UInt32)
    )

    return data

def Load_Data_from_TTrees(path, had_model, primary, energy, first_file_id, no_files, var_names, cuts, file_ids):

    file_list = List_of_CORSIKA_Files(path, had_model, primary, energy, first_file_id = first_file_id, file_ids = file_ids, n_directory = no_files)

    file_list_subsets = []
    invalid_files = {"File": [], "Error": []}

    while len(file_list) > 50:

        file_list_subsets.append(file_list[:50])
        file_list = file_list[50:]

    file_list_subsets.append(file_list)

    df_list = []

    for i, file_list_subset in enumerate(file_list_subsets):

        print(f"Loading subset {i + 1}:")

        df_list_subset = []

        iter = tqdm(file_list_subset)
        for file in iter:

            iter.set_description(file.rpartition("MPD_")[2])

            try:
                df_individual_shower = Open_File_Create_Dataframe(file, var_names, cuts[0], cuts[1], cuts[2])
                df_list_subset.append(df_individual_shower)
            except Exception as error:
                invalid_files["File"].append(file)
                invalid_files["Error"].append(error)

        df_subset = pl.concat(df_list_subset)
        df_list.append(df_subset)

    df_final = pl.concat(df_list)

    print(pl.DataFrame(invalid_files))

    return df_final

def Create_DataFrames(initial_parameters, file_ids = False, train = False, validation = False, test = False):

    dfs_to_create = []

    if train: dfs_to_create.append("Train")
    if validation: dfs_to_create.append("Validation")
    if test: dfs_to_create.append("Test")

    final_dfs = []

    for df_type in dfs_to_create:

        print(f"\n\n{df_type} files:\n")
        df = Load_Data_from_TTrees(initial_parameters[0], initial_parameters[1][df_type], initial_parameters[2][df_type], initial_parameters[3][df_type], initial_parameters[4][df_type], initial_parameters[5][df_type], initial_parameters[6], [initial_parameters[7][df_type], initial_parameters[8][df_type], initial_parameters[9][df_type]], file_ids)

        final_dfs.append(df)

    if len(final_dfs) == 1: final_dfs = final_dfs[0]

    print("\n")

    return final_dfs

def Create_Test_DataFrame_IceTopMCTree(parquet_file_dir):

    df_header = pl.read_parquet(f"{parquet_file_dir}/MCPrimary.parquet")

    df_header = df_header.rename({
        "time": "t_c",
        "x": "x_c",
        "y": "y_c",
        "zenith": "prim_zenith",
        "azimuth": "prim_azimuth",
    })
    df_header = df_header.drop(["SubEventStream", "exists", "z", "energy", "speed", "length", "pdg_encoding", "type", "shape", "location", "fit_status"])

    df_mct_mu = pl.read_parquet(f"{parquet_file_dir}/IceTopMCTree.parquet")
    df_mct_mu = df_mct_mu.filter((pl.col("type") == 13) | (pl.col("type") == -13))
    df_mct_mu = df_mct_mu.rename({
        "x": "x_f",
        "y": "y_f",
        "z": "z_f",
        "time": "t",
        "zenith": "part_zenith",
        "azimuth": "part_azimuth",
    })
    df_mct_mu = df_mct_mu.drop(["SubEventStream", "exists", "depth", "energy", "speed", "length", "pdg_encoding", "type", "shape", "location", "fit_status"])

    df_mct_mu = df_header.join(df_mct_mu, on = ["Run", "Event", "SubEvent"], how = "inner")

    return df_mct_mu

def Create_Test_DataFrame_Component_Pulses(initial_parameters):

    parquet_file_dir, radial_distance_cut, arrival_time_cut = initial_parameters

    df_header = pl.read_parquet(f"{parquet_file_dir}/MCPrimary.parquet")

    df_header = df_header.rename({
        "time": "t_c",
        "x": "x_c",
        "y": "y_c",
        "z": "z_c",
        "zenith": "prim_zenith",
        "azimuth": "prim_azimuth",
        "energy": "prim_energy",
        "type": "prim_type"
    })

    df_cp_mu = pl.read_parquet(f"{parquet_file_dir}/IceTopComponentPulses_Muon.parquet")
    df_cp_mu = df_cp_mu.filter(pl.col("charge") > 0)

    df_cp_mu = df_header.join(df_cp_mu, on = ["Run", "Event", "SubEvent", "SubEventStream", "exists"], how = "inner").drop(["SubEventStream", "exists", "z_c", "speed", "length", "pdg_encoding", "prim_energy", "prim_type", "pmt", "width", "shape", "location", "fit_status", "vector_index"])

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
        z = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[2], return_dtype = pl.Float32),
        charge_vem =  pl.struct(["string", "om", "charge"]).map_elements(lambda col: Vem_Cal(col["string"], col["om"], col["charge"]), return_dtype = pl.Float32)
    ).with_columns(
        r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[0],
        csi = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[1],
        delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2]
    ).with_columns(
        t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
    ).drop(["x", "y", "z"]).filter(
        pl.col("r_sp") > radial_distance_cut,
        pl.col("t_rec") > arrival_time_cut
    )

    return df_cp_mu

def Create_Test_DataFrame_Data_Pulses(initial_parameters):

    data_files_dir, run, radial_distance_cut, arrival_time_cut = initial_parameters

    data_file = f"{data_files_dir}/{run}/Level3_IC86.2018_data_{run}.h5"

    df_header = pl.from_pandas(pd.read_hdf(data_file, key = "Laputop")).rename({
        "time": "t_c",
        "x": "x_c",
        "y": "y_c",
        "z": "z_c",
        "zenith": "prim_zenith",
        "azimuth": "prim_azimuth",
        "energy": "prim_energy",
        "type": "prim_type"
    })

    df_data = pl.from_pandas(pd.read_hdf(data_file, key = "IceTopLaputopSeededSelectedSLC"))

    df_data = df_header.join(df_data, on = ["Run", "Event", "SubEvent", "SubEventStream", "exists"], how = "inner")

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

    df_data = df_data.with_columns(
        x = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[0], return_dtype = pl.Float32),
        y = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[1], return_dtype = pl.Float32),
        charge_vem =  pl.struct(["string", "om", "charge"]).map_elements(lambda col: Vem_Cal(col["string"], col["om"], col["charge"]), return_dtype = pl.Float32)
    ).with_columns(
        r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("primary_azimuth"))[0],
        csi = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[1],
        delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2]
    ).with_columns(
        t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
    ).filter(
        pl.col("r_sp") > radial_distance_cut,
        pl.col("t_rec") > arrival_time_cut
    )

    return df_data

def Classic_Train_Test_Split(df, test_size = 0.2, random_state = None):

    rng = np.random.default_rng(seed = random_state)
    n = df.height
    idx = np.arange(n)
    rng.shuffle(idx)

    test_n = int(n * test_size)
    test_idx = idx[:test_n]
    train_idx = idx[test_n:]

    return df[train_idx], df[test_idx]

def Train_Test_Split(df, test_size):

    train_parts = []
    test_parts = []

    df = df.with_columns(
        logE_aux = np.floor(pl.col("logE")*10)/10
    )

    for energy_value, group_df in df.group_by("logE_aux"):
        
        unique_pairs = (
            group_df.select(["Run", "Event"])
                    .unique()
                    .sort(["Run", "Event"])
        )

        split_idx = int(len(unique_pairs) * (1 - test_size))
        train_pairs_df = unique_pairs.slice(0, split_idx)
        test_pairs_df = unique_pairs.slice(split_idx)

        train_structs = pl.Series("pair", train_pairs_df.iter_rows(named = True))
        test_structs = pl.Series("pair", test_pairs_df.iter_rows(named = True))

        pair_struct = pl.struct(["Run", "Event"])

        train_mask = pair_struct.is_in(train_structs)
        train_parts.append(group_df.filter(train_mask))
        test_parts.append(group_df.filter(~train_mask))

    train_df = pl.concat(train_parts).drop("logE_aux").sort(["Run", "Event"])
    test_df = pl.concat(test_parts).drop("logE_aux").sort(["Run", "Event"])

    return train_df, test_df

# -----------------------------------------------------------
# MPD computations
# -----------------------------------------------------------

def Hits_Tank_Top(part_coords_top, part_direction_angles, tank_id, tank_coords):

    x_i, y_i, z_i = part_coords_top

    theta, phi = part_direction_angles
    theta = np.pi - theta
    phi = np.pi + phi

    v_x = np.sin(theta)*np.cos(phi)
    v_y = np.sin(theta)*np.sin(phi)
    v_z = np.cos(theta)

    x_f, y_f, z_f = tank_coords

    tank_radius = 0.91*1.15 # 15% tolerance?
    tank_height = 1.3*1.15 # 15% tolerance?

    t = (z_f - z_i)/v_z
    if t < 0: return 0

    x = x_i + t*v_x
    y = y_i + t*v_y
    r_squared = (x - x_f)**2 + (y - y_f)**2

    if r_squared <= tank_radius**2:
        #print(f"Tank {tank_id} hit from the top at r = {np.sqrt(r_squared)} m from the middle.")
        return 1

    return 0

def Hits_Tank_Side(part_coords_top, part_direction_angles, tank_id, tank_coords):

    x_i, y_i, z_i = part_coords_top

    theta, phi = part_direction_angles
    theta = np.pi - theta
    phi = np.pi + phi

    v_x = np.sin(theta)*np.cos(phi)
    v_y = np.sin(theta)*np.sin(phi)
    v_z = np.cos(theta)

    x_f, y_f, z_f = tank_coords

    tank_radius = 0.91*1.15 # 15% tolerance?
    tank_height = 1.3*1.15 # 15% tolerance?

    dx = x_i - x_f
    dy = y_i - y_f

    a = v_x**2 + v_y**2
    b = 2*(dx*v_x + dy*v_y)
    c = dx**2 + dy**2 - tank_radius**2

    discriminant = b**2 - 4*a*c
    if discriminant < 0 or a == 0:
        return 0

    t1 = (-b - np.sqrt(discriminant))/(2*a)
    t2 = (-b + np.sqrt(discriminant))/(2*a)

    for t in [t1, t2]:

        if t < 0: continue

        z = z_i + t*v_z
        z_min = z_f - tank_height
        z_max = z_f
        
        if z_min <= z <= z_max: return 1

    return 0

def Which_Tank_is_Hit(part_coords_top, part_direction_angles, all_tank_ids, all_tank_coords):

    for tank_id, tank_coords in zip(all_tank_ids, all_tank_coords):

        tank_top_hit = Hits_Tank_Top(part_coords_top, part_direction_angles, tank_id, tank_coords)

        if tank_top_hit: return tank_id
        else:

            tank_side_hit = Hits_Tank_Side(part_coords_top, part_direction_angles, tank_id, tank_coords)
            if tank_side_hit: return tank_id

    return [0, 0]

def z_to_X(z, cos_theta):

    z_ver = ((z*cos_theta) + obs_level)*100     # vertical distance in cm

    if z_ver <= atm_boundaries[0]:
        X_ver = -100.0
    elif z_ver > atm_boundaries[0] and z_ver<atm_boundaries[1]:
        X_ver = atm_parameters[0][0] + (atm_parameters[0][1]*np.exp(-z_ver/atm_parameters[0][2]))
    elif z_ver >= atm_boundaries[1] and z_ver < atm_boundaries[2]:
        X_ver = atm_parameters[1][0] + (atm_parameters[1][1]*np.exp(-z_ver/atm_parameters[1][2]))
    elif z_ver >= atm_boundaries[2] and z_ver < atm_boundaries[3]:
        X_ver = atm_parameters[2][0] + (atm_parameters[2][1]*np.exp(-z_ver/atm_parameters[2][2]))
    elif z_ver >= atm_boundaries[3] and z_ver < atm_boundaries[4]:
        X_ver = atm_parameters[3][0] + (atm_parameters[3][1]*np.exp(-z_ver/atm_parameters[3][2]))
    elif z_ver >= atm_boundaries[4]:
        X_ver = atm_parameters[4][0] - (atm_parameters[4][1]*z_ver/atm_parameters[4][2])

    X = X_ver/cos_theta

    return X

# -----------------------------------------------------------
# Metrics computations
# -----------------------------------------------------------

def Calculate_Weighted_Avg_Std(values, weights):

    avg = np.average(values, weights = weights)

    var = np.average(np.power((values - avg), 2), weights = weights)
    std = np.sqrt(var)

    return avg, std

def Calculate_Figure_of_Merit_1(values_1, weights_1, values_2, weights_2):

    try:

        avg_1, std_1 = Calculate_Weighted_Avg_Std(values_1, weights_1)
        avg_2, std_2 = Calculate_Weighted_Avg_Std(values_2, weights_2)

        if std_1 == 0 and std_2 == 0: fom = np.inf
        else: fom = np.absolute(avg_1 - avg_2)/np.sqrt(np.power(std_1, 2) + np.power(std_2, 2))

    except: fom = np.nan

    return fom

def Calculate_Figure_of_Merit_2(values_1, weights_1, values_2, weights_2):

    try:

        avg_1, std_1 = Calculate_Weighted_Avg_Std(values_1, weights_1)
        avg_2, std_2 = Calculate_Weighted_Avg_Std(values_2, weights_2)

        if std_1 == 0 and std_2 == 0: return np.inf, f"{np.inf}"
        else: delta = np.absolute(avg_1 - avg_2)/np.sqrt(np.power(std_1, 2) + np.power(std_2, 2))

        N_total = len(values_1) + len(values_2)
        if N_total == 0: return np.inf, f"{np.inf}"
        else: f_1 = len(values_1)/N_total

        fom = f_1 + (1 - f_1)*delta
        fom = np.minimum(fom, 1)

        fom_string = f"{np.round(fom, 2)}"
    
    except:
        
        fom = np.nan
        fom_string = f"{fom}"

    return fom, fom_string

def Compute_Delta_Bootstrap(values_1, weights_1, values_2, weights_2):
 
    n_boot = 1000
    delta_arr = []

    for _ in range(n_boot):

        indices_1 =  np.random.choice(np.arange(0, len(values_1)), size = len(values_1), replace = True)
        indices_2 =  np.random.choice(np.arange(0, len(values_2)), size = len(values_2), replace = True)

        sample_1 = values_1[indices_1]
        sample_1_weights = weights_1[indices_1]
        sample_2 = values_2[indices_2]
        sample_2_weights = weights_2[indices_2]

        avg_1, std_1 = Calculate_Weighted_Avg_Std(sample_1, sample_1_weights)
        avg_2, std_2 = Calculate_Weighted_Avg_Std(sample_2, sample_2_weights)

        if std_1 == 0 and std_2 == 0: continue
        else:
        
            delta = np.absolute(avg_1 - avg_2)/np.sqrt(np.power(std_1, 2) + np.power(std_2, 2))
            delta_arr.append(delta)
    
    delta_bootstrap = np.mean(delta_arr)
    sigma_delta_bootstrap = np.std(delta_arr)

    return delta_bootstrap, sigma_delta_bootstrap

def Calculate_Figure_of_Merit_3(values_1, weights_1, values_2, weights_2):

    try:

        avg_1, std_1 = Calculate_Weighted_Avg_Std(values_1, weights_1)
        avg_2, std_2 = Calculate_Weighted_Avg_Std(values_2, weights_2)

        if std_1 == 0 and std_2 == 0: return np.inf
        else: delta = np.absolute(avg_1 - avg_2)/np.sqrt(np.power(std_1, 2) + np.power(std_2, 2))

        N_total = len(values_1) + len(values_2)
        if N_total == 0: return np.inf
        else: f_1 = len(values_1)/N_total

        fom_base = f_1 + (1 - f_1)*delta

        delta_bootstrap, sigma_delta_bootstrap = Compute_Delta_Bootstrap(values_1, weights_1, values_2, weights_2)
        Z = delta_bootstrap/sigma_delta_bootstrap

        alpha = 1.0
        fom_weight = 1 - np.exp(-alpha*Z)
        
        fom = fom_base*fom_weight
    
    except: fom = np.nan

    return fom

def Calculate_Overlap_Rates_and_Muon_Fraction(values_1, weights_1, values_2, weights_2, bins):

    hist1, _ = np.histogram(values_1, bins = bins, weights = weights_1)
    hist2, _ = np.histogram(values_2, bins = bins, weights = weights_2)

    overlap = np.sum(np.minimum(hist1[42:51], hist2[42:51]))
    normalization = np.sum(hist1[42:51])

    if normalization != 0: 
        norm_overlap = (overlap/normalization)*100
        norm_overlap_string = f"{int(np.round(norm_overlap, 0))}%"
    else: 
        norm_overlap = np.nan
        norm_overlap_string = f"{norm_overlap}"

    total_rate = np.sum(hist1) + np.sum(hist2)
    total_rate_string = f"{np.round(total_rate, 2)}/s"

    mu_rate = np.sum(hist1)
    mu_rate_string = f"{np.round(mu_rate, 2)}/s"

    if total_rate != 0:
        mu_fraction_percentage = (mu_rate/total_rate)*100
        mu_fraction_percentage_string = f"{int(np.round(mu_fraction_percentage, 0))}%"
    else:
        mu_fraction_percentage = np.nan
        mu_fraction_percentage_string = f"{mu_fraction_percentage}"

    return norm_overlap, norm_overlap_string, total_rate, total_rate_string, mu_rate, mu_rate_string, mu_fraction_percentage, mu_fraction_percentage_string

def Calculate_Muon_Rate_and_Fraction(sum_weights_mu, sum_weights_em):

    mu_rate = sum_weights_mu
    em_rate = sum_weights_em
    total_rate = mu_rate + em_rate

    mu_fraction = (mu_rate/total_rate)*100 if total_rate != 0 else np.nan

    return mu_rate, mu_fraction

def Calculate_Bin_Errors(data, bins, weights):

    h, edges = np.histogram(data, bins = bins, weights = weights)

    weights = np.array(weights)

    errors = []

    data = np.array(data)
    edges = np.array(edges)

    for left_edge, right_edge in zip(edges[:-1], edges[1:]):

        #indices = np.where((data >= left_edge) & (data < right_edge))[0]
        #indices = np.array([i[0] for i in np.argwhere((data >= left_edge) & (data < right_edge))])
        indices = [i for i, val in enumerate(data) if (val >= left_edge) and (val < right_edge)]

        if not indices: errors.append(0)
        else:
            w = weights[indices]
            w2 = np.power(w, 2)
            sumw2 = np.sum(w2)
            bin_error = np.sqrt(sumw2)
            errors.append(bin_error) 

    errors = np.array(errors)

    return errors

def Calculate_Hist_Ratio_and_Errors(data1, bins1, weights1, data2, bins2, weights2, norm = True, sum_denominator = False):

    h1, edges1 = np.histogram(data1, bins = bins1, weights = weights1)
    h2, edges2 = np.histogram(data2, bins = bins2, weights = weights2)

    if sum_denominator: h2 = h1 + h2

    h1_errors = Calculate_Bin_Errors(data1, bins1, weights1)
    h2_errors = Calculate_Bin_Errors(data2, bins2, weights2)

    if norm:

        h1 = h1/np.sum(h1)
        h2 = h2/np.sum(h2)

        h1_errors = np.divide(h1_errors, np.sum(h1)*h1, where = (h1 != 0))
        h2_errors = np.divide(h2_errors, np.sum(h2)*h2, where = (h2 != 0))

    h2[h2 == 0] = np.min(h2[h2 != 0])    

    hr = np.divide(h1, h2, where = (h2 != 0))

    hr_errors = np.sqrt(np.power(h1_errors, 2) + np.power(h2_errors, 2))

    if norm: hr_errors = hr*hr_errors

    bincenters = (edges1[1:] + edges1[:-1])/2

    return bincenters, hr, hr_errors

# -----------------------------------------------------------
# Miscellaneous computations
# -----------------------------------------------------------

def Compute_1D_Profile(x, y, x_bins, weights, error_option = "bin_error"):
    
    x_bin_centers = []
    y_xbin_weighted_avgs = []
    y_xbin_weighted_errs = []

    for x1, x2 in zip(x_bins[:-1], x_bins[1:]):
    
        y_xbin = y[np.logical_and(x >= x1, x < x2)]
        weights_xbin = weights[np.logical_and(x >= x1, x < x2)]
        
        if len(y_xbin) > 0:

            x_bin_center = (x1 + x2)/2

            y_xbin_weighted_avg = np.average(y_xbin, weights = weights_xbin)
            w = weights_xbin.sum()
            w2 = (weights_xbin**2).sum()

            if error_option == "std" or error_option == "se" or error_option == "se_std":

                denominator = w - (w2/w)
                s2 = np.sum(weights_xbin*(y_xbin - y_xbin_weighted_avg)**2)/denominator

                if error_option == "std": y_xbin_weighted_err = np.sqrt(s2) # weighted standard deviation
                elif error_option == "se" or error_option == "se_std": # weighted standard error of the mean/standard deviation
                    n_eff = (w**2)/w2
                    if error_option == "se": y_xbin_weighted_err = np.sqrt(s2/n_eff)
                    elif error_option == "se_std": y_xbin_weighted_err = np.sqrt(s2/(2*n_eff - 1))
            
            elif error_option == "bin_error": y_xbin_weighted_err = np.sqrt(w2) # weighted bin error

            x_bin_centers.append(x_bin_center)
            y_xbin_weighted_avgs.append(y_xbin_weighted_avg)
            y_xbin_weighted_errs.append(y_xbin_weighted_err)

    x_bin_centers = np.array(x_bin_centers)
    y_xbin_weighted_avgs = np.array(y_xbin_weighted_avgs)
    y_xbin_weighted_errs = np.array(y_xbin_weighted_errs)

    return x_bin_centers, y_xbin_weighted_avgs, y_xbin_weighted_errs

def Compute_2D_Profile(x, y, z, x_bins, y_bins, weights):

    x_bin_centers = []
    y_bin_centers = []
    z_avgs = []

    for x1, x2 in zip(x_bins[:-1], x_bins[1:]):
        for y1, y2 in zip(y_bins[:-1], y_bins[1:]):

            x_bin_center = (x1 + x2) / 2.0
            y_bin_center = (y1 + y2) / 2.0

            mask = (x >= x1) & (x < x2) & (y >= y1) & (y < y2)

            z_xybin = z[mask]
            w_xybin = weights[mask]

            if z_xybin.size > 0 and np.sum(w_xybin) > 0.0:
                z_avg_xybin = np.average(z_xybin, weights = w_xybin)
            else:
                z_avg_xybin = -1e10

            x_bin_centers.append(x_bin_center)
            y_bin_centers.append(y_bin_center)
            z_avgs.append(z_avg_xybin)

    return x_bin_centers, y_bin_centers, z_avgs

def theta_bin_expr(theta_col: pl.Expr) -> pl.Expr:
    return (
        pl.when((theta_col >= 0)  & (theta_col < 27)).then(pl.lit("0-27"))
        .when((theta_col >= 27) & (theta_col < 40)).then(pl.lit("27-40"))
        .when((theta_col >= 40) & (theta_col < 53)).then(pl.lit("40-53"))
        .when((theta_col >= 53) & (theta_col <= 65)).then(pl.lit("53-65"))
        .otherwise(pl.lit(None))
    )

def theta_bin_plot_expr(theta_col: pl.Expr) -> pl.Expr:
    bin_start = (theta_col // 2) * 2
    bin_end = bin_start + 2
    return (
        pl.when((theta_col >= 0) & (theta_col <= 66))
        .then((bin_start.cast(int).cast(str) + pl.lit("-") + bin_end.cast(int).cast(str)))
        .otherwise(pl.lit(None))
    )

# -----------------------------------------------------------
# Xmumax fitting
# -----------------------------------------------------------

def _fGH(x, Nmax, Xmumax, X0, lam):
    a = (x - X0) / (Xmumax - X0)
    powa = (Xmumax - X0) / lam
    b = np.exp((Xmumax - x) / lam)
    out = np.zeros_like(x, dtype=float)
    valid = (a >= 0.0) & (X0 >= -1000.0) & (powa >= -1.0) & (powa <= 1.0e6) & (((Xmumax - x) / lam) <= 100.0)
    if np.any(valid):
        out[valid] = Nmax * np.power(a[valid], powa) * b[valid]
    return out

def _fUSP(x, Nmax, Xmumax, L, R):
    Xp = x - Xmumax
    if L == 0: L = 1e-9
    a = 1.0 + (Xp * R / L)
    powa = np.power(R, -2.0)
    out = np.zeros_like(x, dtype=float)
    valid = (a >= 0.0) & ((Xp * R / L) >= -1.0) & (powa <= 1.0e6) & ((-Xp / (L * R)) <= 100.0)
    if np.any(valid):
        out[valid] = Nmax * np.power(a[valid], powa) * np.exp(-Xp[valid] / (L * R))
    return out

def _fSkewGauss(x, Nmax, Xmumax, sigma, alpha):
    sigma = np.maximum(sigma, 1e-9)
    z = (x - Xmumax) / sigma
    out = np.zeros_like(x, dtype=float)
    valid = (np.abs(z) <= 40.0) & (np.isfinite(alpha)) & (np.abs(alpha) <= 25.0)
    if np.any(valid):
        z_v = z[valid]
        phi = np.exp(-0.5 * z_v**2) / np.sqrt(2.0 * np.pi)
        Phi = ndtr(alpha * z_v)
        out[valid] = Nmax * (2.0 / sigma) * phi * Phi
    return out

def _fParabola(x, Nmax, Xmumax, a):
    x = np.asarray(x, dtype=float)
    return Nmax - a*(x - Xmumax)**2

def _fSkewParab(x, Nmax, Xmumax, aL, aR):
    x = np.asarray(x, dtype=float)
    out = np.where(x <= Xmumax,
                   Nmax - aL*(x - Xmumax)**2,
                   Nmax - aR*(x - Xmumax)**2)
    return out

# --------------------------------------------------------------------
# Histogramming + stats helpers
# --------------------------------------------------------------------

def _hist_weighted(x, bins, range_, weights=None):
    if weights is None:
        y, edges = np.histogram(x, bins=bins, range=range_)
        y2, _ = np.histogram(x, bins=bins, range=range_)
    else:
        y, edges = np.histogram(x, bins=bins, range=range_, weights=weights)
        y2, _ = np.histogram(x, bins=bins, range=range_, weights=np.square(weights))
    xc = 0.5 * (edges[:-1] + edges[1:])
    yerr = np.sqrt(np.maximum(y2, 1.0))
    return y.astype(float), xc, yerr

def _initial_stats(y, xc):
    if y.size == 0:
        return 0.0, 0.0, 50.0
    Nmax = float(np.max(y))
    xm = float(xc[np.argmax(y)])
    mean = float(np.average(xc, weights=np.clip(y,0,None))) if y.sum() > 0 else float(np.mean(xc))
    Xmumax_guess = (xm + mean)/2
    if y.sum() > 1:
        var = np.average((xc-mean)**2, weights=np.clip(y,0,None))
        std = float(np.sqrt(max(var, 1.0)))
    else:
        std = float(np.std(xc)) if xc.size else 50.0
    return Nmax, Xmumax_guess, std

def _scan_windows(Xm, std, base_range=(0.0,2000.0)):
    xmins = [250 - i*25 for i in range(7)]
    xmaxs = [Xm + std - std*i/10 for i in range(-4, 7)]
    wins = []
    for a in xmins:
        for b in xmaxs:
            lo = max(min(a,b), base_range[0])
            hi = min(max(a,b), base_range[1])
            if hi - lo > 5.0:
                wins.append((lo,hi))
    return wins

# --------------------------------------------------------------------
# Main fit routine
# --------------------------------------------------------------------

def Fit_Xmumax(samples, weights=None, model="GH", bins=100, range_=(0,2000)):
    y_all, xc_all, yerr_all = _hist_weighted(samples, bins=bins, range_=range_, weights=weights)
    Nmax, Xm_guess, std = _initial_stats(y_all, xc_all)

    if model.upper() == "GH":
        func = _fGH
        p0 = (max(Nmax, 1.0), float(np.clip(Xm_guess, range_[0], range_[1])), -45.0, 70.0)
        bounds = ([0.0, 0.0, -2000.0, 1e-3], [np.inf, 2000.0, 2000.0, 1e4])
        npar = 4
    elif model.upper() == "USP":
        func = _fUSP
        p0 = (max(Nmax, 1.0), float(np.clip(Xm_guess, range_[0], range_[1])), max(std, 1.0), 0.4)
        bounds = ([0.0, 0.0, 1e-3, -5.0], [np.inf, 2000.0, 1e4, 5.0])
        npar = 4
    elif model.upper() == "SG":
        func = _fSkewGauss
        p0 = (max(Nmax, 1.0), float(np.clip(Xm_guess, range_[0], range_[1])), max(std, 5.0), 0.0)
        bounds = ([0.0, 0.0, 1e-3, -25.0], [np.inf, 2000.0, 1e4, 25.0])
        npar = 4
    elif model.upper() == "P":
        func = _fParabola
        a0 = float(max(Nmax, 1e-9) / max(std**2, 1.0))
        p0 = (max(Nmax, 1.0), float(np.clip(Xm_guess, range_[0], range_[1])), max(a0, 1e-6))
        bounds = ([0.0, range_[0], 1e-12], [np.inf, range_[1], 1e6])
        npar = 3
    elif model.upper() == "SP":
        func = _fSkewParab
        a0 = float(max(Nmax, 1e-9) / max(std**2, 1.0))
        p0 = (max(Nmax, 1.0), float(np.clip(Xm_guess, range_[0], range_[1])), max(a0, 1e-6), max(a0, 1e-6))
        bounds = ([0.0, range_[0], 1e-12, 1e-12], [np.inf, range_[1], 1e6, 1e6])
        npar = 4
    else:
        raise ValueError(f"Unknown fit model {model}.")

    best = None
    for lo, hi in _scan_windows(Xm_guess, std, base_range=range_):
        mask = (xc_all >= lo) & (xc_all <= hi) & (y_all > 0)
        if mask.sum() < (npar + 6):
            continue
        xw, yw, sw = xc_all[mask], y_all[mask], yerr_all[mask]
        try:
            popt, _ = curve_fit(func, xw, yw, p0=p0, sigma=sw, absolute_sigma=True,
                                bounds=bounds, maxfev=20000)
            Xmumax = float(popt[1])
            if not (xw.min() <= Xmumax <= xw.max()):
                continue
            if not (200 <= Xmumax <= 800):
                continue
            yfit = func(xw, *popt)
            chi2 = float(np.sum(((yw - yfit)/sw)**2))
            ndof = int(max(1, xw.size - npar))
            pval = float(chi2_dist.sf(chi2, ndof))
            used_lo, used_hi = float(xw.min()), float(xw.max())
            if (best is None) or (pval > best["pval"]):
                best = dict(Xmumax=Xmumax, chi2=chi2, ndof=ndof, pval=pval,
                            params=popt, xrange=(used_lo, used_hi))
        except Exception:
            pass

    if best is None:
        mask = (xc_all >= 200) & (xc_all <= 800) & (y_all > 0)
        xw, yw, sw = xc_all[mask], y_all[mask], yerr_all[mask]
        popt, _ = curve_fit(func, xw, yw, p0=p0, sigma=sw, absolute_sigma=True,
                            bounds=bounds, maxfev=200000)
        Xmumax = float(popt[1])
        yfit = func(xw, *popt)
        chi2 = float(np.sum(((yw - yfit)/sw)**2))
        ndof = int(max(1, xw.size - npar))
        pval = float(chi2_dist.sf(chi2, ndof))
        used_lo, used_hi = float(xw.min()), float(xw.max())
        best = dict(Xmumax=Xmumax, chi2=chi2, ndof=ndof, pval=pval,
                    params=popt, xrange=(used_lo, used_hi))

    return best

def KDE(data):

    kde = gaussian_kde(data, bw_method = 0.1)
    xs = np.linspace(np.percentile(data, 0.5), np.percentile(data, 99.5), 1000)
    pdf = kde(xs)
    x_mode = xs[np.argmax(pdf)]

    kde_results = {"x": xs, "pdf": pdf, "Xmumax": x_mode}

    return kde_results

def _count_modes(xs, pdf):
    peaks, _ = find_peaks(pdf)
    return len(peaks), peaks

def unimodal_kde_mode(x, weights = None, bw_base = "scott", s_lo = 1.0, s_hi = 5.0, grid = 2048, tol = 1e-3, x_range = None):

    kde0 = gaussian_kde(x, weights = weights, bw_method = bw_base)
    if x_range is None:
        lo = np.percentile(x, 0.5); hi = np.percentile(x, 99.5)
    else:
        lo, hi = x_range
    xs = np.linspace(lo, hi, grid)

    def eval_kde_scaled(s):
        kde = gaussian_kde(x, weights=weights, bw_method=(lambda *args, **kw: kde0.covariance_factor()*s))
        kde._compute_covariance() 
        pdf = kde(xs)
        return pdf

    pdf0 = kde0(xs)
    modes0, peaks0 = _count_modes(xs, pdf0)
    if modes0 <= 1:
        mode = xs[np.argmax(pdf0)]
        kde_results = {"x": xs, "pdf": pdf0, "Xmumax": mode, "s_crit": 1.0}
        return kde_results

    lo_s, hi_s = s_lo, s_hi
    pdf_hi = eval_kde_scaled(hi_s)
    while _count_modes(xs, pdf_hi)[0] > 1 and hi_s < 50:
        hi_s *= 1.5
        pdf_hi = eval_kde_scaled(hi_s)

    it = 0
    while hi_s - lo_s > tol and it < max_iter:
        mid = 0.5*(lo_s + hi_s)
        pdf_mid = eval_kde_scaled(mid)
        modes_mid, _ = _count_modes(xs, pdf_mid)
        if modes_mid > 1:
            lo_s = mid   
        else:
            hi_s = mid   
        it += 1

    s_crit = hi_s
    pdf = eval_kde_scaled(s_crit)
    x_mode = xs[np.argmax(pdf)]

    kde_results = {"x": xs, "pdf": pdf, "Xmumax": x_mode, "s_crit": s_crit}

    return kde_results

# -----------------------------------------------------------
# Misc
# -----------------------------------------------------------

def _weighted_sum(mask, w):
    if w is None: return int(np.sum(mask))
    return float(np.sum(w[mask]))

def _pur_eff_at(p, y, w, thr):
    sel = (p >= thr)
    tp = _weighted_sum(sel & (y==1), w)
    fp = _weighted_sum(sel & (y==0), w)
    fn = _weighted_sum((~sel) & (y==1), w)
    purity = 0.0 if (tp+fp)==0 else tp/(tp+fp)
    eff    = 0.0 if (tp+fn)==0 else tp/(tp+fn)
    return purity, eff

def pick_thr_for_purity(p, y, w, target_purity, min_eff = 0.0, n = 401):
    thrs = np.linspace(0.0, 1.0, n)
    best_t, best_P = 1.0, -1.0
    for t in thrs:
        P, E = _pur_eff_at(p, y, w, t)
        if P >= target_purity and E >= min_eff:
            best_t = t; best_P = P
            break
        if P > best_P and E >= min_eff:
            best_t = t; best_P = P
    return float(best_t)

def apply_calib(iso, p):
    return p if iso is None else iso.predict(p)

def apply_thr_perbin(df_ev, p, info):
    if "global" in info:
        return (p >= info["global"]).astype(np.int8)
    R = np.array(info["R_EDGES"]); T = np.array(info["THETA_EDGES"]); M = info["thresholds"]
    r = df_ev.get_column("r_sp").to_numpy()
    th= np.degrees(df_ev.get_column("prim_zenith").to_numpy())
    rb= np.digitize(r, R) - 1
    tb= np.digitize(th, T) - 1
    out = np.zeros_like(p, dtype=np.int8)
    for i in range(len(p)):
        key = f"r{rb[i]}_t{tb[i]}"
        t   = M.get(key, 1.0)
        out[i] = 1 if p[i] >= t else 0
    return out

def purity_penalty_factor_quad(purity, target, alpha = 25):
    s = max(0.0, (target - purity) / target)
    return float(max(0.0, 1.0 - alpha * s * s))

def _build_thr_map_from_val(p_val, y_val, w_val, val_df, r_edges, th_edges, target_purity, min_eff = 0.0):
    r_val = val_df.get_column("r_sp").to_numpy()
    th_d  = np.degrees(val_df.get_column("prim_zenith").to_numpy())
    rb = np.digitize(r_val, r_edges) - 1
    tb = np.digitize(th_d, th_edges) - 1
    thr_map = {}
    for ir in range(len(r_edges)-1):
        for it in range(len(th_edges)-1):
            m = (rb==ir) & (tb==it)
            if not np.any(m): 
                continue
            t = pick_thr_for_purity(p_val[m], y_val[m], None if w_val is None else w_val[m],
                                    target_purity, min_eff)
            thr_map[f"r{ir}_t{it}"] = t
    return {"R_EDGES": r_edges.tolist(), "THETA_EDGES": th_edges.tolist(), "thresholds": thr_map}