import sys
sys.path.append("./Include")

import numpy as np
import pandas as pd

from Functions import *
from Parameters_Constants import *

import polars as pl
pl.Config.set_tbl_rows(10)
pl.Config.set_tbl_cols(5)
pl.Config.set_fmt_float(fmt = "full")

import h5py

from datetime import datetime

from pathlib import Path
import re

from icecube import dataio, hdfwriter, simclasses, dataclasses
from icecube.icetray import I3Tray, OMKey, I3Frame
from icecube.recclasses import I3LaputopParams, LaputopParameter as Par
# from icecube.tableio import I3TableWriter
# from icecube.hdfwriter import I3HDFTableService
from icecube.recclasses import I3LaputopParams

############################################################################

le_dataset_num = {"proton": "22570", "Fe": "22586"}
he_dataset_num = {
    "proton": {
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

############################################################################

def Detector_Sim_Parquet(input_root_dir, had_model, primary, energy, output_root_dir):

    keys = ["I3TopInjectorInfo", "MCPrimary", "IceTopComponentPulses_Electron", "IceTopComponentPulses_ElectronFromChargedMesons", "IceTopComponentPulses_Gamma", "IceTopComponentPulses_GammaFromChargedMesons", "IceTopComponentPulses_Muon", "IceTopComponentPulses_Hadron", "IceTopMCTree"]

    if energy not in ["7.5", "7.6", "7.7", "7.8", "7.9"]: dataset_num = le_dataset_num[primary]
    else: dataset_num = he_dataset_num[primary][energy]

    if primary == "proton": primary_particle_dirname = "p"
    else: primary_particle_dirname = primary

    input_dir = f"{input_root_dir}/{dataset_num}/detector/{energy}"
    aux_file_dir = f"{output_root_dir}/{primary_particle_dirname}/{energy}/aux_file_dir"
    output_dir = f"{output_root_dir}/{primary_particle_dirname}/{energy}/Detector_IC86_2018_{had_model}_{primary}_{energy}-parquet"

    makedirs(aux_file_dir, exist_ok = True)
    makedirs(output_dir, exist_ok = True)

    if energy in ["7.0", "7.1", "7.2", "7.3", "7.4"]:
        i3_files = sorted(
            str(f) for f in Path(input_dir).glob("Detector_IC86_corsika_icetop.*.i3.bz2") if (m := re.match(r".*\.\d+\.(\d+)\.i3\.bz2$", f.name)))
    elif energy in ["7.5", "7.6", "7.7", "7.8", "7.9"]:
        i3_files = sorted(
            str(f) for f in Path(input_dir).glob("Detector_IC86_corsika_icetop.*.i3.bz2") if (m := re.match(r".*\.\d+\.(\d+)_\d+\.i3\.bz2$", f.name)))

    for i3_file in i3_files:

        print(i3_file)

        try:

            h5_output_file = f'{aux_file_dir}/{i3_file.split(".")[-3]}.h5'

            tray = I3Tray()
            tray.Add("I3Reader", FileNameList = [i3_file])
            tray.Add(
                hdfwriter.I3SimHDFWriter,
                keys = keys,
                output = h5_output_file,
            )
            tray.Execute()
            del tray
            gc.collect()

            for key in keys[1:]:

                aux_parquet_output_file = f'{aux_file_dir}/{i3_file.split(".")[-3]}-{key}.parquet'

                df = pl.from_pandas(pd.read_hdf(h5_output_file, key = key))

                if key == "MCPrimary":

                    weights = Get_Weights(h5_output_file)
                    df = df.with_columns(pl.Series(name = "weights", values = weights))

                if energy in ["7.5", "7.6", "7.7", "7.8", "7.9"]:

                    file_part = i3_file.split(".")[-3].split("_")[1]

                    df = df.with_columns(
                        Event = pl.col("Event") + (int(file_part)*10)
                    )

                if "IceTopComponentPulses" in key: df = df.filter(pl.col("charge") > 0)

                df.write_parquet(aux_parquet_output_file)
                del df

            tables.file._open_files.close_all()
            remove(h5_output_file)
            gc.collect()

        except Exception as error: print(error)

    for key in keys[1:]:

        parquet_output_file = f"{output_dir}/{key}.parquet"

        partial_parquet_files = sorted(str(f) for f in Path(aux_file_dir).glob(f"*{key}.parquet"))

        lazy_frame = pl.scan_parquet(partial_parquet_files)
        lazy_frame.sink_parquet(parquet_output_file)   

        for parquet_file in partial_parquet_files: remove(parquet_file)
        gc.collect()
        
    rmdir(aux_file_dir)

def MPD_CORSIKA_ComponentPulses_Parquet(parquet_input_file_dir, CORSIKA_sim_files_dir, parquet_output_file_path, had_model, primary, energy, id_first_file, no_files, vars_to_load, radial_distance_cut, arrival_time_cut, ground_energy_cut):

    df_mct = Create_Test_DataFrame_IceTopMCTree(parquet_input_file_dir)

    df_mct = df_mct.filter(pl.col("Run") < int(f'{energy.replace(".", "")}{id_first_file}') + no_files)

    tank_id_array, tank_coords_array = IceTop_Tank_Coordinates()

    df_mct = df_mct.with_columns(
        hit_tank = pl.struct(["x_f", "y_f", "z_f", "part_zenith", "part_azimuth"]).map_elements(
            lambda col: Which_Tank_is_Hit(
                [col["x_f"], col["y_f"], col["z_f"]],
                [col["part_zenith"], col["part_azimuth"]],
                tank_id_array,
                tank_coords_array),
            return_dtype = pl.List(pl.UInt32)
        ),
        x_f = pl.col("x_f").round(1),
        y_f = pl.col("y_f").round(1)
    ).drop(["part_zenith", "part_azimuth", "z_f"])
    df_mct = df_mct.with_columns(
        string = pl.col("hit_tank").list.get(0),
        om = pl.col("hit_tank").list.get(1)
    ).drop("hit_tank")

    core_positions_mct = df_mct.select(["Run", "Event", "SubEvent", "x_c", "y_c"]).unique().sort(by = ["Run", "Event", "SubEvent"])

    print("MCPrimary loaded.")

    initial_parameters = [parquet_input_file_dir, radial_distance_cut, arrival_time_cut]

    df_cp = Create_Test_DataFrame_Component_Pulses(initial_parameters)

    df_cp = df_cp.filter(pl.col("Run") < int(f'{energy.replace(".", "")}{id_first_file}') + no_files)
    df_cp = df_cp.cast({
        "string": pl.UInt32,
        "om": pl.UInt32
    })

    df_cp = df_cp.rename({"time": "t"})

    file_ids = df_cp.select("Run").unique().sort(by = "Run").get_column("Run").to_list()

    print("Component Pulses loaded.")

    initial_parameters_CORSIKA = [CORSIKA_sim_files_dir, {"Test": had_model}, {"Test": primary}, {"Test": energy}, {"Test": id_first_file}, {"Test": False}, vars_to_load, {"Test": radial_distance_cut}, {"Test": arrival_time_cut}, {"Test": ground_energy_cut}]

    df_CORSIKA = Create_DataFrames(initial_parameters_CORSIKA, file_ids = file_ids, train = False, validation = False, test = True)

    df_CORSIKA = df_CORSIKA.with_columns(
        t_rec = pl.col("ct_rec")/c
    ).drop(["zenith", "azimuth", "ct_rec"])

    print("CORSIKA files loaded.")

    dataframes_individual_runs = []

    for run, event, subevent, x_c, y_c in tqdm(core_positions_mct.unique(maintain_order = True).iter_rows(), total = core_positions_mct.unique().height):

        df_mct_event = df_mct.filter((pl.col("Run") == run) & (pl.col("Event") == event) & (pl.col("SubEvent") == subevent))
        df_cp_event = df_cp.filter((pl.col("Run") == run) & (pl.col("Event") == event) & (pl.col("SubEvent") == subevent))
        df_CORSIKA_run = df_CORSIKA.filter(pl.col("Run") == run).drop("Run")

        df_mct_event = df_mct_event.with_columns(
            x_f = pl.col("x_f").round(1).cast(pl.String),
            y_f = pl.col("y_f").round(1).cast(pl.String)
        )

        df_CORSIKA_run = df_CORSIKA_run.sort(by = ["x_f", "y_f"])

        df_CORSIKA_event = df_CORSIKA_run.with_columns(
            x_f = (pl.col("x_f") + x_c).round(1).cast(pl.String),
            y_f = (pl.col("y_f") + y_c).round(1).cast(pl.String),
        )

        df_CORSIKA_mct_merged_event = df_mct_event.join(df_CORSIKA_event, on = ["x_f", "y_f"], how = "left").sort(by = ["string", "om"])
        df_CORSIKA_mct_merged_event = df_CORSIKA_mct_merged_event.drop(["x_f", "y_f", "x_c", "y_c", "t_c", "prim_zenith", "prim_azimuth", "weights"]).rename({
            "t": "t_CORSIKA",
            "t_rec": "t_rec_CORSIKA"
        })

        r_filtered = (
            df_CORSIKA_mct_merged_event
            .sort(by = ["Run", "Event", "SubEvent", "string", "om", "t_CORSIKA"])
            .with_columns(
                gap = (pl.col("t_CORSIKA") - pl.col("t_CORSIKA").shift()).over(["Run", "Event", "SubEvent", "string", "om"])
            ).with_columns(
                new_cluster = ((pl.col("gap").is_null()) | (pl.col("gap") >= 1000)).cast(pl.Int64)
            ).with_columns(
                cluster = pl.col("new_cluster").cum_sum().over(["Run", "Event", "SubEvent", "string", "om"])
            ).with_columns(
                t_min_in_cluster = pl.min("t_CORSIKA").over(["Run", "Event", "SubEvent", "string", "om", "cluster"])
            ).filter(pl.col("t_CORSIKA") == pl.col("t_min_in_cluster")).drop(["gap", "new_cluster", "cluster", "t_min_in_cluster"])
        )

        df_CORSIKA_cp_merged_event = df_cp_event.join(r_filtered, on = ["Run", "Event", "SubEvent", "string", "om"], how = "left")
        df_CORSIKA_cp_merged_event = df_CORSIKA_cp_merged_event.sort(by = ["Run", "Event", "SubEvent", "string", "om", "t_rec_CORSIKA"])
        df_CORSIKA_cp_merged_event = df_CORSIKA_cp_merged_event.cast({
            "Run": pl.UInt32,
            "Event": pl.UInt16,
            "SubEvent": pl.UInt16,
            "logE": pl.Float32,
            "prim_zenith": pl.Float32,
            "prim_azimuth": pl.Float32,
            "x_c": pl.Float32,
            "y_c": pl.Float32,
            "t_c": pl.Float32,
            "weights": pl.Float64,
            "wf": pl.Float64,
            "string": pl.UInt8,
            "om": pl.UInt8,
            "charge": pl.Float32,
            "charge_vem": pl.Float32,
            "r_sp": pl.Float32,
            "csi": pl.Float32,
            "delta": pl.Float32,
            "t_CORSIKA": pl.Float32,
            "t": pl.Float32,
            "t_rec_CORSIKA": pl.Float32,
            "t_rec": pl.Float32,
            "zMUADDI": pl.Float32,
            "XMUADDI": pl.Float32,
            #"count": pl.UInt16,
        })
        df_CORSIKA_cp_merged_event = df_CORSIKA_cp_merged_event.select(["Run", "Event", "SubEvent", "model", "primary", "logE", "prim_zenith", "prim_azimuth", "x_c", "y_c", "t_c", "weights", "wf", "string", "om", "charge", "charge_vem", "r_sp", "csi", "delta", "t_CORSIKA", "t", "t_rec_CORSIKA", "t_rec", "zMUADDI", "XMUADDI"])#"count"])       

        dataframes_individual_runs.append(df_CORSIKA_cp_merged_event)

    df_final = pl.concat(dataframes_individual_runs) 

    print(len(df_final))
    print(len(df_final.drop_nulls()))

    df_final = df_final.drop_nulls()

    df_final.write_parquet(parquet_output_file_path) 

def Level3_Sim_Parquet(input_root_dir, had_model, primary, energy, output_root_dir, create_h5 = False):

    keys = ["I3TopInjectorInfo", "MCPrimary", "LaputopParams", "OfflineIceTopHLCTankPulses", "OfflineIceTopSLCTankPulses", "IceTopLaputopSeededSelectedHLC", "IceTopLaputopSeededSelectedSLC"]

    if energy not in ["7.5", "7.6", "7.7", "7.8", "7.9"]: dataset_num = le_dataset_num[primary]
    else: dataset_num = he_dataset_num[primary][energy]

    if primary == "proton": primary_particle_dirname = "p"
    else: primary_particle_dirname = primary

    input_dir = f"{input_root_dir}/{had_model}/{primary_particle_dirname}/{dataset_num}_v3"
    output_dir = f"{output_root_dir}/{primary_particle_dirname}/{energy}/Level3_IC86_2018_{had_model}_{primary}_{energy}-parquet"
    makedirs(output_dir, exist_ok = True)

    FILE_DIR = Path(input_dir)
    files = sorted(str(f) for f in FILE_DIR.glob(f"Level3_IC86.2018_{had_model}_{primary_particle_dirname}_{dataset_num}_E{energy}_*.i3.bz2"))

    tray = I3Tray()
    tray.Add("I3Reader", FileNameList = files)

    tray.Add(hdfwriter.I3HDFWriter,
        Keys = keys,
        SubEventStreams = ["IceTopSplit"],
        Output = f"{output_dir}/Level3_IC86.2018_{had_model}_{primary}_{dataset_num}_E{energy}.h5",
    )

    tray.Execute()

    input_file = f"{output_dir}/Level3_IC86.2018_{had_model}_{primary}_{dataset_num}_E{energy}.h5"

    for key in keys[1:]:

        df = pl.from_pandas(pd.read_hdf(input_file, key = key))

        if key == "MCPrimary":

            weights = Get_Weights(input_file)
            df = df.with_columns(pl.Series(name = "weights", values = weights))

        df.write_parquet(f"{output_dir}/{key}.parquet")

        del df

    tables.file._open_files.close_all()
    remove(input_file)
    gc.collect()

def Level3_Sim_Parquet_Alt(input_root_dir, had_model, primary, energy, output_root_dir, add_weights = True):

    pulse_series = ["OfflineIceTopHLCTankPulses", "OfflineIceTopSLCTankPulses", "IceTopLaputopSeededSelectedHLC", "IceTopLaputopSeededSelectedSLC"]

    if energy not in ["7.5", "7.6", "7.7", "7.8", "7.9"]: dataset_num = le_dataset_num[primary]
    else: dataset_num = he_dataset_num[primary][energy]

    if primary == "proton": primary_particle_dirname = "p"
    else: primary_particle_dirname = primary

    input_dir = f"{input_root_dir}/{had_model}/{primary_particle_dirname}/{dataset_num}_v3"
    output_dir = f"{output_root_dir}/{primary_particle_dirname}/{energy}/Level3_IC86_2018_{had_model}_{primary}_{energy}-parquet_new"
    makedirs(output_dir, exist_ok = True)

    runs = []
    events = []
    subevents = []
    x_cs = []
    y_cs = []
    z_cs = []
    t_cs = []
    prim_zeniths = []
    prim_azimuths = []
    prim_energies = []

    runs_lp = []
    events_lp = []
    subevents_lp = []
    log10_S125s = []
    log10_S125_errs = []
    betas = []
    beta_errs = []

    runs_ps = {ps: [] for ps in pulse_series}
    events_ps = {ps: [] for ps in pulse_series}
    subevents_ps = {ps: [] for ps in pulse_series}
    strings = {ps: [] for ps in pulse_series}
    oms = {ps: [] for ps in pulse_series}
    times = {ps: [] for ps in pulse_series}
    charges = {ps: [] for ps in pulse_series}

    FILE_DIR = Path(input_dir)
    files = sorted(str(f) for f in FILE_DIR.glob(f"Level3_IC86.2018_{had_model}_{primary_particle_dirname}_{dataset_num}_E{energy}_*.i3.bz2"))

    for file in tqdm(files):

        with dataio.I3File(file) as i3file:

            event_decade = 0

            for frame in i3file:

                if frame.Stop == I3Frame.Simulation: event_decade += 1

                if not frame.Stop == I3Frame.Physics: continue

                event_header = frame["I3EventHeader"]

                run = event_header.run_id
                if len(runs) != 0:
                    if (run != runs[-1]): event_decade = 1
                event = (event_decade - 1)*10 + event_header.event_id
                subevent = event_header.sub_event_id

                mc_primary = frame["MCPrimary"]
                x_c, y_c, z_c = mc_primary.pos
                t_c = mc_primary.time
                prim_zenith = np.pi - mc_primary.dir.theta 
                prim_azimuth = np.pi + mc_primary.dir.phi
                prim_energy = mc_primary.energy

                runs.append(run)
                events.append(event)
                subevents.append(subevent)
                x_cs.append(x_c)
                y_cs.append(y_c)
                z_cs.append(z_c)
                t_cs.append(t_c)
                prim_zeniths.append(prim_zenith)
                prim_azimuths.append(prim_azimuth)
                prim_energies.append(prim_energy)

                if "LaputopParams" in frame: 

                    laputop_params = I3LaputopParams.from_frame(frame, "LaputopParams")

                    if np.isnan(laputop_params.value(Par.Log10_S125)) or np.isnan(laputop_params.error(Par.Log10_S125)) or np.isnan(laputop_params.value(Par.Beta)) or np.isnan(laputop_params.error(Par.Beta)): continue

                    runs_lp.append(run)
                    events_lp.append(event)
                    subevents_lp.append(subevent)
                    log10_S125s.append(laputop_params.value(Par.Log10_S125))
                    log10_S125_errs.append(laputop_params.error(Par.Log10_S125))
                    betas.append(laputop_params.value(Par.Beta))
                    beta_errs.append(laputop_params.error(Par.Beta))

                for ps in pulse_series:

                    if ps not in frame: continue

                    data = frame[ps]
                    if data.__class__ == dataclasses.I3RecoPulseSeriesMapMask: data = data.apply(frame) 

                    for entry in data:

                        string = entry.key()[0]
                        om = entry.key()[1]

                        for hit in entry.data(): 

                            time = hit.time
                            charge = hit.charge

                            runs_ps[ps].append(run)
                            events_ps[ps].append(event)
                            subevents_ps[ps].append(subevent)
                            strings[ps].append(string)
                            oms[ps].append(om)
                            times[ps].append(time)
                            charges[ps].append(charge)

    df_MCPrimary = pl.DataFrame({
        "Run": runs,
        "Event": events,
        "SubEvent": subevents,
        "x": x_cs,
        "y": y_cs,
        "z": z_cs,
        "time": t_cs,
        "zenith": prim_zeniths,
        "azimuth": prim_azimuths,
        "energy": prim_energies
    }).cast({
        "Run": pl.UInt32,
        "Event": pl.UInt16,
        "SubEvent": pl.UInt16,
        "x": pl.Float32,
        "y": pl.Float32,
        "z": pl.Float32,
        "time": pl.Float32,
        "zenith": pl.Float32,
        "azimuth": pl.Float32,
        "energy": pl.Float32
    })

    if add_weights:

        df_weights = pl.read_parquet(f"{output_root_dir}/{primary_particle_dirname}/{energy}/Level3_IC86_2018_{had_model}_{primary}_{energy}-parquet/MCPrimary.parquet").select(["Run", "weights"]).unique()

        df_MCPrimary = df_MCPrimary.join(df_weights, on = "Run", how = "inner").sort(by = ["Run", "Event", "SubEvent"])

    df_MCPrimary.write_parquet(f"{output_dir}/MCPrimary.parquet")

    keys = ["I3TopInjectorInfo", "MCPrimary", "LaputopParams", "OfflineIceTopHLCTankPulses", "OfflineIceTopSLCTankPulses", "IceTopLaputopSeededSelectedHLC", "IceTopLaputopSeededSelectedSLC"]

    df_LaputopParams = pl.DataFrame({
        "Run": runs_lp,
        "Event": events_lp,
        "SubEvent": subevents_lp,
        "log10_S125": log10_S125s,
        "log10_S125_err": log10_S125_errs,
        "beta": betas,
        "beta_err": beta_errs,
    }).cast({
        "Run": pl.UInt32,
        "Event": pl.UInt16,
        "SubEvent": pl.UInt16,
        "log10_S125": pl.Float32,
        "log10_S125_err": pl.Float32,
        "beta": pl.Float32,
        "beta_err": pl.Float32,
    })

    df_LaputopParams.write_parquet(f"{output_dir}/LaputopParams.parquet")

    for ps in pulse_series:

        df_ps = pl.DataFrame({
            "Run": runs_ps[ps],
            "Event": events_ps[ps],
            "SubEvent": subevents_ps[ps],
            "string": strings[ps],
            "om": oms[ps],
            "time": times[ps],
            "charge": charges[ps]
        }).cast({
            "Run": pl.UInt32,
            "Event": pl.UInt16,
            "SubEvent": pl.UInt16,
            "string": pl.UInt8,
            "om": pl.UInt8,
            "time": pl.Float32,
            "charge": pl.Float32
        })

        df_ps.write_parquet(f"{output_dir}/{ps}.parquet")

def Sim_DataPulses_Hits_Parquet(pulse_option, LC_option, input_dir, output_file_path): 

    if pulse_option == "Offline": pulse_name = f"OfflineIceTop{LC_option}TankPulses"
    elif pulse_option == "SeededSelected": pulse_name = f"IceTopLaputopSeededSelected{LC_option}"

    df_header = pl.read_parquet(f"{input_dir}/MCPrimary.parquet").rename({
        "x": "x_c",
        "y": "y_c",
        "z": "z_c",
        "time": "t_c",
        "zenith": "prim_zenith",
        "azimuth": "prim_azimuth",
    }).select(["Run", "Event", "SubEvent", "x_c", "y_c", "z_c", "t_c", "prim_zenith", "prim_azimuth", "weights"])

    df_hits = pl.read_parquet(f"{input_dir}/{pulse_name}.parquet").select(["Run", "Event", "SubEvent", "string", "om", "time", "charge"])

    df_all = df_header.join(df_hits, on = ["Run", "Event", "SubEvent"], how = "inner")

    i3file_gcd = dataio.I3File("/cvmfs/icecube.opensciencegrid.org/users/aleszczynska/gcd-files/GeoCalibDetectorStatus_2018.Run131694.T00S1.Pass2_V1b_Snow181104.i3.gz")

    for frame in i3file_gcd:

        if "I3Geometry" in frame: tank_info_table = frame["I3Geometry"].omgeo

    def Coordinates(string, om):

        omkey = OMKey(string, om)
        tank_info = tank_info_table[omkey]

        x = tank_info.position[0]
        y = tank_info.position[1]
        z = tank_info.position[2] 

        return x, y, z

    df_all = df_all.with_columns(
        x = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[0], return_dtype = pl.Float32),
        y = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[1], return_dtype = pl.Float32),
    ).with_columns(
        r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[0],
        csi = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[1],
        delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2]
    ).with_columns(
        t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
    )

    df_all = df_all.cast({
                "Run": pl.UInt32,
                "Event": pl.UInt16,
                "SubEvent": pl.UInt16,
                "prim_zenith": pl.Float32,
                "prim_azimuth": pl.Float32,
                "x_c": pl.Float32,
                "y_c": pl.Float32,
                "t_c": pl.Float32,
                "weights": pl.Float64,
                "string": pl.UInt8,
                "om": pl.UInt8,
                "time": pl.Float32,
                "charge": pl.Float32,
                "x": pl.Float32,
                "y": pl.Float32,
                "r_sp": pl.Float32,
                "csi": pl.Float32,
                "delta": pl.Float32,
                "t_rec": pl.Float32,
    })
    
    df_all.write_parquet(output_file_path)