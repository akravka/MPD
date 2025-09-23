import sys
sys.path.append("../Include")

from Functions import *
from Generate_Parquet import *
from Under_Over_Sampling import *
from Plots import *

import lightgbm as LGBM
from sklearn.metrics import roc_auc_score
from sklearn.isotonic import IsotonicRegression

from scipy.stats import ks_2samp

#############################################################

pl.Config.set_tbl_hide_column_data_types(False)
pl.Config.set_tbl_hide_dataframe_shape(False)
pl.Config.set_tbl_rows(50)
pl.Config.set_tbl_cols(50)
pl.Config(fmt_str_lengths = 70)  

mpl.rcParams['figure.dpi'] = 300

#############################################################

print("\n\n\nModel Train/Test on Component Pulses:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

IceTop_sim_files_dir = "/data/user/akravka/MPD/IceTop/Data"
model_dir = "/data/user/akravka/MPD/IceTop/Models"
output_root_dir = "/data/user/akravka/MPD/IceTop/Plots/Reconstruction/CP"

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

model_name = "muon_cls_gbdt"

option = "train+test"

hadronic_interactions_models = ["SIBYLL2.3d"]
primary_particles = ["proton", "Fe"]
log_energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

had_name = "+".join(hadronic_interactions_models)
prim_name = "+".join(primary_particles)
logE_name = "-".join([log_energies[0], log_energies[-1]]) if len(log_energies) > 1 else log_energies[0]

# -----------------------------------------------------------
# Matching CORSIKA muons to I3 muons
# -----------------------------------------------------------

df_cuts = pl.read_parquet("/home/akravka/Signal_Analysis/best_cuts_new.parquet")

dataframes = []

for had_model in hadronic_interactions_models:

    for primary in primary_particles:

        for energy in log_energies:        

            print(f"\n{had_model} - {primary} - logE{energy}:\n")

            if primary == "proton": primary_particle_dirname = "p"
            else: primary_particle_dirname = primary

            data_files_dir =  f"{IceTop_sim_files_dir}/{primary_particle_dirname}/{energy}/Detector_IC86_2018_SIBYLL2.3d_{primary}_{energy}-parquet"

            df_header = pl.read_parquet(f"{data_files_dir}/MCPrimary.parquet")

            df_header = df_header.select(["Run", "Event", "SubEvent", "zenith", "azimuth", "x", "y", "time", "weights"]).rename({
                "zenith": "prim_zenith",
                "azimuth": "prim_azimuth",
                "x": "x_c",
                "y": "y_c",
                "time": "t_c"
            }).with_columns(
                primary = pl.lit(primary),
                logE = pl.lit(energy),
                theta_bin = theta_bin_expr(pl.col("prim_zenith").degrees())
            )

            df_mu = pl.read_parquet(f"{data_files_dir}/IceTopComponentPulses_Muon.parquet")
            df_mu = df_mu.with_columns(
                mu_flag = 1
            )

            df_electron = pl.read_parquet(f"{data_files_dir}/IceTopComponentPulses_Electron.parquet")
            df_electron_chm = pl.read_parquet(f"{data_files_dir}/IceTopComponentPulses_ElectronFromChargedMesons.parquet")
            df_gamma = pl.read_parquet(f"{data_files_dir}/IceTopComponentPulses_Gamma.parquet")
            df_gamma_chm = pl.read_parquet(f"{data_files_dir}/IceTopComponentPulses_GammaFromChargedMesons.parquet")

            df_em = pl.concat([df_electron, df_electron_chm, df_gamma, df_gamma_chm])
            df_em = df_em.with_columns(
                mu_flag = 0
            )

            df_individual = pl.concat([df_mu, df_em]).select(["Run", "Event", "SubEvent", "string", "om", "time", "charge", "mu_flag"]).sort(by = ["Run", "Event", "SubEvent", "string", "om"])   

            df_individual = df_header.join(df_individual, on = ["Run", "Event", "SubEvent"], how = "inner")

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

            df_individual = df_individual.with_columns(
                x = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[0], return_dtype = pl.Float32),
                y = pl.struct(["string", "om"]).map_elements(lambda col: Coordinates(col["string"], col["om"])[1], return_dtype = pl.Float32),
                charge_vem =  pl.struct(["string", "om", "charge"]).map_elements(lambda col: Vem_Cal(col["string"], col["om"], col["charge"]), return_dtype = pl.Float32)
            ).with_columns(
                r_sp = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[0],
                csi = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[1],
                delta = Polar_Coordinates(pl.col("x"), pl.col("x_c"), pl.col("y"), pl.col("y_c"), pl.col("prim_zenith"), pl.col("prim_azimuth"))[2]
            ).with_columns(
                t_rec = pl.col("time") - pl.col("t_c") + (pl.col("delta")/0.299792458)
            ).drop(["x", "y"])  
            
            df_individual = df_individual.with_columns(
                tank_id = pl.when(pl.col("om").is_in([61,62])).then(pl.lit("A")).when(pl.col("om").is_in([63,64])).then(pl.lit("B")).otherwise(pl.lit(None))
            )

            keys = ["Run", "Event", "SubEvent", "string"]
            window_ns = 1000.0

            df_individual = df_individual.with_row_index("row_id")

            A = (df_individual.filter(pl.col("tank_id")=="A")
                    .select(keys + ["row_id","t_rec"])
                    .sort(keys + ["t_rec"])
                    .rename({"t_rec": "tA"}))

            B = (df_individual.filter(pl.col("tank_id") == "B")
                    .select(keys + ["row_id","t_rec"])
                    .sort(keys + ["t_rec"])
                    .rename({"t_rec": "tB"}))

            matchA = (
                A.join_asof(
                    B.select(keys + ["tB"]).sort(keys + ["tB"]),
                    left_on = "tA", right_on = "tB", by = keys,
                    strategy = "nearest", tolerance = window_ns
                )
                .with_columns(coinc_timewin = pl.col("tB").is_not_null())
                .select(["row_id", "coinc_timewin"])
            )

            matchB = (
                B.join_asof(
                    A.select(keys + ["tA"]).sort(keys + ["tA"]),
                    left_on = "tB", right_on = "tA", by = keys,
                    strategy = "nearest", tolerance = window_ns
                )
                .with_columns(coinc_timewin = pl.col("tA").is_not_null())
                .select(["row_id", "coinc_timewin"])
            )

            time_flags = (pl.concat([matchA, matchB])
                            .group_by("row_id").agg(coinc_timewin = pl.col("coinc_timewin").any()))
            df_individual = df_individual.join(time_flags, on = "row_id", how = "left").with_columns(
                coinc_timewin = pl.col("coinc_timewin").fill_null(False).cast(pl.Int8)
            ).drop(["tank_id", "row_id"]).rename({"coinc_timewin": "HLC_flag"})


            df_individual_cuts = df_cuts.filter((pl.col("primary") == primary) & (pl.col("energy") == float(energy))).with_columns(
                theta_bin = theta_bin_expr(pl.col("theta")),
                charge_cuts_1 = 10**pl.col("log10_charge_cuts_1"),
                charge_cuts_2 = 10**pl.col("log10_charge_cuts_2"),
                logE = pl.col("energy").cast(pl.String)
            )

            df_individual = (
                df_individual.lazy()
                .join(df_individual_cuts.lazy(), on = ["primary", "logE", "theta_bin"], how = "left")
                .with_columns(
                    survive = (
                        (pl.col("r_sp") > pl.col("r_cuts")) &
                        (pl.col("t_rec") < pl.col("t_cuts")) &
                        (pl.col("charge_vem") >= pl.col("charge_cuts_1")) &
                        (pl.col("charge_vem") <  pl.col("charge_cuts_2"))
                    ).cast(pl.Int8)
                )
                .fill_null(0)
                .select(df_individual.columns + ["survive"])
                .collect()
            ).sort(by = ["Run", "Event", "SubEvent", "string", "om"])

            dataframes.append(df_individual)

full_dataset = pl.concat(dataframes)

full_dataset_rest, full_dataset = Classic_Train_Test_Split(full_dataset, test_size = 0.1, random_state = 42)

# -----------------------------------------------------------
# Train/Test on Component Pulses
# -----------------------------------------------------------

FEATURES = ["prim_zenith", "prim_azimuth", "r_sp", "csi", "delta", "t_rec", "charge_vem", "HLC_flag"]
TARGET = "mu_flag"
EVENT_WEIGHTS = "weights"  

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

def Create_Cls_Input_Output(df):

    X = df.select(FEATURES)
    y = df.select(TARGET).to_series()
    w = df.select(EVENT_WEIGHTS).to_series()

    return X, y, w

def predict_p_mu(model, X_pd):

    if hasattr(model, "predict_proba"):
        return model.predict_proba(X_pd)[:,1]
    else:
        return model.predict(X_pd)

def weighted_sum(mask, w):
    if w is None:
        return np.sum(mask.astype(np.int64))
    return w[mask].sum()

# ------------------------------------------------------------
# Split
# ------------------------------------------------------------

train_dataset, test_dataset = Classic_Train_Test_Split(full_dataset, test_size = 0.2, random_state = 42)

# ------------------------------------------------------------
# TRAIN
# ------------------------------------------------------------

if option in ("train", "train+test"):

    print(f"Training classifier {model_name}:\n")

    train_dataset, val_dataset = Classic_Train_Test_Split(train_dataset, test_size = 0.1, random_state = 42)

    X_train, y_train, w_train = Create_Cls_Input_Output(train_dataset)
    X_val, y_val, w_val = Create_Cls_Input_Output(val_dataset)

    y_np = y_train.to_numpy().astype(int)
    if w_train is None:
        pos_sum = (y_np==1).sum()
        neg_sum = (y_np==0).sum()
    else:
        w_np = w_train.to_numpy().astype(float)
        pos_sum = w_np[y_np==1].sum()
        neg_sum = w_np[y_np==0].sum()  
    scale_pos_weight = float(neg_sum / max(pos_sum, 1e-9))

    print(scale_pos_weight)

    gbdt = LGBM.LGBMClassifier(
        objective = "binary",
        boosting_type = "gbdt",
        data_sample_strategy = "goss",
        top_rate = 0.7910672926669272,
        other_rate = 0.2021802925480743,
        learning_rate = 0.25692079420685016,
        n_estimators = 5000,
        num_leaves = 1789,
        max_depth = 5,
        max_bin = 352,
        min_child_weight = 219,
        reg_lambda = 20.056500934437985,
        reg_alpha = 12.778866211997414,
        colsample_bytree = 0.8444485432601021,
        scale_pos_weight = scale_pos_weight, #1.4280287971214773,
        verbose = -1,
        seed = 69,
        metric = ["auc", "binary_logloss"],
    )

    gbdt.fit(
        X_train.to_pandas(), y_train.to_numpy().ravel(),
        eval_set = [
            (X_val.to_pandas(), y_val.to_numpy().ravel()),
            (X_train.to_pandas(), y_train.to_numpy().ravel())
        ],
        callbacks = [
            LGBM.early_stopping(first_metric_only = True, stopping_rounds = 50, verbose = True),
            LGBM.log_evaluation()
        ]
    )

    gbdt.booster_.save_model(f"{model_dir}/{model_name}.txt")

    p_val_raw = predict_p_mu(gbdt, X_val.to_pandas())
    y_val = y_val.to_numpy().astype(int)
    w_val = w_val.to_numpy().astype(float)

    iso = IsotonicRegression(out_of_bounds = "clip")
    iso.fit(p_val_raw, y_val, sample_weight = w_val)
    joblib.dump(iso, f"/home/akravka/Signal_Analysis/isotonic_{model_name}.pkl")

    p_val = iso.predict(p_val_raw)

    TARGET_PURITY = 0.9
    MIN_EFF = 0.0

    R_EDGES = np.array([0, 200, 400, 600, 800, 1000, 10_000], dtype=float)
    THETA_EDGES  = np.array([0, 27, 40, 53, 65], dtype = float)

    r_val   = val_dataset.get_column("r_sp").to_numpy()
    theta_d = np.degrees(val_dataset.get_column("prim_zenith").to_numpy())
    rb = np.digitize(r_val, R_EDGES) - 1
    tb = np.digitize(theta_d, THETA_EDGES) - 1

    thr_map = {}
    for ir in range(len(R_EDGES)-1):
        for it in range(len(THETA_EDGES)-1):
            m = (rb==ir) & (tb==it)
            if not np.any(m): 
                continue
            thr_map[f"r{ir}_t{it}"] = pick_thr_for_purity(p_val[m], y_val[m], None if w_val is None else w_val[m], TARGET_PURITY, MIN_EFF)

    with open(f"/home/akravka/Signal_Analysis/thr_{model_name}.json", "w") as f:
        json.dump({
            "R_EDGES": R_EDGES.tolist(),
            "THETA_EDGES": THETA_EDGES.tolist(),
            "thresholds": thr_map,
            "target_purity": TARGET_PURITY,
            "min_eff": MIN_EFF
        }, f, indent=2)

# ------------------------------------------------------------
# LOAD (for test-only or after training)
# ------------------------------------------------------------

if option in ("test", "train+test"): 
    
    gbdt = LGBM.Booster(model_file = f"{model_dir}/{model_name}.txt")  

    from pathlib import Path
    import joblib, json, numpy as np

    iso = None
    iso_path = Path(f"/home/akravka/Signal_Analysis/isotonic_{model_name}.pkl")
    if iso_path.exists():
        iso = joblib.load(iso_path)

    with open(f"/home/akravka/Signal_Analysis/thr_{model_name}.json", "r") as f:
        thr_info = json.load(f)

# ------------------------------------------------------------
# TEST + plots
# ------------------------------------------------------------

if option in ("test", "train+test"):

    print(f"Creating plots for classifier {model_name}:\n")

    aucs = []
    effs_ml, purities_ml = [], []
    effs_cut, purities_cut = [], []
    test_energies, test_zeniths, cr_spectrum_weights = [], [], []

    output_dir_name = f"{had_name}_{prim_name}_logE{logE_name}_Model={model_name}"

    output_dir = f"/home/akravka/Signal_Analysis/{output_dir_name}"
    print(f"Saving plots to {output_dir}.")
    makedirs(output_dir, exist_ok = True)

    uniq = test_dataset.select(["primary", "logE", "theta_bin"]).unique()

    for test_primary, test_energy, test_theta_bin in tqdm(uniq.iter_rows(), total = uniq.height):

        test_dataset_one_event = test_dataset.filter(
            (pl.col("primary") == test_primary) & (pl.col("logE") == test_energy) & (pl.col("theta_bin") == test_theta_bin)
        )

        if test_theta_bin == "0-27": zenith_deg = 13.5
        elif test_theta_bin == "27-40": zenith_deg = 33.5
        elif test_theta_bin == "40-53": zenith_deg = 46.5
        elif test_theta_bin == "53-65": zenith_deg = 59

        survive = test_dataset_one_event.get_column("survive").to_numpy().astype(int)

        X_test, y_test, w_test = Create_Cls_Input_Output(test_dataset_one_event)
        y_test = y_test.to_numpy().astype(int)
        w_test = w_test.to_numpy().astype(float)

        p_raw = predict_p_mu(gbdt, X_test.to_pandas())
        p_mu  = apply_calib(iso, p_raw)

        from sklearn.metrics import roc_auc_score
        try:
            auc = roc_auc_score(y_test, p_mu, sample_weight = w_test)
        except ValueError:
            auc = np.nan

        aucs.append(auc)

        mu_hp_flag = apply_thr_perbin(test_dataset_one_event, p_mu, thr_info)   

        sel = (mu_hp_flag == 1)
        sel_cut = (survive == 1)

        def _wsum(mask, w):
            if w is None: return int(np.sum(mask))
            return float(np.sum(w[mask]))

        tp = _wsum(sel & (y_test==1), w_test)
        fp = _wsum(sel & (y_test==0), w_test)
        fn = _wsum((~sel) & (y_test==1), w_test)

        purity_ml = 0.0 if (tp+fp)==0 else tp/(tp+fp)
        eff_ml    = 0.0 if (tp+fn)==0 else tp/(tp+fn)

        tp_cut = _wsum(sel_cut & (y_test==1), w_test)
        fp_cut = _wsum(sel_cut & (y_test==0), w_test)
        fn_cut = _wsum((~sel_cut) & (y_test==1), w_test)

        eff_cut    = 0.0 if (tp_cut + fn_cut)==0 else tp_cut / (tp_cut + fn_cut)
        purity_cut = 0.0 if (tp_cut + fp_cut)==0 else tp_cut / (tp_cut + fp_cut)

        test_energies.append(float(test_energy))
        test_zeniths.append(zenith_deg)

        effs_ml.append(eff_ml)
        purities_ml.append(purity_ml)
        effs_cut.append(eff_cut)
        purities_cut.append(purity_cut)

        event_key = ["Run", "Event", "SubEvent"]

        evt_w_sum = (
            test_dataset_one_event
            .select(event_key + ["weights"])
            .unique(subset = event_key)
            .select(pl.col("weights").sum())
            .item()
        )

        cr_spectrum_weights.append(float(evt_w_sum))

        test_dataset_one_event = test_dataset_one_event.with_columns(
            mu_hp_flag = pl.Series("mu_hp_flag", mu_hp_flag).cast(pl.Int8)
        )

        Hist_1D_Superimposed(
            [p_mu[y_test==1], p_mu[y_test==0]],
            [r"$P_\mu$ (truth=mu)", r"$P_\mu$ (truth=EM)"],
            ["blue","orange"], ["-","-"], r"$P_\mu$",
            f"{output_dir}/Pmu_truth_split_{test_primary}_{test_energy}_{test_theta_bin}.png",
            xlim=[0,1], no_bins=40,
            fill=False,
            title=rf"{test_primary}, log($E$/GeV) = {test_energy}, $\theta = {zenith_deg:.2f}^\circ$",
            text_box=(
                r"$\mathrm{AUC} = $" + f"{auc:.3f}\n" +
                r"$\mathrm{Purity}_{HP} = $" + f"{purity_ml:.3f}\n" +
                r"$\epsilon_{\mu,HP} = $" + f"{eff_ml:.3f}"
            ),
        )

    aucs      = np.array(aucs, dtype=float)
    eff_ml   = np.array(effs_ml, dtype=float)
    pur_ml    = np.array(purities_ml, dtype=float)
    eff_cut = np.asarray(effs_cut, dtype=float)
    pur_cut = np.asarray(purities_cut, dtype=float)
    w_groups = np.asarray(cr_spectrum_weights, dtype=float)

    Hist_1D(aucs, r"AUC", "blue", r"AUC", rf"{output_dir}/AUC",
            xlim=[0.5,1.0], no_bins=40, weights=w_groups, y_label="$dN/dx$ [A.U.]")

    Hist_1D_Superimposed(
        x_vars        = [pur_ml, pur_cut],
        legend_labels = [r"Purity (ML)", r"Purity (cuts)"],
        colors        = ["blue", "orange"],
        linestyles    = ["-", "-."],
        x_label       = r"Purity",
        save_path     = f"{output_dir}/Purities_ML_vs_Cuts.png",
        xlim          = [0, 1],
        no_bins       = 40,
        weights       = [w_groups, w_groups],
        fill          = False,
        y_label       = r"$dN/dx$ [A.U.]"
    )
    Hist_1D_Superimposed(
        x_vars        = [eff_ml, eff_cut],
        legend_labels = [r"$\epsilon_\mu$ (ML)", r"$\epsilon_\mu$ (cuts)"],
        colors        = ["blue", "orange"],
        linestyles    = ["-", "-."],
        x_label       = r"$\epsilon_\mu$",
        save_path     = f"{output_dir}/Efficiencies_ML_vs_Cuts.png",
        xlim          = [0, 1],
        no_bins       = 40,
        weights       = [w_groups, w_groups], 
        fill          = False,
        y_label       = r"$dN/dx$ [A.U.]"
    )

    Profile_1D(test_energies, aucs,   r"AUC", "blue", r"log($E$/GeV)", r"AUC",
            rf"{output_dir}/Profile_logE_AUC", xlim=[6.95,7.95], no_bins=10, weights=w_groups)
    Profile_1D(test_zeniths, aucs,    r"AUC", "blue", r"$\theta$ [$^{\circ}$]", r"AUC",
                rf"{output_dir}/Profile_Theta_AUC", xlim=[0,66], no_bins=33, weights=w_groups)

    Profile_1D_Superimposed(
        x_vars        = [test_energies, test_energies],
        y_vars        = [eff_ml, eff_cut],
        legend_labels = [r"$\epsilon_\mu$ (ML)", r"$\epsilon_\mu$ (cuts)"],
        colors        = ["blue", "orange"],
        x_label       = r"log($E$/GeV)",
        y_label       = r"$\epsilon_\mu$",
        save_path     = f"{output_dir}/Profile_logE_Efficiencies.png",
        xlim          = [6.95, 7.95],
        no_bins       = 10,
        weights       = [w_groups, w_groups]   # one per series
    )
    Profile_1D_Superimposed(
        x_vars        = [test_zeniths, test_zeniths],
        y_vars        = [eff_ml, eff_cut],
        legend_labels = [r"$\epsilon_\mu$ (ML)", r"$\epsilon_\mu$ (cuts)"],
        colors        = ["blue", "orange"],
        x_label       = r"$\theta$ [$^{\circ}$]",
        y_label       = r"$\epsilon_\mu$",
        save_path     = f"{output_dir}/Profile_Theta_Efficiencies.png",
        xlim          = [0, 66],
        no_bins       = 33,
        weights       = [w_groups, w_groups]
    )
    Profile_1D_Superimposed(
        x_vars        = [test_energies, test_energies],
        y_vars        = [pur_ml, pur_cut],
        legend_labels = [r"Purity (ML)", r"Purity (cuts)"],
        colors        = ["blue", "orange"],
        x_label       = r"log($E$/GeV)",
        y_label       = r"Purity",
        save_path     = f"{output_dir}/Profile_logE_Purities.png",
        xlim          = [6.95, 7.95],
        no_bins       = 10,
        weights       = [w_groups, w_groups]
    )
    Profile_1D_Superimposed(
        x_vars        = [test_zeniths, test_zeniths],
        y_vars        = [pur_ml, pur_cut],
        legend_labels = [r"Purity (ML)", r"Purity (cuts)"],
        colors        = ["blue", "orange"],
        x_label       = r"$\theta$ [$^{\circ}$]",
        y_label       = r"Purity",
        save_path     = f"{output_dir}/Profile_Theta_Purities.png",
        xlim          = [0, 66],
        no_bins       = 33,
        weights       = [w_groups, w_groups]
    )

print("Done :)")
