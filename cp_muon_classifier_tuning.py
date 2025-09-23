import sys
sys.path.append("../Include")

from Functions import *
from Feature_Engineering import *
from Plots import *

import lightgbm as LGBM
from sklearn.metrics import roc_auc_score, average_precision_score, balanced_accuracy_score
from sklearn.isotonic import IsotonicRegression

from scipy.stats import ks_2samp

from hyperopt import hp, pyll, tpe, fmin, Trials, STATUS_OK, STATUS_FAIL
import json, joblib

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

hadronic_interactions_models = ["SIBYLL2.3d"]
primary_particles = ["proton", "Fe"]
log_energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

had_name = "+".join(hadronic_interactions_models)
prim_name = "+".join(primary_particles)
logE_name = "-".join([log_energies[0], log_energies[-1]]) if len(log_energies) > 1 else log_energies[0]

results_dir = "/home/akravka/Signal_Analysis"
makedirs(results_dir, exist_ok = True)

results_file = f"{results_dir}/muon_cls_lgbm.txt"

with open(results_file, "w") as f:
    f.write(f"{model_name} tuning run\n\n")

def log_results(text):
    with open(results_file, "a") as f:
        f.write(text + "\n\n")

# -----------------------------------------------------------
# Matching CORSIKA muons to I3 muons
# -----------------------------------------------------------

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
            )  
            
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

            dataframes.append(df_individual)

full_dataset = pl.concat(dataframes)

full_dataset_rest, full_dataset = Classic_Train_Test_Split(full_dataset, test_size = 0.05, random_state = 42)

# -----------------------------------------------------------
# Train/Test on Component Pulses
# -----------------------------------------------------------

FEATURES = ["prim_zenith", "prim_azimuth", "x_c", "y_c", "t_c", "x", "y", "r_sp", "csi", "delta", "time", "t_rec", "charge", "charge_vem", "HLC_flag"]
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

orig_train_dataset, orig_test_dataset = Classic_Train_Test_Split(full_dataset, test_size = 0.2, random_state = 42)
orig_train_dataset, orig_val_dataset  = Classic_Train_Test_Split(orig_train_dataset,  test_size = 0.1, random_state = 42)

# -------------------------------
# Config: what to tune FOR
# -------------------------------

TUNE_OBJECTIVE = "eff_at_purity"  

TARGET_PURITY  = 0.90              

R_EDGES     = np.array([0, 200, 400, 600, 800, 1000, 10_000], dtype=float)
THETA_EDGES = np.array([0, 27, 40, 53, 65], dtype=float)

# -------------------------------
# Hyperparameter space
# -------------------------------

hyperparameter_space = {
    "model_selection": hp.choice("model_selection", ["gbdt", "rf"]),
    "data_sample_strategy": hp.choice("data_sample_strategy", [
        {
            "strategy": "goss",
            "top_rate": hp.uniform("top_rate", 0, 1),
            "other_rate_fraction": hp.uniform("other_rate_fraction", 0, 1)
        },
        {
            "strategy": None,
            "bagging_freq": pyll.scope.int(hp.quniform("bagging_freq", 1, 5, 1))
        }
    ]),
    "learning_rate":    hp.uniform("learning_rate", 0.001, 1),
    "num_leaves":       pyll.scope.int(hp.quniform("num_leaves", 2, 2000, 1)),
    "max_bin":          pyll.scope.int(hp.quniform("max_bin", 32, 1024, 32)),
    "max_depth":        pyll.scope.int(hp.quniform("max_depth", 1, 20, 1)),
    "min_child_weight": pyll.scope.int(hp.quniform("min_child_weight", 0, 10000, 1)),
    "lambda":           hp.uniform("lambda", 0, 100),
    "alpha":            hp.uniform("alpha", 0, 100),
    "colsample_bytree": hp.uniform("colsample_bytree", 0, 1),
    "subsample":        hp.uniform("subsample", 0, 1),
    "n_estimators":     pyll.scope.int(hp.quniform("n_estimators", 100, 1000, 100)),
}

base_features =  {
    "angle": ["prim_zenith", "prim_azimuth", "csi"],
    "non_angle": ["x_c", "y_c", "t_c", "x", "y", "r_sp", "delta", "time", "t_rec", "charge", "charge_vem"]
}

new_feature_space = {}

for i in range(10):

    for f_type, f_list in base_features.items():
        
        for f in f_list:

            individual_feature_transformation_space = {
                f"{f}_transformation{i}": hp.choice(f"{f}_transformation{i}", transformations[f_type]),
                f"{f}_negate{i}": hp.randint(f"{f}_negate{i}", 2),
                f"{f}_invert{i}": hp.randint(f"{f}_invert{i}", 2),
            }

            new_feature_space = {**new_feature_space, **individual_feature_transformation_space}

        individual_feature_operation_space = {
            f"{f_type}_operation{i}": hp.choice(f"{f_type}_operation{i}", operations["individual"])
        }

        combined_feature_transformation_space = {
            f"{f_type}_feature{i}": hp.choice(f"{f_type}_feature{i}", f_list),
            f"{f_type}_transformation{i}": hp.choice(f"{f_type}_transformation{i}", transformations[f_type]),
            f"{f_type}_negate{i}": hp.randint(f"{f_type}_negate{i}", 2),
            f"{f_type}_invert{i}": hp.randint(f"{f_type}_invert{i}", 2),
        }

        new_feature_space = {**new_feature_space, **individual_feature_operation_space, **combined_feature_transformation_space}

    combined_feature_operation_space = {
        f"combined_operation{i}": hp.choice(f"combined_operation{i}", operations["combined"])
    }

    new_feature_space = {**new_feature_space, **combined_feature_operation_space}

space = {**hyperparameter_space, **new_feature_space}

trials = Trials()

# -------------------------------
# Objective
# -------------------------------

def Objective(space, objective = TUNE_OBJECTIVE, orig_train_dataset = orig_train_dataset, orig_val_dataset = orig_val_dataset, orig_test_dataset = orig_test_dataset, trials = trials):

    print(f"\n\n\nTrial {len(trials)}\n")

    train_dataset = orig_train_dataset.clone()
    val_dataset   = orig_val_dataset.clone()
    test_dataset  = orig_test_dataset.clone()

    TUNE_OBJECTIVE = objective

    X_train, y_train, w_train = Create_Cls_Input_Output(train_dataset)
    X_val,   y_val,   w_val   = Create_Cls_Input_Output(val_dataset)
    X_test,  y_test,  w_test  = Create_Cls_Input_Output(test_dataset)

    y_train = y_train.to_numpy()
    w_train = w_train.to_numpy()
    y_val   = y_val.to_numpy()
    w_val   = w_val.to_numpy()
    y_test  = y_test.to_numpy()
    w_test  = w_test.to_numpy()

    pos_sum = float(np.sum(w_train[y_train == 1]))
    neg_sum = float(np.sum(w_train[y_train == 0]))
    spw     = (neg_sum / max(pos_sum, 1e-12))

    for i in range(10):
        for f_type, f_list in base_features.items():
            X_train, X_val, X_test = Create_Feature_for_Datasets(
                [X_train, X_val, X_test],
                f_list,
                [space[f"{f_list[0]}_transformation{i}"], space[f"{f_list[1]}_transformation{i}"]],
                [space[f"{f_list[0]}_negate{i}"],         space[f"{f_list[1]}_negate{i}"]],
                [space[f"{f_list[0]}_invert{i}"],         space[f"{f_list[1]}_invert{i}"]],
                space[f"{f_type}_operation{i}"]
            )

        X_train, X_val, X_test = Create_Feature_for_Datasets(
            [X_train, X_val, X_test],
            [space[f"angle_feature{i}"], space[f"non_angle_feature{i}"]],
            [space[f"angle_transformation{i}"], space[f"non_angle_transformation{i}"]],
            [space[f"angle_negate{i}"],         space[f"non_angle_negate{i}"]],
            [space[f"angle_invert{i}"],         space[f"non_angle_invert{i}"]],
            space[f"combined_operation{i}"]
        )

    print(X_train.shape)

    print("\nInitial Training...", end=" ")

    shared_model_params = {
        "objective": "binary",
        "max_depth":        space["max_depth"],
        "num_leaves":       space["num_leaves"],
        "max_bin":          space["max_bin"],
        "min_child_weight": space["min_child_weight"],
        "reg_lambda":       space["lambda"],
        "reg_alpha":        space["alpha"],
        "colsample_bytree": space["colsample_bytree"],
        "scale_pos_weight": float(spw),
        "verbose": -1,
        "seed": 69,
    }

    model_selection = space["model_selection"]
    updated_importances = None

    if model_selection == "gbdt":
        params = shared_model_params.copy()
        params["boosting_type"]  = "gbdt"
        params["learning_rate"]  = space["learning_rate"]
        params["n_estimators"]   = 5000

        if space["data_sample_strategy"]["strategy"] == "goss":
            params["data_sample_strategy"] = "goss"
            params["top_rate"]   = space["data_sample_strategy"]["top_rate"]
            params["other_rate"] = (1 - space["data_sample_strategy"]["top_rate"]) * space["data_sample_strategy"]["other_rate_fraction"]
        else:
            params["data_sample_strategy"] = None
            params["subsample"]    = space["subsample"]
            params["bagging_freq"] = space["data_sample_strategy"]["bagging_freq"]

        clf_split = LGBM.LGBMClassifier(**{**params, "importance_type": "split"})
        clf_gain  = LGBM.LGBMClassifier(**{**params, "importance_type": "gain"})

        clf_split.fit(
            X_train.to_pandas(), y_train,
            eval_set=[(X_val.to_pandas(), y_val)],
            eval_metric="binary_logloss",
            callbacks=[LGBM.early_stopping(stopping_rounds=10, verbose=False)],
        )
        clf_gain.fit(
            X_train.to_pandas(), y_train,
            eval_set=[(X_val.to_pandas(), y_val)],
            eval_metric="binary_logloss",
            callbacks=[LGBM.early_stopping(stopping_rounds=10, verbose=False)],
        )

        if not any(clf_split.feature_importances_) or not any(clf_gain.feature_importances_):
            print(1e10, "\n\n\n\n")
            return {"loss": 1e10, "status": STATUS_FAIL}

        imp = np.mean(
            [
                np.array(clf_split.feature_importances_) / max(np.sum(clf_split.feature_importances_), 1e-12) * 100.0,
                np.array(clf_gain.feature_importances_)  / max(np.sum(clf_gain.feature_importances_),  1e-12) * 100.0,
            ],
            axis=0,
        )
        updated_importances = dict(zip(X_train.columns, imp))

    elif model_selection == "rf":
        params = shared_model_params.copy()
        params["boosting_type"]        = "rf"
        params["data_sample_strategy"] = None
        params["n_estimators"]         = space["n_estimators"]
        params["subsample"]            = space["subsample"]
        params["bagging_freq"]         = 1

        clf_split = LGBM.LGBMClassifier(**{**params, "importance_type": "split"})
        clf_gain  = LGBM.LGBMClassifier(**{**params, "importance_type": "gain"})

        clf_split.fit(
            X_train.to_pandas(), y_train,
            eval_set=[(X_val.to_pandas(), y_val)],
            eval_metric="binary_logloss",
        )
        clf_gain.fit(
            X_train.to_pandas(), y_train,
            eval_set=[(X_val.to_pandas(), y_val)],
            eval_metric="binary_logloss",
        )

        if not any(clf_split.feature_importances_) or not any(clf_gain.feature_importances_):
            print(1e10, "\n\n\n\n")
            return {"loss": 1e10, "status": STATUS_FAIL}

        imp = np.mean(
            [
                np.array(clf_split.feature_importances_) / max(np.sum(clf_split.feature_importances_), 1e-12) * 100.0,
                np.array(clf_gain.feature_importances_)  / max(np.sum(clf_gain.feature_importances_),  1e-12) * 100.0,
            ],
            axis=0,
        )
        updated_importances = dict(zip(X_train.columns, imp))

    else:
        raise ValueError(f"Unknown model_selection: {model_selection}")

    print("Done")
    print("Updated Training...", end=" ")

    kept_features = [k for k, v in updated_importances.items() if v >= 5.0]
    if len(kept_features) == 0:
        print(1e10, "\n\n\n\n")
        return {"loss": 1e10, "status": STATUS_FAIL}

    X_train = X_train.select(kept_features)
    X_val   = X_val.select(kept_features)
    X_test  = X_test.select(kept_features)

    if model_selection == "gbdt":
        final_params = params.copy()  
        lgbm = LGBM.LGBMClassifier(**final_params)
        lgbm.fit(
            X_train.to_pandas(), y_train,
            eval_set=[(X_val.to_pandas(), y_val)],
            eval_metric="binary_logloss",
            callbacks=[LGBM.early_stopping(stopping_rounds=10, verbose=False)],
        )
    else:
        final_params = params.copy()
        lgbm = LGBM.LGBMClassifier(**final_params)
        lgbm.fit(
            X_train.to_pandas(), y_train,
            eval_set=[(X_val.to_pandas(), y_val)],
            eval_metric="binary_logloss",
        )

    print("Done\n")

    p_val_raw = predict_p_mu(lgbm, X_val.to_pandas())

    iso = IsotonicRegression(out_of_bounds="clip")
    try:
        iso.fit(p_val_raw, y_val, sample_weight=w_val)
        p_val = iso.predict(p_val_raw)
    except Exception:
        p_val = p_val_raw  

    p_test_raw = predict_p_mu(lgbm, X_test.to_pandas())
    p_test = iso.predict(p_test_raw) if hasattr(iso, "predict") else p_test_raw

    if TUNE_OBJECTIVE == "auc":
        try:
            auc = roc_auc_score(y_test, p_test, sample_weight=w_test)
        except ValueError:
            auc = 0.5
        loss = -auc
        metric_log = {"auc": auc}

    elif TUNE_OBJECTIVE == "ap":
        try:
            ap = average_precision_score(y_test, p_test, sample_weight=w_test)
        except TypeError:
            ap = average_precision_score(y_test, p_test)
        loss = -ap
        metric_log = {"ap": ap}

    elif TUNE_OBJECTIVE == "eff_at_purity":
        thr_info = _build_thr_map_from_val(
            p_val, y_val, w_val, val_dataset, R_EDGES, THETA_EDGES, target_purity=TARGET_PURITY, min_eff=0.0
        )
        mu_hp_flag = apply_thr_perbin(test_dataset, p_test, thr_info).astype(np.int8)
        sel = (mu_hp_flag == 1)
        tp = _weighted_sum(sel & (y_test==1), w_test)
        fp = _weighted_sum(sel & (y_test==0), w_test)
        fn = _weighted_sum((~sel) & (y_test==1), w_test)
        purity = 0.0 if (tp+fp)==0 else tp/(tp+fp)
        eff    = 0.0 if (tp+fn)==0 else tp/(tp+fn)
        pen = purity_penalty_factor_quad(purity, TARGET_PURITY, alpha = 25)
        loss = -(eff if purity >= TARGET_PURITY else eff * pen)
        metric_log = {"eff_at_purity": eff, "purity_achieved": purity}

    elif TUNE_OBJECTIVE == "bacc":
        thr_info = _build_thr_map_from_val(
            p_val, y_val, w_val, val_dataset, R_EDGES, THETA_EDGES, target_purity=TARGET_PURITY, min_eff=0.0
        )
        sel = apply_thr_perbin(test_dataset, p_test, thr_info).astype(np.int8)  # predicted muon=1/0
        y_pred = sel
        try:
            bacc = balanced_accuracy_score(y_test, y_pred, sample_weight=w_test)
        except TypeError:
            bacc = balanced_accuracy_score(y_test, y_pred)
        loss = -bacc
        metric_log = {"bacc": bacc}

    else:
        try:
            auc = roc_auc_score(y_test, p_test, sample_weight=w_test)
        except ValueError:
            auc = 0.5
        loss = -auc
        metric_log = {"auc": auc}

    trial_idx = len(trials)
    log_payload = {
        "trial": trial_idx,
        "loss": float(loss),
        "metrics": metric_log,
        "final_params": final_params,          
        "kept_features": list(X_train.columns)
    }
    log_results(json.dumps(log_payload, default = float))

    return {"loss": loss, "status": STATUS_OK}

best = fmin(fn=Objective, space=space, algo=tpe.suggest, max_evals=1000, trials=trials)

best_trial   = trials.best_trial
best_loss    = float(best_trial["result"]["loss"])
best_metrics = best_trial["result"].get("metrics", {})

line = f"[BEST] objective(loss)={best_loss:.3f}"
print(line)

with open(results_file, "a") as f:
    f.write("===========================\n\n")
    f.write(line + "\n")
