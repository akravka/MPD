import sys
sys.path.append("../Include")

from Functions import *
from Feature_Engineering import *
from Under_Over_Sampling import *
from Plots import *

import lightgbm as LGBM

from sklearn.linear_model import Ridge
from hyperopt import hp, pyll, Trials, fmin, tpe, STATUS_OK, STATUS_FAIL

from scipy.stats import ks_2samp, wasserstein_distance

#############################################################

pl.Config.set_tbl_hide_column_data_types(False)
pl.Config.set_tbl_hide_dataframe_shape(False)
pl.Config.set_tbl_rows(20)
pl.Config.set_tbl_cols(50)
pl.Config(fmt_str_lengths = 70)  

#mpl.rcParams['figure.dpi'] = 300

#############################################################

print("\n\n\nFeature Tuning on Component Pulses:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

sim_files_dir = "/data/user/akravka/MPD/IceTop/Data"
output_root_dir = "/home/akravka/MPD_Reconstruction/Results/ComponentPulses/Tuning"

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

if len(sys.argv) == 5:

    hadronic_interactions_models = [h for h in sys.argv[2].split()]
    primary_particles = [p for p in sys.argv[3].split()]
    log_energies = [e for e in sys.argv[4].split()]

    print(hadronic_interactions_models)
    print(primary_particles)
    print(log_energies)

else:

    hadronic_interactions_models = ["SIBYLL"]
    primary_particles = ["proton", "Fe"]
    log_energies = ["7.5", "7.6", "7.7", "7.8", "7.9"]

radial_distance_cut = 200
arrival_time_cut = 0

id_first_file = "0000"
no_files = 500

vars_to_load = [
    "x_f", 
    "y_f",
    "ct_rec", 
    "zMUADDI",
    "XMUADDI",
    "wf"
]

had_name = "+".join(hadronic_interactions_models)
prim_name = "+".join(primary_particles)
logE_name = "-".join([log_energies[0], log_energies[-1]]) if len(log_energies) > 1 else log_energies[0]

# -----------------------------------------------------------
# Defining tuning features
# -----------------------------------------------------------

lgbm_objective_choices = ["mse", "mae", "huber", "fair", "poisson", "quantile", "mape", "gamma", "tweedie"]
lgbm_objective = sys.argv[1] 

if lgbm_objective not in lgbm_objective_choices:

    print(f"LGBM objective error - select one of the following: {lgbm_objective_choices}")
    sys.exit(0)

log_target = False if lgbm_objective in ["mse", "mae", "poisson", "mape", "gamma", "tweedie"] else True

hyperopt_objective_choices = ["m", "s", "ha", "w", "ks", "haw", "haks", "wks", "hawks"]
hyperopt_objective = sys.argv[2] 

if hyperopt_objective not in hyperopt_objective_choices:

    print(f"HYPEROPT objective error - select one of the following: {hyperopt_objective_choices}")
    sys.exit(1)

objectives = [lgbm_objective, hyperopt_objective]

# -----------------------------------------------------------
# Defining additional variables & regression algorithm
# -----------------------------------------------------------

def Create_Input_Output(dataset, log_target = log_target):

    zenith_angle = dataset.get_column("prim_zenith")
    azimuth_angle = dataset.get_column("prim_azimuth")
    polar_angle = dataset.get_column("csi")
    radial_distance = dataset.get_column("r_sp")
    delta = dataset.get_column("delta")
    arrival_time = dataset.get_column("t_rec")
    charge = dataset.get_column("charge_vem")

    production_distance = dataset.get_column("zMUADDI")

    features = pl.DataFrame(
        {
            "zenith_angle": zenith_angle,
            "azimuth_angle": azimuth_angle,
            "polar_angle": polar_angle,
            "radial_distance": radial_distance,
            "delta": delta,
            "arrival_time": arrival_time,
            "charge": charge
        }
    )
    target = pl.DataFrame(
        {
            "production_distance": np.log10(production_distance) if log_target else production_distance
        }
    )

    return features, target

dataframes = []

for had_model in hadronic_interactions_models:

    for primary in primary_particles:

        for energy in log_energies:

            print(f"\n{had_model} - {primary} - logE{energy}:\n")

            if primary == "proton": primary_particle_dirname = "p"
            else: primary_particle_dirname = primary

            parquet_file_path = f"{sim_files_dir}/{primary_particle_dirname}/{energy}/MPD_CORSIKA_ComponentPulses_{had_model}_{primary}_{energy}.parquet"

            df_individual = pl.read_parquet(parquet_file_path)
            df_individual = df_individual.cast({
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
                "count": pl.UInt16,
            })
            dataframes.append(df_individual)

full_dataset = pl.concat(dataframes)
full_dataset = full_dataset.filter((pl.col("r_sp") >= radial_distance_cut) & (pl.col("t_rec") >= arrival_time_cut))

orig_train_dataset, orig_test_dataset = Train_Test_Split(full_dataset, test_size = 0.2)
orig_train_dataset, orig_val_dataset = Train_Test_Split(orig_train_dataset, test_size = 0.1)

# -----------------------------------------------------------
# Defining tuning phase space
# -----------------------------------------------------------

hyperparameter_space = {
    "model_stacking": hp.choice("model_stacking", [
        {
            "stacking": False,
            "model_selection": hp.choice("model_selection", ["gbdt", "rf"])
        },
        {
            "stacking": True,
            "ridge_alpha": hp.loguniform("ridge_alpha", np.log(1e-4), np.log(1e4))
        }
    ]),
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
    "learning_rate": hp.uniform("learning_rate", 0.001, 1),
    "num_leaves": pyll.scope.int(hp.quniform("num_leaves", 2, 2000, 1)),
    "max_bin": pyll.scope.int(hp.quniform("max_bin", 32, 1024, 32)),
    "max_depth": pyll.scope.int(hp.quniform("max_depth", 1, 20, 1)),
    "min_child_weight": pyll.scope.int(hp.quniform("min_child_weight", 0, 10000, 1)),
    "lambda": hp.uniform("lambda", 0, 100),
    "alpha": hp.uniform("alpha", 0, 100),
    "colsample_bytree": hp.uniform("colsample_bytree", 0, 1),
    "subsample": hp.uniform("subsample", 0, 1),
    "n_estimators": pyll.scope.int(hp.quniform("n_estimators", 100, 1000, 100))
}

if lgbm_objective == "tweedie":
    hyperparameter_space = {**hyperparameter_space, **{"tweedie_variance_power": hp.choice("tweedie_variance_power", [1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9])}}

base_features =  {
    "angle": ["zenith_angle", "azimuth_angle", "polar_angle"],
    "non_angle": ["radial_distance", "delta", "arrival_time", "charge"]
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

   
sampling_space = {
    "sampling": hp.choice("sampling", sampling_options),
    "cutoff": pyll.scope.int(hp.quniform("cutoff", 300, 1000, 50)),
    "bin_size": pyll.scope.int(hp.quniform("bin_size", 10, 200, 10))
}

space = {**hyperparameter_space, **new_feature_space, **sampling_space}

trials = Trials()

def Objective(space, objectives = objectives, log_target = log_target, orig_train_dataset = orig_train_dataset, orig_val_dataset = orig_val_dataset, orig_test_dataset = orig_test_dataset, trials = trials):

    print(f"\n\n\nTrial {len(trials)}\n")

    train_dataset = orig_train_dataset.clone()
    val_dataset = orig_val_dataset.clone()
    test_dataset = orig_test_dataset.clone()

    lgbm_objective, hyperopt_objective = objectives

    sampled_train_dataset = Sample_Dataset_Chunks(train_dataset.select(pl.exclude("model", "primary")), 3, space["sampling"], space["cutoff"], space["bin_size"])

    if space["model_stacking"]["stacking"] == True: 
        sampled_train_dataset, sampled_ridge_train_dataset = Train_Test_Split(sampled_train_dataset, test_size = 0.01)
        ridge_train_input, ridge_train_output = Create_Input_Output(sampled_ridge_train_dataset)
        
    train_input, train_output = Create_Input_Output(sampled_train_dataset)
    val_input, val_output = Create_Input_Output(val_dataset)
    test_input, _ = Create_Input_Output(test_dataset)

    for i in range(10):

        for f_type, f_list in base_features.items():

            if space["model_stacking"]["stacking"] != True: 
                train_input, val_input, test_input = Create_Feature_for_Datasets([train_input, val_input, test_input], f_list, [space[f"{f_list[0]}_transformation{i}"], space[f"{f_list[1]}_transformation{i}"]], [space[f"{f_list[0]}_negate{i}"], space[f"{f_list[1]}_negate{i}"]], [space[f"{f_list[0]}_invert{i}"], space[f"{f_list[1]}_invert{i}"]], space[f"{f_type}_operation{i}"])
            else:
                train_input, ridge_train_input, val_input, test_input = Create_Feature_for_Datasets([train_input, ridge_train_input, val_input, test_input], f_list, [space[f"{f_list[0]}_transformation{i}"], space[f"{f_list[1]}_transformation{i}"]], [space[f"{f_list[0]}_negate{i}"], space[f"{f_list[1]}_negate{i}"]], [space[f"{f_list[0]}_invert{i}"], space[f"{f_list[1]}_invert{i}"]], space[f"{f_type}_operation{i}"])
            
        if space["model_stacking"]["stacking"] != True: 
            train_input, val_input, test_input = Create_Feature_for_Datasets([train_input, val_input, test_input], [space[f"angle_feature{i}"], space[f"non_angle_feature{i}"]], [space[f"angle_transformation{i}"], space[f"non_angle_transformation{i}"]], [space[f"angle_negate{i}"], space[f"non_angle_negate{i}"]], [space[f"angle_invert{i}"], space[f"non_angle_invert{i}"]], space[f"combined_operation{i}"])
        else:
            train_input, ridge_train_input, val_input, test_input = Create_Feature_for_Datasets([train_input, ridge_train_input, val_input, test_input], [space[f"angle_feature{i}"], space[f"non_angle_feature{i}"]], [space[f"angle_transformation{i}"], space[f"non_angle_transformation{i}"]], [space[f"angle_negate{i}"], space[f"non_angle_negate{i}"]], [space[f"angle_invert{i}"], space[f"non_angle_invert{i}"]], space[f"combined_operation{i}"])

    print("\nInitial Training...", end = " ")

    shared_model_params = {
        "objective": lgbm_objective,
        "max_depth": space["max_depth"],
        "num_leaves": space["num_leaves"],
        "max_bin": space["max_bin"],
        "min_child_weight": space["min_child_weight"],
        "reg_lambda": space["lambda"],
        "reg_alpha": space["alpha"],
        "colsample_bytree": space["colsample_bytree"],
        "verbose": -1,
        "seed": 69
    }

    if lgbm_objective == "tweedie":
        shared_model_params["tweedie_variance_power"] = space["tweedie_variance_power"]

    updated_feature_importances = []

    if (space["model_stacking"]["stacking"] == False and space["model_stacking"]["model_selection"] == "gbdt") or space["model_stacking"]["stacking"] == True:

        gbdt_params = shared_model_params.copy()
        gbdt_params["boosting_type"] = "gbdt"
        gbdt_params["learning_rate"] = space["learning_rate"]
        gbdt_params["n_estimators"] = 5000

        if space["data_sample_strategy"]["strategy"] == "goss":
            gbdt_params["data_sample_strategy"] = "goss"
            gbdt_params["top_rate"] = space["data_sample_strategy"]["top_rate"]
            gbdt_params["other_rate"] = (1 - space["data_sample_strategy"]["top_rate"]) * space["data_sample_strategy"]["other_rate_fraction"]
        else: 
            gbdt_params["data_sample_strategy"] = None
            gbdt_params["subsample"] = space["subsample"]
            gbdt_params["bagging_freq"] = space["data_sample_strategy"]["bagging_freq"]

        gbdt_split = LGBM.LGBMRegressor(**{**gbdt_params, "importance_type": "split"})
        gbdt_gain = LGBM.LGBMRegressor(**{**gbdt_params, "importance_type": "gain"})

        gbdt_split.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective, callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

        gbdt_gain.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective, callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

        if not any(gbdt_split.feature_importances_) or not any(gbdt_gain.feature_importances_):

            print(1e10, "\n\n\n\n")
            return {"loss": 1e10, "status": STATUS_FAIL}

        gbdt_feature_importances = dict(zip(train_input.columns, np.mean([np.array(gbdt_split.feature_importances_)/np.sum(np.array(gbdt_split.feature_importances_))*100, np.array(gbdt_gain.feature_importances_)/np.sum(np.array(gbdt_gain.feature_importances_))*100], axis = 0)))

        updated_feature_importances.append({k: v for k, v in gbdt_feature_importances.items() if v >= 5})

    if (space["model_stacking"]["stacking"] == False and space["model_stacking"]["model_selection"] == "rf") or space["model_stacking"]["stacking"] == True:

        rf_params = shared_model_params.copy()
        rf_params["boosting_type"] = "rf"
        rf_params["data_sample_strategy"] = None
        rf_params["n_estimators"] = space["n_estimators"]
        rf_params["subsample"] = space["subsample"]
        rf_params["bagging_freq"] = 1

        rf_split = LGBM.LGBMRegressor(**{**rf_params, "importance_type": "split"})
        rf_gain = LGBM.LGBMRegressor(**{**rf_params, "importance_type": "gain"})

        rf_split.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective)

        rf_gain.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective)

        if not any(rf_split.feature_importances_) or not any(rf_gain.feature_importances_):

            print(1e10, "\n\n\n\n")
            return {"loss": 1e10, "status": STATUS_FAIL}

        rf_feature_importances = dict(zip(train_input.columns, np.mean([np.array(rf_split.feature_importances_)/np.sum(np.array(rf_split.feature_importances_))*100, np.array(rf_gain.feature_importances_)/np.sum(np.array(rf_gain.feature_importances_))*100], axis = 0)))

        updated_feature_importances.append({k: v for k, v in rf_feature_importances.items() if v >= 5})

    print("Done") 
    print("Updated Training...", end = " ")

    if (space["model_stacking"]["stacking"] == False and space["model_stacking"]["model_selection"] == "gbdt"):

        train_input = train_input.select(list(updated_feature_importances[0].keys()))
        val_input = val_input.select(list(updated_feature_importances[0].keys()))
        test_input = test_input.select(list(updated_feature_importances[0].keys()))

        lgbm = LGBM.LGBMRegressor(**gbdt_params)

        lgbm.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective, callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

    elif (space["model_stacking"]["stacking"] == False and space["model_stacking"]["model_selection"] == "rf"): 

        train_input = train_input.select(list(updated_feature_importances[0].keys()))
        val_input = val_input.select(list(updated_feature_importances[0].keys()))
        test_input = test_input.select(list(updated_feature_importances[0].keys()))

        lgbm = LGBM.LGBMRegressor(**rf_params)

        lgbm.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective)

    elif space["model_stacking"]["stacking"] == True:

        gbdt_train_input = train_input.select(list(updated_feature_importances[0].keys()))
        gbdt_ridge_train_input = ridge_train_input.select(list(updated_feature_importances[0].keys()))
        gbdt_val_input = val_input.select(list(updated_feature_importances[0].keys()))
        gbdt_test_input = test_input.select(list(updated_feature_importances[0].keys()))

        gbdt = LGBM.LGBMRegressor(**gbdt_params)

        gbdt.fit(gbdt_train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(gbdt_val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective, callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

        gbdt_ridge_train_pred = gbdt.predict(gbdt_ridge_train_input.to_pandas())
        gbdt_test_pred = gbdt.predict(gbdt_test_input.to_pandas())

        rf_train_input = train_input.select(list(updated_feature_importances[1].keys()))
        rf_ridge_train_input = ridge_train_input.select(list(updated_feature_importances[1].keys()))
        rf_val_input = val_input.select(list(updated_feature_importances[1].keys()))
        rf_test_input = test_input.select(list(updated_feature_importances[1].keys()))

        rf = LGBM.LGBMRegressor(**rf_params)

        rf.fit(rf_train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(rf_val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = lgbm_objective)

        rf_ridge_train_pred = rf.predict(rf_ridge_train_input.to_pandas())
        rf_test_pred = rf.predict(rf_test_input.to_pandas())

        ridge_train_input = pl.DataFrame({
            "gbdt": gbdt_ridge_train_pred,
            "rf": rf_ridge_train_pred
        })
        test_input = pl.DataFrame({
            "gbdt": gbdt_test_pred,
            "rf": rf_test_pred
        })

        ridge_alpha = space["model_stacking"]["ridge_alpha"]

        lgbm = Ridge(alpha = ridge_alpha, solver = "auto", max_iter = 10000)
        lgbm.fit(ridge_train_input.to_numpy(), ridge_train_output.to_numpy().ravel())

    print("Done\n")

    test_input = pl.concat([test_input, test_dataset.select(pl.col("primary")).rename({"primary": "primary_aux"}), test_dataset.select(pl.col("logE")).rename({"logE": "logE_aux"}), test_dataset.select(pl.col("prim_zenith")).rename({"prim_zenith": "prim_zenith_aux"})], how = "horizontal")

    test_primaries = []
    test_energies = []
    test_zeniths = []
    norm_hist_diffs = []
    ks_probs = []
    means = []
    stds = []
    wassersteins = []
    objectives_all_zeniths = []

    for test_primary, test_energy, test_zenith in test_dataset.select(["primary", "logE", "prim_zenith"]).unique().iter_rows():

        test_input_one_event = test_input.filter((pl.col("primary_aux") == test_primary) & (pl.col("logE_aux") == test_energy) & (pl.col("prim_zenith_aux") == test_zenith)).drop(["primary_aux", "logE_aux", "prim_zenith_aux"])

        test_input_one_event = test_input_one_event.to_pandas() if space["model_stacking"]["stacking"] != True else test_input_one_event.to_numpy()
        z_pred_one_event = lgbm.predict(test_input_one_event)
        z_pred_one_event = 10**z_pred_one_event if log_target else z_pred_one_event
        
        X_pred_one_event = np.array([z_to_X(z, np.cos(test_zenith)) for z in z_pred_one_event])
        X_MC_one_event = test_dataset.filter((pl.col("primary") == test_primary) & (pl.col("logE") == test_energy) & (pl.col("prim_zenith") == test_zenith)).get_column("XMUADDI").to_numpy()

        X_pred_one_event_hist = np.histogram(X_pred_one_event, np.arange(0, 2050, 50, dtype = np.int64))[0]
        X_MC_one_event_hist = np.histogram(X_MC_one_event, np.arange(0, 2050, 50, dtype = np.int64))[0]

        hist_diff = np.sum(np.absolute(X_pred_one_event_hist - X_MC_one_event_hist))
        norm_hist_diff = np.round(hist_diff/np.sum(X_MC_one_event_hist), 4)

        ks_test = ks_2samp(X_pred_one_event, X_MC_one_event)
        ks_prob = ks_test[1]

        bins = np.arange(0, 2050, 50)
        bin_centers = (bins[:-1] + bins[1:])/2
        wass = wasserstein_distance(bin_centers, bin_centers, X_pred_one_event_hist, X_MC_one_event_hist)

        delta = X_pred_one_event - X_MC_one_event
        mean = int(round(np.mean(delta), 0))
        std = int(round(np.std(delta), 0))

        zenith_deg = np.degrees(test_zenith)

        test_primaries.append(test_primary)
        test_energies.append(test_energy)
        test_zeniths.append(zenith_deg)
        norm_hist_diffs.append(norm_hist_diff)
        ks_probs.append(ks_prob)
        means.append(mean)
        stds.append(std)
        wassersteins.append(wass)

        if hyperopt_objective == "m": obj = np.absolute(mean)
        elif hyperopt_objective == "s": obj = std
        elif hyperopt_objective == "ha": obj = norm_hist_diff
        elif hyperopt_objective == "w": obj = wass
        elif hyperopt_objective == "ks":
            if ks_prob == 0.0: obj = 500.0
            else: obj = -np.log10(ks_prob)
        elif hyperopt_objective == "haw": obj = norm_hist_diff*wass*0.1
        elif hyperopt_objective == "haks": 
            if ks_prob == 0.0: obj = 500*norm_hist_diff*0.01
            else: obj = -np.log10(ks_prob)*norm_hist_diff*0.01
        elif hyperopt_objective == "wks":
            if ks_prob == 0.0: obj = 500*wass*0.01
            else: obj = -np.log10(ks_prob)*wass*0.01
        elif hyperopt_objective == "hawks":
            if ks_prob == 0.0: obj = 500*norm_hist_diff*wass*0.0001
            else: obj = -np.log10(ks_prob)*norm_hist_diff*wass*0.0001

        objectives_all_zeniths.append(obj)

    mean_objective = np.round(np.mean(np.array(objectives_all_zeniths)), 4)

    sampling_hp = ["sampling", "cutoff", "bin_size"]
    skip_keys = ["verbose", "seed"]
    dicts_hp = []
    models = []

    if (space["model_stacking"]["stacking"] == False and space["model_stacking"]["model_selection"] == "gbdt") or space["model_stacking"]["stacking"] == True:

        models.append("gbdt")

        dict_hp_gbdt = {
            "GBDT parameters": [f"{key}: {value}" for key, value in gbdt_params.items() if key not in skip_keys],
            "New features + Importances": [
                f"{feature}: {np.round(importance, 2)}%" 
                for feature, importance in updated_feature_importances[0].items()
            ],
            "Sampling": [f"{hp}: {space[hp]}" for hp in sampling_hp if hp in space]
        }
        df_hp_gbdt = pl.concat(
            items = [pl.DataFrame({_name: _values}) for _name, _values in dict_hp_gbdt.items()],
            how = "horizontal",
        ).with_columns([
            pl.col('New features + Importances').fill_null(" "), 
            pl.col('Sampling').fill_null(" ")
        ])
        dicts_hp.append(df_hp_gbdt)

    if (space["model_stacking"]["stacking"] == False and space["model_stacking"]["model_selection"] == "rf") or space["model_stacking"]["stacking"] == True:

        models.append("rf")

        imp_index = 1 if space["model_stacking"]["stacking"] == True else 0
        dict_hp_rf = {
            "RF parameters": [f"{key}: {value}" for key, value in rf_params.items() if key not in skip_keys],
            "New features + Importances": [
                f"{feature}: {np.round(importance, 2)}%" 
                for feature, importance in updated_feature_importances[imp_index].items()
            ],
            "Sampling": [f"{hp}: {space[hp]}" for hp in sampling_hp if hp in space]
        }
        df_hp_rf = pl.concat(
            items = [pl.DataFrame({_name: _values}) for _name, _values in dict_hp_rf.items()],
            how = "horizontal",
        ).with_columns([
            pl.col('New features + Importances').fill_null(" "), 
            pl.col('Sampling').fill_null(" ")
        ])
        dicts_hp.append(df_hp_rf)

    df_results = pl.DataFrame(
        {
            "Primary": test_primaries,
            "Energy": np.floor(np.array(test_energies)*10)/10,
            "Zenith": np.round(test_zeniths, 2),
            "Mean": means,
            "Std": stds,
            "KS prob": ks_probs,
            "Norm bin diff": norm_hist_diffs,
            "Wasserstein": wassersteins,
            "Objective": objectives_all_zeniths
        }
    ).sort("Primary", "Energy", "Zenith", descending = [True, False, False])

    for model_name, df_hp in zip(models, dicts_hp): print(df_hp, "\n\n")

    print(df_results, "\n\n", f"!{mean_objective}", "\n\n\n\n")

    if space["model_stacking"]["stacking"] == True:
        models = ["gbdt", "rf"]
    else:
        models = ["gbdt"] if space["model_stacking"]["model_selection"] == "gbdt" else ["rf"]

    original_stdout = sys.stdout

    if len(trials) == 1: mode = "w"
    else: mode = "a"

    with open(f"{output_root_dir}/{had_name}_{prim_name}_logE{logE_name}_L-{lgbm_objective}_H-{hyperopt_objective}.txt", mode) as file:

        sys.stdout = file 

        print(f"Trial {len(trials)}: !{mean_objective}\n")

        print(f'    elif model_name == "{lgbm_objective}_{hyperopt_objective}":', file = file)
        for model_name, imp_dict in zip(models, updated_feature_importances):
            print("        features.append(pl.DataFrame(", file = file)
            print("            {", file = file)
            for i, feat in enumerate(imp_dict.keys()):
                print(f'                "f{i}": {feat},', file = file)
            print("            }", file = file)
            print("        ))", file = file)

        print()
        print(f'elif model_name == "{lgbm_objective}_{hyperopt_objective}":')
        for model_name, model_params in zip(models, [gbdt_params, rf_params] if space["model_stacking"]["stacking"] == True else [gbdt_params if models[0] == "gbdt" else rf_params]):

            if model_name == "gbdt":
                print(f"\n    gbdt_hyperparameter_space = {model_params}")
            elif model_name == "rf":
                print(f"\n    rf_hyperparameter_space = {model_params}")

        print(f"\n    sampling_space = { {hp: space[hp] for hp in sampling_hp} }\n")

        if "gbdt" in models:
            print("    gbdt = LGBM.LGBMRegressor(**gbdt_hyperparameter_space)")
        if "rf" in models:
            print("    rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)")

        print(f"\n{df_results}")

        losses = [t["result"]["loss"] for t in trials.trials if t["result"]["status"] == STATUS_OK]
        if len(losses) > 0:
            best_loss = np.min(losses)
        else:
            best_loss = mean_objective

        print(f"Best objective: {np.round(best_loss, 4)}")

        print("\n\n\n")

        sys.stdout = original_stdout

    return {"loss": mean_objective, "status": STATUS_OK}

best_hyperparams = fmin(
    fn = Objective,
    space = space,
    algo = tpe.suggest,
    max_evals = 1000,
    trials = trials)

print("\n\nThe best hyperparameters are:\n")
print(best_hyperparams)