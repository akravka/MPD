import sys
sys.path.append("../Include")

from Functions import *
from Feature_Engineering import *
from Under_Over_Sampling import *
from Plots import *

import lightgbm as LGBM
from hyperopt import hp, pyll, Trials, fmin, tpe, STATUS_OK

from scipy.stats import ks_2samp, wasserstein_distance

#############################################################

pl.Config.set_tbl_hide_column_data_types(True)
pl.Config.set_tbl_hide_dataframe_shape(True)
pl.Config.set_tbl_rows(60)
pl.Config(fmt_str_lengths = 70)  

#############################################################

print("\n\n\nFeature Tuning:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

sim_files_dir = "/data/user/akravka/MPD/Data/CORSIKA_Sim/MPD_ROOT"
output_dir = "/home/akravka/MPD_Reconstruction/Results/CORSIKA"

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

hadronic_interactions_model = {"Train": "QGSJET", "Validation": "QGSJET", "Test": "QGSJET"}
primary_particle = {"Train": "proton", "Validation": "proton", "Test": "proton"}
logE = {"Train": "7.0", "Validation": "7.0", "Test": "7.0"}

radial_distance_cut = {"Train": 0, "Validation": 0, "Test": 0}
arrival_time_cut = {"Train": 0, "Validation": 0, "Test": 0}  
ground_energy_cut = {"Train": 0, "Validation": 0, "Test": 0}

id_first_file = {"Train": "700000", "Validation": "700100", "Test": "700150"}
no_files = {"Train": 100, "Validation": 50, "Test": 50}

vars_to_load = [
    "r_f_SP", 
    "ct_rec", 
    "csi_f", 
    "Delta_f",
    "Ef", 
    "zMUADDI", 
    "XMUADDI",
    "wi"
]

# -----------------------------------------------------------
# Defining tuning features
# -----------------------------------------------------------

lgbm_objective_choices = ["mse", "mae", "huber", "fair", "poisson", "quantile", "mape", "gamma", "tweedie"]
lgbm_objective = sys.argv[1] 

if lgbm_objective not in lgbm_objective_choices:

    print(f"LGBM objective error - select one of the following: {lgbm_objective_choices}")
    sys.exit(0)

hyperopt_objective_choices = ["ha", "hm", "ham", "haw", "w", "ksha", "kshm", "ksham", "kshaw"]
hyperopt_objective = sys.argv[2] 

if hyperopt_objective not in hyperopt_objective_choices:

    print(f"HYPEROPT objective error - select one of the following: {hyperopt_objective_choices}")
    sys.exit(1)

objectives = [lgbm_objective, hyperopt_objective]

# -----------------------------------------------------------
# Defining additional variables & regression algorithm
# -----------------------------------------------------------

def Create_Input_Output(dataset):

    zenith_angle = np.radians(dataset.get_column("zenith_angle"))
    polar_angle = dataset.get_column("csi_f")
    radial_distance = dataset.get_column("r_f_SP")
    arrival_time = dataset.get_column("ct_rec")/c

    log_zMUADDI = np.log10(dataset.get_column("zMUADDI"))
    #zMUADDI = dataset.get_column("zMUADDI")

    features = pl.DataFrame(
        {
            "zenith_angle": zenith_angle,
            "polar_angle": polar_angle,
            "radial_distance": radial_distance,
            "arrival_time": arrival_time,
        }
    )
    target = pl.DataFrame(
        {
            "zMUADDI": log_zMUADDI,
            #"zMUADDI": zMUADDI,
        }
    )

    return features, target
    
initial_parameters = [sim_files_dir, hadronic_interactions_model, primary_particle, logE, id_first_file, no_files, vars_to_load, radial_distance_cut, arrival_time_cut, ground_energy_cut]

train_dataset, val_dataset, test_dataset = Create_Datasets(initial_parameters, train = True, validation = True, test = True)

val_input, val_output = Create_Input_Output(val_dataset)
test_input, _ = Create_Input_Output(test_dataset)

# -----------------------------------------------------------
# Defining tuning phase space
# -----------------------------------------------------------

hyperparameter_space = {
    "learning_rate": hp.uniform("learning_rate", 0.001, 1),
    "num_leaves": pyll.scope.int(hp.quniform("num_leaves", 2, 2000, 1)),
    "max_depth": pyll.scope.int(hp.quniform("max_depth", 1, 20, 1)),
    "min_child_weight": pyll.scope.int(hp.quniform("min_child_weight", 0, 10000, 1)),
    "lambda": hp.uniform("lambda", 0, 100),
    "alpha": hp.uniform("alpha", 0, 100),
    "colsample_bytree": hp.uniform("colsample_bytree", 0, 1),
    "subsample": hp.uniform("subsample", 0, 1)
}

base_features =  {
    "angle": ["zenith_angle", "polar_angle"],
    "non_angle": ["radial_distance", "arrival_time"]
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

def Objective(space, objectives = objectives, train_dataset = train_dataset, val_input = val_input, test_input = test_input, trials = trials):

    print(f"\n\n\nTrial {len(trials)}\n")

    lgbm_objective, hyperopt_objective = objectives

    sampled_train_dataset = Sample_Dataset_Chunks(train_dataset.select(pl.exclude("model", "primary")), 3, space["sampling"], space["cutoff"], space["bin_size"])

    train_input, train_output = Create_Input_Output(sampled_train_dataset)

    for i in range(10):

        for f_type, f_list in base_features.items():

            train_input, val_input, test_input = Create_Feature_for_Train_Val_Test_Datasets([train_input, val_input, test_input], f_list, [space[f"{f_list[0]}_transformation{i}"], space[f"{f_list[1]}_transformation{i}"]], [space[f"{f_list[0]}_negate{i}"], space[f"{f_list[1]}_negate{i}"]], [space[f"{f_list[0]}_invert{i}"], space[f"{f_list[1]}_invert{i}"]], space[f"{f_type}_operation{i}"])

        train_input, val_input, test_input = Create_Feature_for_Train_Val_Test_Datasets([train_input, val_input, test_input], [space[f"angle_feature{i}"], space[f"non_angle_feature{i}"]], [space[f"angle_transformation{i}"], space[f"non_angle_transformation{i}"]], [space[f"angle_negate{i}"], space[f"non_angle_negate{i}"]], [space[f"angle_invert{i}"], space[f"non_angle_invert{i}"]], space[f"combined_operation{i}"])

    print("\nInitial Training...", end = " ")

    lgbm_split = LGBM.LGBMRegressor(boosting_type = "gbdt", data_sample_strategy = "goss", objective = lgbm_objective, learning_rate = space["learning_rate"], n_estimators = 25000, max_depth = space["max_depth"], num_leaves = space["num_leaves"], max_bin = 20480, min_child_weight = space["min_child_weight"], reg_lambda = space["lambda"], reg_alpha = space["alpha"], colsample_bytree = space["colsample_bytree"], subsample = space["subsample"], verbose = -1, importance_type = "split", seed = 69)

    lgbm_split.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = "mse", callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

    lgbm_gain = LGBM.LGBMRegressor(boosting_type = "gbdt", data_sample_strategy = "goss", objective = lgbm_objective, learning_rate = space["learning_rate"], n_estimators = 25000, max_depth = space["max_depth"], num_leaves = space["num_leaves"], max_bin = 20480, min_child_weight = space["min_child_weight"], reg_lambda = space["lambda"], reg_alpha = space["alpha"], colsample_bytree = space["colsample_bytree"], subsample = space["subsample"], verbose = -1, importance_type = "gain", seed = 69)

    lgbm_gain.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = "mse", callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

    print("Done")


    if not any(lgbm_split.feature_importances_) or not any(lgbm_gain.feature_importances_):

        mean_objective = 1000

        print(mean_objective, "\n\n\n\n")

    else:    

        feature_importances = dict(zip(train_input.columns, np.mean([np.array(lgbm_split.feature_importances_)/np.sum(np.array(lgbm_split.feature_importances_))*100, np.array(lgbm_gain.feature_importances_)/np.sum(np.array(lgbm_gain.feature_importances_))*100], axis = 0)))

        updated_feature_importances = {k: v for k, v in feature_importances.items() if v >= 5}

        if len(feature_importances) != len(updated_feature_importances):

            print("Updated Training...", end = " ")
        
            train_input = train_input.select(list(updated_feature_importances.keys()))
            val_input = val_input.select(list(updated_feature_importances.keys()))
            test_input = test_input.select(list(updated_feature_importances.keys()))

            lgbm = LGBM.LGBMRegressor(boosting_type = "gbdt", data_sample_strategy = "goss", objective = lgbm_objective, learning_rate = space["learning_rate"], n_estimators = 25000, max_depth = space["max_depth"], num_leaves = space["num_leaves"], max_bin = 20480, min_child_weight = space["min_child_weight"], reg_lambda = space["lambda"], reg_alpha = space["alpha"], colsample_bytree = space["colsample_bytree"], subsample = space["subsample"], verbose = -1, seed = 69)

            lgbm.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel())], eval_metric = "mse", callbacks = [LGBM.early_stopping(stopping_rounds = 10, verbose = False)])

            print("Done\n")

        norm_hist_diffs = []
        norm_hist_diffs_mid = []
        ks_probs = []
        means = []
        stds = []
        objectives_all_zeniths = []
        wassersteins = []

        for zenith in test_dataset.get_column("zenith_angle").unique().to_numpy():

            test_input_one_zenith = pl.concat([test_input, test_dataset.select(pl.col("zenith_angle")).rename({"zenith_angle": "zenith_aux"})], how = "horizontal")

            test_input_one_zenith = test_input_one_zenith.filter(pl.col("zenith_aux") == zenith).select(pl.exclude("zenith_aux"))

            #z_pred_one_zenith = 10**(np.array(lgbm.predict(test_input_one_zenith.to_numpy())))
            z_pred_one_zenith = np.array(lgbm.predict(test_input_one_zenith.to_numpy()))
            X_pred_one_zenith = np.array([z_to_X(z, np.cos(np.radians(zenith)), "January") for z in z_pred_one_zenith])
            X_MC_one_zenith = test_dataset.filter(pl.col("zenith_angle") == zenith).get_column("XMUADDI").to_numpy()

            X_pred_one_zenith_hist = np.histogram(X_pred_one_zenith, np.arange(0, 3000, 20, dtype = np.int64))[0]
            X_MC_one_zenith_hist = np.histogram(X_MC_one_zenith, np.arange(0, 3000, 20, dtype = np.int64))[0]


            hist_diff = np.sum(np.absolute(X_pred_one_zenith_hist - X_MC_one_zenith_hist))
            norm_hist_diff = np.round(hist_diff/np.sum(X_MC_one_zenith_hist), 4)

            max_MC = np.argmax(X_MC_one_zenith_hist)
            X_pred_one_zenith_hist_mid = X_pred_one_zenith_hist[max_MC - 10:max_MC + 11]
            X_MC_one_zenith_hist_mid = X_MC_one_zenith_hist[max_MC - 10:max_MC + 11]

            hist_diff_mid = np.sum(np.absolute(X_pred_one_zenith_hist_mid - X_MC_one_zenith_hist_mid))
            norm_hist_diff_mid = np.round(hist_diff_mid/np.sum(X_MC_one_zenith_hist_mid), 4)

            ks_test = ks_2samp(X_pred_one_zenith, X_MC_one_zenith)
            ks_prob = ks_test[1]

            wass = wasserstein_distance(X_pred_one_zenith, X_MC_one_zenith)

            max_MC_val = max_MC*20 + 10
            wasserstein = wasserstein_distance(X_pred_one_zenith[(X_MC_one_zenith > (max_MC_val - 150)) & (X_MC_one_zenith < (max_MC_val + 150))], X_MC_one_zenith[(X_MC_one_zenith > (max_MC_val - 150)) & (X_MC_one_zenith < (max_MC_val + 150))])

            delta = X_pred_one_zenith - X_MC_one_zenith
            mean = int(round(np.mean(delta), 0))
            std = int(round(np.std(delta), 0))

            norm_hist_diffs.append(norm_hist_diff)
            norm_hist_diffs_mid.append(norm_hist_diff_mid)
            ks_probs.append(ks_prob)
            wassersteins.append(wasserstein)
            means.append(mean)
            stds.append(std)

            if hyperopt_objective == "ha": obj = norm_hist_diff
            elif hyperopt_objective == "hm": obj = norm_hist_diff_mid
            elif hyperopt_objective == "ham": obj = norm_hist_diff*norm_hist_diff_mid*10
            elif hyperopt_objective == "haw": obj = norm_hist_diff*wasserstein*0.1
            elif hyperopt_objective == "w": obj = wass
            elif hyperopt_objective == "ksha": 
                if ks_prob == 0.0: obj = 500*norm_hist_diff*0.01
                else: obj = -np.log10(ks_prob)*norm_hist_diff*0.01
            elif hyperopt_objective == "kshm": 
                if ks_prob == 0.0: obj = 500*norm_hist_diff_mid*0.01
                else: obj = -np.log10(ks_prob)*norm_hist_diff_mid*0.01
            elif hyperopt_objective == "ksham":
                if ks_prob == 0.0: obj = 500*norm_hist_diff*norm_hist_diff_mid*0.1
                else: obj = -np.log10(ks_prob)*norm_hist_diff*norm_hist_diff_mid*0.1
            elif hyperopt_objective == "kshaw":
                if ks_prob == 0.0: obj = 500*norm_hist_diff*wasserstein*0.0001
                else: obj = -np.log10(ks_prob)*norm_hist_diff*wasserstein*0.0001

            objectives_all_zeniths.append(obj)

        mean_objective = np.round(np.mean(np.array(objectives_all_zeniths)), 4)


        LGBM_hp = ["learning_rate", "num_leaves", "max_depth", "min_child_weight", "lambda", "alpha", "colsample_bytree", "subsample"]
        sampling_hp = ["sampling", "cutoff", "bin_size"]

        dict_hp = {
            "LGBM parameters": [f"{hp}: {space[hp]}" for hp in LGBM_hp],
            "New features + Importances": [f"{feature}: {np.round(importance, 2)}%".replace("np.", "") for feature, importance in updated_feature_importances.items()],
            "Sampling": [f"{hp}: {space[hp]}" for hp in sampling_hp]
        }

        df_hp = pl.concat(
            items=[pl.DataFrame({_name: _values}) for _name, _values in dict_hp.items()],
            how="horizontal",
        ).with_columns([pl.col('New features + Importances').fill_null(" "), pl.col('Sampling').fill_null(" ")])


        df_res = pl.DataFrame(
            {
                "Zenith": test_dataset.get_column("zenith_angle").unique().to_numpy(),
                "Mean": means,
                "Std": stds,
                "KS prob": ks_probs,
                "Norm bin diffs all": norm_hist_diffs,
                "Norm bin diffs mid": norm_hist_diffs_mid,
                "Wassersteins": wassersteins,
                "Objectives": objectives_all_zeniths
            }
        )

        print(df_hp, "\n\n", df_res, "\n\n", f"!{mean_objective}", "\n\n\n\n")

    original_stdout = sys.stdout

    if len(trials) == 1: mode = "w"
    else: mode = "a"

    with open(f"{output_dir}/{hadronic_interactions_model['Test']}_{primary_particle['Test']}_logE{logE['Test']}_L-{lgbm_objective}_H-{hyperopt_objective}.txt", mode) as file:

        sys.stdout = file 

        print(f"Trial {len(trials)}: {mean_objective}\n")

        print("        {")
        for i, f in enumerate(updated_feature_importances):
            print(f'            "f{i}": {f},')
        print("        }\n")

        print(f"hyperparameter_space = { {hp: space[hp] for hp in LGBM_hp} }")
        print(f"sampling_space = { {hp: space[hp] for hp in sampling_hp} }")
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