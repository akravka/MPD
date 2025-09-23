import sys
sys.path.append("../Include")

from Functions import *
from Under_Over_Sampling import *
from Plots import *

import lightgbm as LGBM

from scipy.stats import ks_2samp

#############################################################

pl.Config.set_tbl_hide_column_data_types(True)
pl.Config.set_tbl_hide_dataframe_shape(True)
pl.Config.set_tbl_rows(110)
pl.Config(fmt_str_lengths = 70)  

mpl.rcParams['figure.dpi'] = 300

#############################################################

print("\n\n\nModel Train/Test:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

model_name = "v2"

option = sys.argv[1]

sim_files_dir = "/data/user/akravka/MPD/CORSIKA/Data/MPD_ROOT"
model_dir = "/data/user/akravka/MPD/CORSIKA/Models"
output_root_dir = "/data/user/akravka/MPD/CORSIKA/Plots"

# primaries = ["proton", "Fe"]
# energies = ["7.0", "7.1"]
primaries = ["proton", "Fe"]
energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

hadronic_interactions_model = {"Train": "SIBYLL", "Validation": "SIBYLL", "Test": "SIBYLL"}
primary_particle = {"Train": primaries, "Validation": primaries, "Test": primaries}
logE = {"Train": energies, "Validation": energies, "Test": energies}

radial_distance_cut = {"Train": 200, "Validation": 200, "Test": 200}
arrival_time_cut = {"Train": 0, "Validation": 0, "Test": 0}  
ground_energy_cut = {"Train": 0, "Validation": 0, "Test": 0}

id_first_file = {"Train": "0000", "Validation": "0075", "Test": "0100"}
no_files = {"Train": 20, "Validation": 20, "Test": 20}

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

had_name = "+".join(hadronic_interactions_model["Train"]) if isinstance(hadronic_interactions_model["Train"], list) else hadronic_interactions_model["Train"]
prim_name = "+".join(primary_particle["Train"]) if isinstance(primary_particle["Train"], list) else primary_particle["Train"]
logE_name = "-".join([logE["Train"][0], logE["Train"][-1]]) if isinstance(logE["Train"], list) else logE["Train"]

save_model_path = f'{model_dir}/Model={model_name}_{had_name}_{prim_name}_logE{logE_name}_r{radial_distance_cut["Train"]}_t{arrival_time_cut["Train"]}_Ef{ground_energy_cut["Train"]}.txt'
load_model_path = f'{model_dir}/Model={model_name}_{had_name}_{prim_name}_logE{logE_name}_r{radial_distance_cut["Train"]}_t{arrival_time_cut["Train"]}_Ef{ground_energy_cut["Train"]}.txt'

# -----------------------------------------------------------
# Defining additional variables & regression algorithm
# -----------------------------------------------------------

def Create_Input_Output(dataset):

    zenith_angle = np.radians(dataset.get_column("zenith"))
    polar_angle = dataset.get_column("csi_f")
    radial_distance = dataset.get_column("r_f_SP")
    arrival_time = dataset.get_column("ct_rec")/c

    log_zMUADDI = np.log10(dataset.get_column("zMUADDI"))

    if model_name == "v1":
        features = pl.DataFrame(
            {
                "f0": 1/np.cos(zenith_angle),
                "f1": np.cos(polar_angle),
                "f2": radial_distance,
                "f3": arrival_time,            
                "f4": arrival_time/radial_distance,
                "f5": np.log10(radial_distance),
                "f6": np.log10(radial_distance)/np.log10(arrival_time)
            }
        )
    elif model_name == "v2":
        features = pl.DataFrame(
            {
                "f0": np.log10(radial_distance)/np.log10(arrival_time),
                "f1": (1/radial_distance)*(-np.sqrt(arrival_time)),
                "f2": (-np.cos(polar_angle)),
                "f3": (-(1/np.cos(zenith_angle)))*radial_distance,
            }
        )
    target = pl.DataFrame(
        {
            "zMUADDI": log_zMUADDI,
        }
    )

    return features, target
    
initial_parameters = [sim_files_dir, hadronic_interactions_model, primary_particle, logE, id_first_file, no_files, vars_to_load, radial_distance_cut, arrival_time_cut, ground_energy_cut]

# -----------------------------------------------------------
# Defining hyperparameter space
# -----------------------------------------------------------

hyperparameter_space = {'learning_rate': 0.6763175496046162, 'num_leaves': 365, 'max_depth': 17, 'min_child_weight': 2773, 'lambda': 34.430333600915816, 'alpha': 66.29566123428816, 'colsample_bytree': 0.44196794762498465, 'subsample': 0.09044264506602878}
sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 160}

lgbm = LGBM.LGBMRegressor(boosting_type = "gbdt", data_sample_strategy = "goss", objective = "mse", learning_rate = hyperparameter_space["learning_rate"], n_estimators = 25000, max_depth = hyperparameter_space["max_depth"], num_leaves = hyperparameter_space["num_leaves"], max_bin = 20480, min_child_weight = hyperparameter_space["min_child_weight"], reg_lambda = hyperparameter_space["lambda"], reg_alpha = hyperparameter_space["alpha"], colsample_bytree = hyperparameter_space["colsample_bytree"], subsample = hyperparameter_space["subsample"], verbose = -1, seed = 69)


if option == "train" or option == "train+test":

    train_dataset, val_dataset = Create_DataFrames(initial_parameters, train = True, validation = True, test = False)
    if option == "train+test": 
        test_dataset = Create_DataFrames(initial_parameters, train = False, validation = False, test = True)

    full_dataset = pl.concat([train_dataset, val_dataset, test_dataset])

    plot_dataset = full_dataset.select(["primary", "logE", "zenith", "XMUADDI"])

    XMUADDI_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("XMUADDI").to_numpy()
    XMUADDI_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("XMUADDI").to_numpy()

    bins = np.arange(0, 3000, 50, dtype = np.int32)

    plot_agg_dataset = plot_dataset.group_by(["primary", "logE", "zenith"]).all().with_columns(
        XMUADDI_mean = pl.col("XMUADDI").list.mean(),
        XMUADDI_max = pl.col("XMUADDI").map_elements(lambda vals: bins[np.histogram(vals, bins)[0].argmax()],return_dtype = pl.Float32)
    )

    plot_agg_dataset_proton = plot_agg_dataset.filter(pl.col("primary") == "proton")
    plot_agg_dataset_Fe = plot_agg_dataset.filter(pl.col("primary") == "Fe")

    logE_event_proton = plot_agg_dataset_proton.get_column("logE").to_numpy()
    zenith_event_proton = plot_agg_dataset_proton.get_column("zenith").to_numpy()
    XMUADDI_mean_proton = plot_agg_dataset_proton.get_column("XMUADDI_mean").to_numpy()
    XMUADDI_max_proton = plot_agg_dataset_proton.get_column("XMUADDI_max").to_numpy()

    logE_event_Fe = plot_agg_dataset_Fe.get_column("logE").to_numpy()
    zenith_event_Fe = plot_agg_dataset_Fe.get_column("zenith").to_numpy()
    XMUADDI_mean_Fe = plot_agg_dataset_Fe.get_column("XMUADDI_mean").to_numpy()
    XMUADDI_max_Fe = plot_agg_dataset_Fe.get_column("XMUADDI_max").to_numpy()


    Hist_1D_Superimposed([XMUADDI_proton, XMUADDI_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$X$ [g/cm$^{2}$]", "X", xlim = [0, 2000], no_bins = 100)

    Profile_1D_Superimposed([logE_event_proton, logE_event_Fe], [XMUADDI_mean_proton, XMUADDI_mean_Fe], ["proton", "Fe"], ["blue", "orange"], r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", "X_mean_E", xlim = [7.0, 8.0], no_bins = 10)
    Profile_1D_Superimposed([zenith_event_proton, zenith_event_Fe], [XMUADDI_mean_proton, XMUADDI_mean_Fe], ["proton", "Fe"], ["blue", "orange"], r"$\theta$ [$^{\circ}$]", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_mean_theta", xlim = [0, 66], no_bins = 33)
    Profile_2D(zenith_event_proton, logE_event_proton, XMUADDI_mean_proton, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_mean_theta_E_proton", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)
    Profile_2D(zenith_event_Fe, logE_event_Fe, XMUADDI_mean_Fe, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_mean_theta_E_Fe", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)

    Profile_1D_Superimposed([logE_event_proton, logE_event_Fe], [XMUADDI_max_proton, XMUADDI_max_Fe], ["proton", "Fe"], ["blue", "orange"], r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_max_E", xlim = [7.0, 8.0], no_bins = 10)
    Profile_1D_Superimposed([zenith_event_proton, zenith_event_Fe], [XMUADDI_max_proton, XMUADDI_max_Fe], ["proton", "Fe"], ["blue", "orange"], r"$\theta$ [$^{\circ}$]", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_max_theta", xlim = [0, 66], no_bins = 33)
    Profile_2D(zenith_event_proton, logE_event_proton, XMUADDI_max_proton, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_max_theta_E_proton", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)
    Profile_2D(zenith_event_Fe, logE_event_Fe, XMUADDI_max_Fe, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", rf"X_max_theta_E_Fe", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)

#     sampled_train_dataset = Sample_Dataset_Chunks(train_dataset.select(pl.exclude("model", "primary")), 5, sampling_space["sampling"], sampling_space["cutoff"], sampling_space["bin_size"])

#     train_input, train_output = Create_Input_Output(sampled_train_dataset)
#     val_input, val_output = Create_Input_Output(val_dataset)

#     lgbm.fit(train_input.to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input.to_pandas(), val_output.to_numpy().ravel()), (train_input.to_pandas(), train_output.to_numpy().ravel())], eval_metric = "mse", callbacks = [LGBM.early_stopping(first_metric_only = True, stopping_rounds = 10, verbose = True), LGBM.log_evaluation()])

#     print(lgbm.feature_importances_)

#     lgbm.booster_.save_model(save_model_path)

# elif option == "test":

#     test_dataset = Create_DataFrames(initial_parameters, train = False, validation = False, test = True)

#     lgbm = LGBM.Booster(model_file = load_model_path)

# else:
#     print("Try again :)")
#     sys.exit(0)


# if option == "test" or option == "train+test":

#     test_primaries = []
#     test_energies = []
#     test_zeniths = []
#     norm_hist_diffs = []
#     norm_hist_diffs_mid = []
#     ks_probs = []
#     means = []
#     stds = []

#     output_dir_name = f'{had_name}_{prim_name}_logE{logE_name}_r{radial_distance_cut["Train"]}_t{arrival_time_cut["Train"]}_Ef{ground_energy_cut["Train"]}_Model={model_name}'
#     output_dir = f"{output_root_dir}/{output_dir_name}"
#     makedirs(output_dir, exist_ok = True)
            
#     for test_primary, test_energy, test_zenith in test_dataset.select(["primary", "logE", "zenith"]).unique().iter_rows():
        
#         test_dataset_one_zenith = test_dataset.filter((pl.col("primary") == test_primary) & (pl.col("logE") == test_energy) & (pl.col("zenith") == test_zenith))

#         test_input_one_zenith, _ = Create_Input_Output(test_dataset_one_zenith)

#         z_pred_one_zenith = np.array(lgbm.predict(test_input_one_zenith.to_pandas()))
#         z_pred_one_zenith = (10**z_pred_one_zenith)

#         X_pred_one_zenith = np.array([z_to_X(z, np.cos(np.radians(test_zenith))) for z in z_pred_one_zenith])
#         X_MC_one_zenith = test_dataset_one_zenith.get_column("XMUADDI").to_numpy()

#         X_pred_one_zenith_hist = np.histogram(X_pred_one_zenith, np.arange(0, 3000, 20, dtype = np.int64))[0]
#         X_MC_one_zenith_hist = np.histogram(X_MC_one_zenith, np.arange(0, 3000, 20, dtype = np.int64))[0]

#         hist_diff = np.sum(np.absolute(X_pred_one_zenith_hist - X_MC_one_zenith_hist))
#         norm_hist_diff = np.round(hist_diff/np.sum(X_MC_one_zenith_hist), 4)

#         max_MC = np.argmax(X_MC_one_zenith_hist)
#         X_pred_one_zenith_hist_mid = X_pred_one_zenith_hist[max_MC - 10:max_MC + 11]
#         X_MC_one_zenith_hist_mid = X_MC_one_zenith_hist[max_MC - 10:max_MC + 11]

#         hist_diff_mid = np.sum(np.absolute(X_pred_one_zenith_hist_mid - X_MC_one_zenith_hist_mid))
#         norm_hist_diff_mid = np.round(hist_diff_mid/np.sum(X_MC_one_zenith_hist_mid), 4)

#         ks_test = ks_2samp(X_pred_one_zenith, X_MC_one_zenith)
#         ks_prob = ks_test[1]

#         delta = X_pred_one_zenith - X_MC_one_zenith
#         mean = int(round(np.mean(delta), 0))
#         std = int(round(np.std(delta), 0))

#         test_primaries.append(test_primary)
#         test_energies.append(test_energy)
#         test_zeniths.append(test_zenith)
#         norm_hist_diffs.append(norm_hist_diff)
#         norm_hist_diffs_mid.append(norm_hist_diff_mid)
#         ks_probs.append(ks_prob)
#         means.append(mean)
#         stds.append(std)

#         weights = test_dataset_one_zenith.get_column("wi").to_numpy()

#         file_dir = f"{output_dir}/{test_primary}/{np.floor(test_energy*10)/10}/{np.round(test_zenith, 2)}"
#         makedirs(file_dir, exist_ok = True)

#         Hist_1D_Superimposed([X_pred_one_zenith, X_MC_one_zenith], ["$X_{ML}$", "$X_{True}$"], ["blue", "orange"], ["-", "-"], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_superimposed", xlim = [0, 2000], no_bins = 100, title = rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$", weights = [weights, weights], text_box = r"$\langle X_{ML}\rangle = $"+f"{np.round(np.mean(X_pred_one_zenith), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML}} = $"+f"{np.round(np.std(X_pred_one_zenith), 2)} [g/cm$^2$]\n" + r"$\langle X_{True}\rangle = $"+f"{np.round(np.mean(X_MC_one_zenith), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True}} = $"+f"{np.round(np.std(X_MC_one_zenith), 2)} [g/cm$^2$]")
#         Hist_1D(delta, r"$\Delta X$", "red", "$\Delta X$ [g/cm$^{2}$]", f"{file_dir}/Delta_X", xlim = [-1000, 1000], no_bins = 100, title = rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$", weights = weights, text_box = r"$\langle \Delta X\rangle = $"+f"{np.round(np.mean(delta), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X} = $"+f"{np.round(np.std(delta), 2)} [g/cm$^2$]")

#         X_pred_one_zenith_cut = []
#         X_MC_one_zenith_cut = []
#         delta_cut = []
#         weights_cut = []

#         r = test_dataset_one_zenith.get_column("r_f_SP").to_numpy()
#         r_cuts = [200, 400, 600]
#         for r_c in r_cuts:

#             X_pred_one_zenith_cut.append(X_pred_one_zenith[r > r_c])
#             X_MC_one_zenith_cut.append(X_MC_one_zenith[r > r_c])
#             delta_cut.append(delta[r > r_c])
#             weights_cut.append(weights[r > r_c])

#         Hist_1D_Superimposed([X_pred_one_zenith_cut[0], X_MC_one_zenith_cut[0], X_pred_one_zenith_cut[1], X_MC_one_zenith_cut[1], X_pred_one_zenith_cut[2], X_MC_one_zenith_cut[2]], ["$X_{ML, r>200}$", "$X_{True, r>200}$", "$X_{ML, r>400}$", "$X_{True, r>400}$", "$X_{ML, r>600}$", "$X_{True, r>600}$"], ["red", "red", "orange", "orange", "blue", "blue"], ["-", "-.", "-", "-.", "-", "-."], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_rcuts", xlim = [0, 2000], no_bins = 100, title = rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$", weights = [weights_cut[0], weights_cut[0], weights_cut[1], weights_cut[1], weights_cut[2], weights_cut[2]], fill = False, text_box = r"$\langle X_{ML, r>200}\rangle = $"+f"{np.round(np.mean(X_pred_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, r>200}} = $"+f"{np.round(np.std(X_pred_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, r>200}\rangle = $"+f"{np.round(np.mean( X_MC_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, r>200}} = $"+f"{np.round(np.std( X_MC_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, r>400}\rangle} = $"+f"{np.round(np.mean(X_pred_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, r>400}} = $"+f"{np.round(np.std(X_pred_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, r>400}\rangle} = $"+f"{np.round(np.mean( X_MC_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, r>400}} = $"+f"{np.round(np.std( X_MC_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, r>600}\rangle} = $"+f"{np.round(np.mean(X_pred_one_zenith_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, r>600}} = $"+f"{np.round(np.std(X_pred_one_zenith_cut[2]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, r>600}\rangle} = $"+f"{np.round(np.mean( X_MC_one_zenith_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, r>600}} = $"+f"{np.round(np.std( X_MC_one_zenith_cut[2]), 2)} [g/cm$^2$]")

#         Hist_1D_Superimposed([delta_cut[0], delta_cut[1], delta_cut[2]], [r"$\Delta X_{r>200}$", r"$\Delta X_{r>400}$", r"$\Delta X_{r>600}$"], ["red", "orange", "blue"], ["-", "-", "-"], "$\Delta X$ [g/cm$^{2}$]", f"{file_dir}/Delta_X_rcuts", xlim = [-1000, 1000], no_bins = 100, title = rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$", weights = [weights_cut[0], weights_cut[1], weights_cut[2]], fill = False, text_box = r"$\langle \Delta X_{r>200}\rangle} = $"+f"{np.round(np.mean(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{r>200}} = $"+f"{np.round(np.std(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{r>400}\rangle} = $"+f"{np.round(np.mean(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{r>400}} = $"+f"{np.round(np.std(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{r>600}\rangle} = $"+f"{np.round(np.mean(delta_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{r>600}} = $"+f"{np.round(np.std(delta_cut[2]), 2)} [g/cm$^2$]")

#         X_pred_one_zenith_cut = []
#         X_MC_one_zenith_cut = []
#         delta_cut = []
#         weights_cut = []

#         t_rec = test_dataset_one_zenith.get_column("ct_rec").to_numpy()/c
#         t_rec_cuts = [0, 50, 100]
#         for t_rec_c in t_rec_cuts:

#             X_pred_one_zenith_cut.append(X_pred_one_zenith[t_rec > t_rec_c])
#             X_MC_one_zenith_cut.append(X_MC_one_zenith[t_rec > t_rec_c])
#             delta_cut.append(delta[t_rec > t_rec_c])
#             weights_cut.append(weights[t_rec > t_rec_c])

#         Hist_1D_Superimposed([X_pred_one_zenith_cut[0], X_MC_one_zenith_cut[0], X_pred_one_zenith_cut[1], X_MC_one_zenith_cut[1], X_pred_one_zenith_cut[2], X_MC_one_zenith_cut[2]], ["$X_{ML, t>0}$", "$X_{True, t>0}$", "$X_{ML, t>50}$", "$X_{True, t>50}$", "$X_{ML, t>100}$", "$X_{True, t>100}$"], ["red", "red", "orange", "orange", "blue", "blue"], ["-", "-.", "-", "-.", "-", "-."], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_tcuts>", xlim = [0, 2000], no_bins = 100, title = rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$", weights = [weights_cut[0], weights_cut[0], weights_cut[1], weights_cut[1], weights_cut[2], weights_cut[2]], fill = False, text_box = r"$\langle X_{ML, t>0}\rangle = $"+f"{np.round(np.mean(X_pred_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, t>0}} = $"+f"{np.round(np.std(X_pred_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, t>0}\rangle = $"+f"{np.round(np.mean( X_MC_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, t>0}} = $"+f"{np.round(np.std( X_MC_one_zenith_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, t>50}\rangle} = $"+f"{np.round(np.mean(X_pred_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, t>50}} = $"+f"{np.round(np.std(X_pred_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, t>50}\rangle} = $"+f"{np.round(np.mean( X_MC_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, t>50}} = $"+f"{np.round(np.std( X_MC_one_zenith_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, t>100}\rangle} = $"+f"{np.round(np.mean(X_pred_one_zenith_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, t>100}} = $"+f"{np.round(np.std(X_pred_one_zenith_cut[2]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, t>100}\rangle} = $"+f"{np.round(np.mean( X_MC_one_zenith_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, t>100}} = $"+f"{np.round(np.std( X_MC_one_zenith_cut[2]), 2)} [g/cm$^2$]")

#         Hist_1D_Superimposed([delta_cut[0], delta_cut[1], delta_cut[2]], [r"$\Delta X_{t>0}$", r"$\Delta X_{t>50}$", r"$\Delta X_{t>100}$"], ["red", "orange", "blue"], ["-", "-", "-"], "$\Delta X$ [g/cm$^{2}$]", f"{file_dir}/Delta_X_tcuts>", xlim = [-1000, 1000], no_bins = 100, title = rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$", weights = [weights_cut[0], weights_cut[1], weights_cut[2]], fill = False, text_box = r"$\langle \Delta X_{t>0}\rangle} = $"+f"{np.round(np.mean(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{t>0}} = $"+f"{np.round(np.std(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{t>50}\rangle} = $"+f"{np.round(np.mean(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{t>50}} = $"+f"{np.round(np.std(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{t>100}\rangle} = $"+f"{np.round(np.mean(delta_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{t>100}} = $"+f"{np.round(np.std(delta_cut[2]), 2)} [g/cm$^2$]")

#         X_pred_one_zenith_cut = []
#         X_MC_one_zenith_cut = []
#         delta_cut = []
#         weights_cut = []

#         t_rec_cuts = [50, 100, 250, 500, 1000]
#         for t_rec_c in t_rec_cuts:
#             mask = t_rec < t_rec_c
#             X_pred_one_zenith_cut.append(X_pred_one_zenith[mask])
#             X_MC_one_zenith_cut.append(X_MC_one_zenith[mask])
#             delta_cut.append(delta[mask])
#             weights_cut.append(weights[mask])

#         Hist_1D_Superimposed(
#             [X_pred_one_zenith_cut[0], X_MC_one_zenith_cut[0],
#             X_pred_one_zenith_cut[1], X_MC_one_zenith_cut[1],
#             X_pred_one_zenith_cut[2], X_MC_one_zenith_cut[2],
#             X_pred_one_zenith_cut[3], X_MC_one_zenith_cut[3],
#             X_pred_one_zenith_cut[4], X_MC_one_zenith_cut[4]],
#             ["$X_{ML, t<50}$", "$X_{True, t<50}$",
#             "$X_{ML, t<100}$", "$X_{True, t<100}$",
#             "$X_{ML, t<250}$", "$X_{True, t<250}$",
#             "$X_{ML, t<500}$", "$X_{True, t<500}$",
#             "$X_{ML, t<1000}$", "$X_{True, t<1000}$"],
#             ["red", "red", "orange", "orange", "black", "black", "blue", "blue", "magenta", "magenta"],
#             ["-", "-.", "-", "-.", "-", "-.", "-", "-.", "-", "-."],
#             "$X$ [g/cm$^{2}$]",
#             f"{file_dir}/X_tcuts<",
#             xlim=[0, 2000],
#             no_bins=100,
#             title=rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$",
#             weights=[
#                 weights_cut[0], weights_cut[0],
#                 weights_cut[1], weights_cut[1],
#                 weights_cut[2], weights_cut[2],
#                 weights_cut[3], weights_cut[3],
#                 weights_cut[4], weights_cut[4]
#             ],
#             fill=False,
#             text_box = (
#                 r"$\langle X_{ML, t<50}\rangle = $" + f"{np.round(np.mean(X_pred_one_zenith_cut[0]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{ML, t<50}} = $" + f"{np.round(np.std(X_pred_one_zenith_cut[0]), 2)} [g/cm$^2$]\n"
#                 r"$\langle X_{True, t<50}\rangle = $" + f"{np.round(np.mean(X_MC_one_zenith_cut[0]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{True, t<50}} = $" + f"{np.round(np.std(X_MC_one_zenith_cut[0]), 2)} [g/cm$^2$]\n"

#                 r"$\langle X_{ML, t<100}\rangle = $" + f"{np.round(np.mean(X_pred_one_zenith_cut[1]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{ML, t<100}} = $" + f"{np.round(np.std(X_pred_one_zenith_cut[1]), 2)} [g/cm$^2$]\n"
#                 r"$\langle X_{True, t<100}\rangle = $" + f"{np.round(np.mean(X_MC_one_zenith_cut[1]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{True, t<100}} = $" + f"{np.round(np.std(X_MC_one_zenith_cut[1]), 2)} [g/cm$^2$]\n"

#                 r"$\langle X_{ML, t<250}\rangle = $" + f"{np.round(np.mean(X_pred_one_zenith_cut[2]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{ML, t<250}} = $" + f"{np.round(np.std(X_pred_one_zenith_cut[2]), 2)} [g/cm$^2$]\n"
#                 r"$\langle X_{True, t<250}\rangle = $" + f"{np.round(np.mean(X_MC_one_zenith_cut[2]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{True, t<250}} = $" + f"{np.round(np.std(X_MC_one_zenith_cut[2]), 2)} [g/cm$^2$]\n"

#                 r"$\langle X_{ML, t<500}\rangle = $" + f"{np.round(np.mean(X_pred_one_zenith_cut[3]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{ML, t<500}} = $" + f"{np.round(np.std(X_pred_one_zenith_cut[3]), 2)} [g/cm$^2$]\n"
#                 r"$\langle X_{True, t<500}\rangle = $" + f"{np.round(np.mean(X_MC_one_zenith_cut[3]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{True, t<500}} = $" + f"{np.round(np.std(X_MC_one_zenith_cut[3]), 2)} [g/cm$^2$]\n"

#                 r"$\langle X_{ML, t<1000}\rangle = $" + f"{np.round(np.mean(X_pred_one_zenith_cut[4]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{ML, t<1000}} = $" + f"{np.round(np.std(X_pred_one_zenith_cut[4]), 2)} [g/cm$^2$]\n"
#                 r"$\langle X_{True, t<1000}\rangle = $" + f"{np.round(np.mean(X_MC_one_zenith_cut[4]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{X_{True, t<1000}} = $" + f"{np.round(np.std(X_MC_one_zenith_cut[4]), 2)} [g/cm$^2$]"
#             )

#         )

#         Hist_1D_Superimposed(
#             [delta_cut[0], delta_cut[1], delta_cut[2], delta_cut[3], delta_cut[4]],
#             [rf"$\Delta X_{{t<{t}}}$" for t in t_rec_cuts],
#             ["red", "orange", "black", "blue", "magenta"],
#             ["-", "-", "-", "-", "-"],
#             "$\Delta X$ [g/cm$^{2}$]",
#             f"{file_dir}/Delta_X_tcuts<",
#             xlim=[-1000, 1000],
#             no_bins=100,
#             title=rf"{test_primary}, log($E$/GeV) = {np.floor(test_energy*10)/10}, $\theta = {np.round(test_zenith, 2)}^\circ$",
#             weights=weights_cut,
#             fill=False,
#             text_box = (
#                 r"$\langle \Delta X_{t<50}\rangle = $" + f"{np.round(np.mean(delta_cut[0]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{\Delta X_{t<50}} = $" + f"{np.round(np.std(delta_cut[0]), 2)} [g/cm$^2$]\n"

#                 r"$\langle \Delta X_{t<100}\rangle = $" + f"{np.round(np.mean(delta_cut[1]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{\Delta X_{t<100}} = $" + f"{np.round(np.std(delta_cut[1]), 2)} [g/cm$^2$]\n"

#                 r"$\langle \Delta X_{t<250}\rangle = $" + f"{np.round(np.mean(delta_cut[2]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{\Delta X_{t<250}} = $" + f"{np.round(np.std(delta_cut[2]), 2)} [g/cm$^2$]\n"

#                 r"$\langle \Delta X_{t<500}\rangle = $" + f"{np.round(np.mean(delta_cut[3]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{\Delta X_{t<500}} = $" + f"{np.round(np.std(delta_cut[3]), 2)} [g/cm$^2$]\n"

#                 r"$\langle \Delta X_{t<1000}\rangle = $" + f"{np.round(np.mean(delta_cut[4]), 2)} [g/cm$^2$]\n"
#                 r"$\sigma_{\Delta X_{t<1000}} = $" + f"{np.round(np.std(delta_cut[4]), 2)} [g/cm$^2$]"
#             )
#         )


#     weights = test_dataset.get_column("wi").to_numpy()

#     Hist_1D(np.array(means), r"$\langle\Delta X\rangle$", "blue", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/mean_Delta_X", xlim = [-100, 100], no_bins = 100)
#     Hist_1D(np.array(stds), r"$\sigma_{\Delta X}$", "blue", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/sigma_Delta_X", xlim = [0, 500], no_bins = 100)
#     Profile_1D(np.array(test_energies), np.array(means), r"$\langle\Delta X\rangle$", "blue", r"log($E/$GeV)", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/Profile_logE_mean_Delta_X", xlim = [6.95, 7.95], no_bins = 11)
#     Profile_1D(np.array(test_energies), np.array(stds), r"$\sigma_{\Delta X}$", "blue", r"log($E/$GeV)", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/Profile_logE_sigma_Delta_X", xlim = [6.95, 7.95], no_bins = 11)
#     Profile_1D(np.array(test_zeniths), np.array(means), r"$\langle\Delta X\rangle$", "blue", r"$\theta$ [$^{\circ}$]", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/Profile_Theta_mean_Delta_X", xlim = [0, 66], no_bins = 33)
#     Profile_1D(np.array(test_zeniths), np.array(stds), r"$\sigma_{\Delta X}$", "blue", r"$\theta$ [$^{\circ}$]", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/Profile_Theta_sigma_Delta_X", xlim = [0, 66], no_bins = 33)
#     Profile_2D(np.array(test_zeniths), np.array(test_energies), np.array(means), r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/Profile2D_logE_Theta_mean_Delta_X", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)
#     Profile_2D(np.array(test_zeniths), np.array(test_energies), np.array(stds), r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/Profile2D_logE_Theta_sigma_Delta_X", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)
        
#     df_results = pl.DataFrame(
#         {
#             "Primary": test_primaries,
#             "Energy": np.floor(np.array(test_energies)*10)/10,
#             "Zenith": np.round(test_zeniths, 2),
#             "Mean": means,
#             "Std": stds,
#             "KS prob": ks_probs,
#             "Norm bin diffs all": norm_hist_diffs,
#             "Norm bin diffs mid": norm_hist_diffs_mid,
#         }
#     ).sort("Primary", "Energy", "Zenith", descending = [True, False, False])

#     df_agg_results = df_results.group_by(["Primary", "Energy"]).all()

#     for row in df_agg_results.iter_rows(named=True):

#         primary = row["Primary"]
#         energy = row["Energy"]
#         zeniths = row["Zenith"]
#         means = row["Mean"]
#         stds = row["Std"]

#         primary_energy_dir = f"{output_dir}/{primary}/{energy}"
#         makedirs(primary_energy_dir, exist_ok = True)
        
#         Hist_1D(np.array(means), r"$\langle\Delta X\rangle$", "blue", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{primary_energy_dir}/mean_Delta_X", xlim = [-100, 100], no_bins = 100)
#         Hist_1D(np.array(stds), r"$\sigma_{\Delta X}$", "blue", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{primary_energy_dir}/sigma_Delta_X", xlim = [0, 500], no_bins = 100)
#         Profile_1D(np.array(zeniths), np.array(means), r"$\langle\Delta X\rangle$", "blue", r"$\theta$ [$^{\circ}$]", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{primary_energy_dir}/Profile_Theta_mean_Delta_X", xlim = [0, 66], no_bins = 33)
#         Profile_1D(np.array(zeniths), np.array(stds), r"$\sigma_{\Delta X}$", "blue", r"$\theta$ [$^{\circ}$]", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{primary_energy_dir}/Profile_Theta_sigma_Delta_X", xlim = [0, 66], no_bins = 33)

#     print(f"{df_results}\n\n")

#     # original_stdout = sys.stdout

#     # with open(f"{output_dir}/Params_Metrics.txt", "w") as file:

#     #     sys.stdout = file 
#     #     print(f"{df_res}\n\nAvg of normalized bin differences: {np.mean(objectives_all_zeniths)}")
#     #     sys.stdout = original_stdout

# print("Done :)")