import sys
sys.path.append("../Include")

from Functions import *
from Under_Over_Sampling import *
from Plots import *

import lightgbm as LGBM

from scipy.stats import ks_2samp

import h5py

#############################################################

pl.Config.set_tbl_hide_column_data_types(True)
pl.Config.set_tbl_hide_dataframe_shape(True)
pl.Config.set_tbl_rows(110)
pl.Config.set_tbl_cols(50)
pl.Config(fmt_str_lengths = 70)  

mpl.rcParams['figure.dpi'] = 300

#############################################################

print("\n\n\nModel Test on Component Pulses:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

model_name = sys.argv[1]

data_files_dir = "/data/user/kath/L3_withAllSLC/IC86.2018"
model_dir = "/data/user/akravka/MPD/IceTop/Models"
output_root_dir = "/home/akravka/MPD_Reconstruction/Results/IceTopLaputopSeededSelectedSLC"

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

run = "Run00131270"

radial_distance_cut = 200
arrival_time_cut = 0

no_files = 100

load_model_path = f"{model_dir}/Model={model_name}_SIBYLL_proton_logE7.0_r{radial_distance_cut}_t{arrival_time_cut}_Ef1.txt"

# -----------------------------------------------------------
# Defining additional variables & regression algorithm
# -----------------------------------------------------------

def Create_Input_Output(dataset):

    zenith_angle = dataset.get_column("prim_zenith")
    polar_angle = dataset.get_column("csi")
    radial_distance = dataset.get_column("r_sp")
    arrival_time = dataset.get_column("t_rec")

    # features = pl.DataFrame(
    #     {
    #         "f0": np.log10(radial_distance)/np.log10(arrival_time),
    #         "f1": (1/radial_distance)*(-np.sqrt(arrival_time)),
    #         "f2": (-np.cos(polar_angle)),
    #         "f3": (-(1/np.cos(zenith_angle)))*radial_distance,
    #     }
    # )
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

    return features

initial_parameters = [data_files_dir, run, radial_distance_cut, arrival_time_cut]

# -----------------------------------------------------------
# Defining hyperparameter phase space
# -----------------------------------------------------------

hyperparameter_space = {'learning_rate': 0.6763175496046162, 'num_leaves': 365, 'max_depth': 17, 'min_child_weight': 2773, 'lambda': 34.430333600915816, 'alpha': 66.29566123428816, 'colsample_bytree': 0.44196794762498465, 'subsample': 0.09044264506602878}
sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 160}

lgbm = LGBM.LGBMRegressor(boosting_type = "gbdt", data_sample_strategy = "goss", objective = "mse", learning_rate = hyperparameter_space["learning_rate"], n_estimators = 25000, max_depth = hyperparameter_space["max_depth"], num_leaves = hyperparameter_space["num_leaves"], max_bin = 20480, min_child_weight = hyperparameter_space["min_child_weight"], reg_lambda = hyperparameter_space["lambda"], reg_alpha = hyperparameter_space["alpha"], colsample_bytree = hyperparameter_space["colsample_bytree"], subsample = hyperparameter_space["subsample"], verbose = -1, seed = 69)

test_dataset = Create_Test_DataFrame_Data_Pulses(initial_parameters)

event_counts = test_dataset.group_by(["Run", "Event"]).agg(pl.count().alias("count")).filter(pl.col("count") >= 30)
test_dataset = test_dataset.join(event_counts.select(["Run", "Event"]), on = ["Run", "Event"])

print(test_dataset)

lgbm = LGBM.Booster(model_file = load_model_path)

output_dir_name = f"r{radial_distance_cut}_t{arrival_time_cut}_Ef0_Model={model_name}"
output_dir = f"{output_root_dir}/{output_dir_name}"
makedirs(output_dir, exist_ok = True)
        
for zenith in test_dataset.get_column("prim_zenith").unique().to_numpy():

    test_dataset_one_zenith = test_dataset.filter((pl.col("prim_zenith") == zenith))

    test_input_one_zenith = Create_Input_Output(test_dataset_one_zenith)

    z_pred_one_zenith = np.array(lgbm.predict(test_input_one_zenith.to_pandas()))
    z_pred_one_zenith = (10**z_pred_one_zenith)

    X_pred_one_zenith = np.array([z_to_X(z, np.cos(np.radians(zenith))) for z in z_pred_one_zenith])

    X_pred_one_zenith_hist = np.histogram(X_pred_one_zenith, np.arange(0, 3000, 20, dtype = np.int64))[0]

    file_dir = f"{output_dir}/{np.round(np.degrees(zenith), 2)}"
    makedirs(file_dir, exist_ok = True)

    Hist_1D(X_pred_one_zenith, "$X_{ML}$", "red", "$X$ [g/cm$^{2}$]", f"{file_dir}/X", xlim = [0, 2000], no_bins = 40, title = rf"$\theta = {np.round(np.degrees(zenith), 2)}^\circ$")

    X_pred_one_zenith_cut = []

    r = test_dataset_one_zenith.get_column("r_sp").to_numpy()
    r_cuts = [200, 400, 600]
    for r_c in r_cuts:

        X_pred_one_zenith_cut.append(X_pred_one_zenith[r > r_c])

    Hist_1D_Superimposed([X_pred_one_zenith_cut[0], X_pred_one_zenith_cut[1], X_pred_one_zenith_cut[2]], ["$X_{ML, r>200}$", "$X_{ML, r>400}$", "$X_{ML, r>600}$"], ["red", "orange", "blue"], ["-", "-.", ":"], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_rcuts", xlim = [0, 2000], no_bins = 40, title = rf"$\theta = {np.round(np.degrees(zenith), 2)}^\circ$", fill = False)

#Copy_and_Overwrite(output_dir, f"/data/user/akravka/MPD/CORSIKA/Plots/{output_dir_name}")

print("Done :)")