import sys
sys.path.append("../Include")

from Functions import *
from Generate_Parquet import MPD_CORSIKA_ComponentPulses_Parquet
from Under_Over_Sampling import *
from Plots import *

import lightgbm as LGBM
from sklearn.linear_model import Ridge

from scipy.stats import ks_2samp

#############################################################

pl.Config.set_tbl_hide_column_data_types(False)
pl.Config.set_tbl_hide_dataframe_shape(False)
pl.Config.set_tbl_rows(20)
pl.Config.set_tbl_cols(50)
pl.Config(fmt_str_lengths = 70)  

mpl.rcParams['figure.dpi'] = 300

#############################################################

print("\n\n\nModel Train/Test on Component Pulses:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

i3_files_dir = "/data/sim/IceTop/2018/generated/CORSIKA-ice-top"
IceTop_sim_files_dir = "/data/user/akravka/MPD/IceTop/Data"
CORSIKA_sim_files_dir = "/data/user/akravka/MPD/CORSIKA/Data/MPD_ROOT"
model_dir = "/data/user/akravka/MPD/IceTop/Models"
output_root_dir = "/data/user/akravka/MPD/IceTop/Plots/Reconstruction/CP"

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

model_name = "poisson_ha"

option = "test"

# model_name = f"{sys.argv[1]}"

# option = f"{sys.argv[2]}"

hadronic_interactions_models = ["SIBYLL2.3d"]
primary_particles = ["proton", "Fe"]
log_energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

radial_distance_cut = 200
arrival_time_cut = 0
ground_energy_cut = 0

icetop_cuts_option = True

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

fit_model = "GH" # "GH" - Gaisser-Hillas; "USP" - Universal Shower Profile; "SG" - Skewed Gaussian; "P" - Parabola; "SP" - Skewed Parabola

had_name = "+".join(hadronic_interactions_models)
prim_name = "+".join(primary_particles)
logE_name = "-".join([log_energies[0], log_energies[-1]]) if len(log_energies) > 1 else log_energies[0]

save_model_prefix = f"{model_dir}/Model={model_name}_{had_name}_{prim_name}_logE{logE_name}_r{radial_distance_cut}_t{arrival_time_cut}_Ef{ground_energy_cut}"

if icetop_cuts_option: load_model_prefix = f"{model_dir}/Model={model_name}_{had_name}_{prim_name}_logE{logE_name}_r200_t0_Ef0"
else: load_model_prefix = f"{model_dir}/Model={model_name}_{had_name}_{prim_name}_logE{logE_name}_r{radial_distance_cut}_t{arrival_time_cut}_Ef{ground_energy_cut}"

# -----------------------------------------------------------
# Matching CORSIKA muons to I3 muons
# -----------------------------------------------------------

if icetop_cuts_option: df_cuts = pl.read_parquet("/home/akravka/Signal_Analysis/best_cuts_new.parquet")

dataframes = []

for had_model in hadronic_interactions_models:

    for primary in primary_particles:

        for energy in log_energies:        

            print(f"\n{had_model} - {primary} - logE{energy}:\n")

            if primary == "proton": primary_particle_dirname = "p"
            else: primary_particle_dirname = primary

            data_file_path =  f"{IceTop_sim_files_dir}/{primary_particle_dirname}/{energy}/MPD_CORSIKA_ComponentPulses_{had_model}_{primary}_{energy}.parquet"

            if not exists(data_file_path):

                print(f"Data file does not exist - writing to {data_file_path}.")

                try:

                    parquet_file_dir = f"{IceTop_sim_files_dir}/{primary}/{energy}/Detector_IC86_2018_{had_model}_{primary}_{energy}-parquet"

                    if not exists(f"{parquet_file_dir}/IceTopMCTree.parquet"):

                        print(f"Input parquet files do not exist - creating {parquet_file_dir}.")

                        Detector_Sim_Parquet(i3_files_dir, had_model, primary, energy, IceTop_sim_files_dir)

                        print(f"{parquet_file_dir} created.")

                    MPD_CORSIKA_ComponentPulses_Parquet(parquet_file_dir, CORSIKA_sim_files_dir, parquet_output_file_path, had_model, primary, energy, id_first_file, no_files, vars_to_load, radial_distance_cut, arrival_time_cut, ground_energy_cut)

                    print(f"{data_file_path} created.")

                except Exception as error:

                    print(error)

            df_individual = pl.read_parquet(data_file_path)

            df_individual = df_individual.with_columns(
                theta_bin = theta_bin_plot_expr(pl.col("prim_zenith").degrees()),
                theta_bin_centers = ((pl.col("prim_zenith").degrees() // 2) * 2 + 1).cast(pl.UInt8),
                logE_bin = pl.lit(energy)
            )

            if icetop_cuts_option: 

                df_individual_cuts = df_cuts.filter((pl.col("primary") == primary) & (pl.col("energy") == float(energy))).with_columns(
                    theta_bin_signalcuts = theta_bin_expr(pl.col("theta")),
                    charge_cuts_1 = 10**pl.col("log10_charge_cuts_1"),
                    charge_cuts_2 = 10**pl.col("log10_charge_cuts_2"),
                    logE_bin = pl.col("energy").cast(pl.String)
                )
                
                df_individual = df_individual.with_columns(
                    theta_bin_signalcuts = theta_bin_expr(pl.col("prim_zenith").degrees()),
                )

                df_individual = (
                    df_individual.lazy()
                    .join(df_individual_cuts.lazy(), on = ["primary", "logE_bin", "theta_bin_signalcuts"], how = "inner")
                    .filter(
                        pl.col("r_sp") >= pl.col("r_cuts"),
                        pl.col("t_rec") < pl.col("t_cuts"),
                        pl.col("charge_vem") >= pl.col("charge_cuts_1"),
                        pl.col("charge_vem") <  pl.col("charge_cuts_2")
                    )
                    .select(df_individual.columns)
                    .unique()
                    .collect()
                ).drop("theta_bin_signalcuts")

            else:

                df_individual = df_individual.filter((pl.col("r_sp") >= radial_distance_cut) & (pl.col("t_rec") >= arrival_time_cut))

            dataframes.append(df_individual)

full_dataset = pl.concat(dataframes)

# -----------------------------------------------------------
# Defining additional variables & regression algorithm
# -----------------------------------------------------------

def Create_Input_Output(dataset):

    zenith_angle = dataset.get_column("prim_zenith")
    azimuth_angle = dataset.get_column("prim_azimuth")
    polar_angle = dataset.get_column("csi")
    radial_distance = dataset.get_column("r_sp")
    delta = dataset.get_column("delta")
    arrival_time = dataset.get_column("t_rec")
    charge = dataset.get_column("charge_vem")

    zMUADDI = dataset.get_column("zMUADDI")

    features, target = Create_Features_Target(model_name, base_features = [zenith_angle, azimuth_angle, polar_angle, radial_distance, delta, arrival_time, charge], base_target = zMUADDI)

    return features, target

# -----------------------------------------------------------
# Defining hyperparameter phase space
# -----------------------------------------------------------

gbdt, rf, sampling_space = Initiate_LGBM_Models(model_name)

models_used = []
if gbdt: models_used.append("gbdt")
if rf: models_used.append("rf")

# -----------------------------------------------------------
# Train/Test on Component Pulses
# -----------------------------------------------------------

print(model_name)

train_dataset, test_dataset = Train_Test_Split(full_dataset, test_size = 0.2)

if option == "train" or option == "train+test":

    train_dataset, val_dataset = Train_Test_Split(train_dataset, test_size = 0.1)

    sampled_train_dataset = Sample_Dataset_Chunks(train_dataset.select(pl.exclude("model", "primary")), 5, sampling_space["sampling"], sampling_space["cutoff"], sampling_space["bin_size"])

    if len(models_used) == 2:
        sampled_train_dataset, sampled_ridge_train_dataset = Train_Test_Split(sampled_train_dataset, test_size = 0.01)
        ridge_train_input, ridge_train_output = Create_Input_Output(sampled_ridge_train_dataset)

    train_input, train_output = Create_Input_Output(sampled_train_dataset)
    val_input, val_output = Create_Input_Output(val_dataset)

    gbdt_pred = None
    rf_pred = None

    if "gbdt" in models_used:
        gbdt.fit(train_input[0].to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input[0].to_pandas(), val_output.to_numpy().ravel()), (train_input[0].to_pandas(), train_output.to_numpy().ravel())], eval_metric = "mse", callbacks = [LGBM.early_stopping(first_metric_only = True, stopping_rounds = 10, verbose = True), LGBM.log_evaluation()])

    if "rf" in models_used:
        idx = len(models_used) - 1
        rf.fit(train_input[idx].to_pandas(), train_output.to_numpy().ravel(), eval_set = [(val_input[idx].to_pandas(), val_output.to_numpy().ravel()), (train_input[idx].to_pandas(), train_output.to_numpy().ravel())], eval_metric = "mse", callbacks = [LGBM.log_evaluation()])

    if len(models_used) == 2:

        gbdt_ridge_train_pred = gbdt.predict(ridge_train_input[0].to_pandas())
        rf_ridge_train_pred = rf.predict(ridge_train_input[1].to_pandas())

        ridge_train_input_df = pl.DataFrame({
            "gbdt": gbdt_ridge_train_pred,
            "rf": rf_ridge_train_pred
        })
        lgbm = Ridge(alpha = 1.0, solver = "sag", max_iter = 1000)
        lgbm.fit(ridge_train_input_df.to_numpy(), ridge_train_output.to_numpy().ravel())

        gbdt.booster_.save_model(f"{save_model_prefix}_gbdt.txt")
        rf.booster_.save_model(f"{save_model_prefix}_rf.txt")
        joblib.dump(lgbm, f"{save_model_prefix}_ridge.pkl")

    else: lgbm.booster_.save_model(f"{save_model_prefix}.txt")

elif option == "test":

    if len(models_used) == 2:

        gbdt = LGBM.Booster(model_file = f"{load_model_prefix}_gbdt.txt")
        rf = LGBM.Booster(model_file = f"{load_model_prefix}_rf.txt")
        lgbm = joblib.load(f"{load_model_prefix}_ridge.pkl")

    else: lgbm = LGBM.Booster(model_file = f"{load_model_prefix}.txt")

else:
    print("Try again :)")
    sys.exit(0)

if option == "test" or option == "train+test":

    runs = []
    events = []
    test_primaries = []
    test_energies = []
    test_zeniths = []
    cr_spectrum_weights = []

    norm_hist_diffs = []
    ks_probs = []
    means = []
    stds = []

    xmumax_pred_list = []
    xmumax_mc_list   = []
    delta_xmumax_list = []
    chi2r_pred_list = []
    chi2r_mc_list   = []
    delta_chi2r_list = []

    if icetop_cuts_option: output_dir_name = f"{had_name}_{prim_name}_logE{logE_name}_rtEf=IceTopCuts_Model={model_name}_alt"
    else: output_dir_name = f"{had_name}_{prim_name}_logE{logE_name}_r{radial_distance_cut}_t{arrival_time_cut}_Ef{ground_energy_cut}_Model={model_name}_alt"

    output_dir = f"{output_root_dir}/{output_dir_name}"
    print(f"Saving plots to {output_dir}.")
    makedirs(output_dir, exist_ok = True)

    for test_primary, test_energy_bin, test_theta_bin in tqdm(test_dataset.select(["primary", "logE_bin", "theta_bin"]).unique().iter_rows(), total = test_dataset.select(["primary", "logE_bin", "theta_bin"]).unique().height):

        test_dataset_one_event = test_dataset.filter((pl.col("primary") == test_primary) & (pl.col("logE_bin") == test_energy_bin) & (pl.col("theta_bin") == test_theta_bin))

        if len(test_dataset_one_event) <= 40: continue

        test_input_one_event, _ = Create_Input_Output(test_dataset_one_event)

        if len(models_used) == 2:

            gbdt_test_pred = gbdt.predict(test_input_one_event[0].to_pandas())
            rf_test_pred = rf.predict(test_input_one_event[1].to_pandas())

            test_input_one_event_df = pl.DataFrame({
                "gbdt": gbdt_test_pred,
                "rf": rf_test_pred
            })
            z_pred_one_event = lgbm.predict(test_input_one_event_df.to_numpy())

        else: z_pred_one_event = lgbm.predict(test_input_one_event[0].to_pandas())

        z_pred_one_event = z_pred_one_event if ("poisson" in model_name or "mape" in model_name or "gamma" in model_name or "tweedie" in model_name) else 10**z_pred_one_event
        test_zenith = test_dataset_one_event.get_column("prim_zenith").to_numpy()

        X_pred_one_event = np.array([z_to_X(z, np.cos(theta)) for z, theta in zip(z_pred_one_event, test_zenith)])
        X_MC_one_event = test_dataset_one_event.get_column("XMUADDI").to_numpy()

        X_pred_one_event_hist = np.histogram(X_pred_one_event, np.arange(0, 2000, 40, dtype = np.int32))[0]
        X_MC_one_event_hist = np.histogram(X_MC_one_event, np.arange(0, 2000, 40, dtype = np.int32))[0]

        hist_diff = np.sum(np.absolute(X_pred_one_event_hist - X_MC_one_event_hist))
        norm_hist_diff = np.round(hist_diff/np.sum(X_MC_one_event_hist), 4)

        ks_test = ks_2samp(X_pred_one_event, X_MC_one_event)
        ks_prob = ks_test[1]

        delta = X_pred_one_event - X_MC_one_event
        mean = int(round(np.mean(delta), 0))
        std = int(round(np.std(delta), 0))

        zenith_deg = test_dataset_one_event.get_column("theta_bin_centers").item(0)

        test_primaries.append(test_primary)
        test_energies.append(float(test_energy_bin))
        test_zeniths.append(zenith_deg)
        
        evt_w_sum = (
            test_dataset_one_event
            .select(["Run", "Event", "SubEvent", "weights"])
            .unique(subset = ["Run", "Event", "SubEvent"])
            .select(pl.col("weights").sum())
            .item()
        )

        cr_spectrum_weights.append(float(evt_w_sum))

        norm_hist_diffs.append(norm_hist_diff)
        ks_probs.append(ks_prob)
        means.append(mean)
        stds.append(std)

        fit_pred = Fit_Xmumax(X_pred_one_event, model = fit_model, bins = 40, range_ = (0, 2000))
        fit_mc = Fit_Xmumax(X_MC_one_event, model = fit_model, bins = 40, range_ = (0, 2000))

        Xmumax_pred = fit_pred["Xmumax"]
        Xmumax_MC   = fit_mc["Xmumax"]
        Delta_Xmumax_event = Xmumax_pred - Xmumax_MC

        chi2r_pred_event = fit_pred["chi2"]/max(1, fit_pred["ndof"])
        chi2r_mc_event   = fit_mc["chi2"]/max(1, fit_mc["ndof"])
        Delta_chi2r_event = chi2r_pred_event - chi2r_mc_event

        xmumax_pred_list.append(Xmumax_pred)
        xmumax_mc_list.append(Xmumax_MC)
        delta_xmumax_list.append(Delta_Xmumax_event)
        chi2r_pred_list.append(chi2r_pred_event)
        chi2r_mc_list.append(chi2r_mc_event)
        delta_chi2r_list.append(Delta_chi2r_event)

        weights = test_dataset_one_event.get_column("wf").to_numpy()

        file_dir = f"{output_dir}/{test_primary}/{test_energy_bin}/{test_theta_bin}"
        makedirs(file_dir, exist_ok = True)

        Hist_1D_Superimposed([X_pred_one_event, X_MC_one_event], ["$X_{ML}$", "$X_{True}$"], ["blue", "orange"], ["-", "-"], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_superimposed", xlim = [0, 2000], no_bins = 40, title = rf"$\theta = ({test_theta_bin})^\circ$", weights = [weights, weights], text_box = r"$\langle X_{ML}\rangle = $"+f"{np.round(np.mean(X_pred_one_event), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML}} = $"+f"{np.round(np.std(X_pred_one_event), 2)} [g/cm$^2$]\n" + r"$\langle X_{True}\rangle = $"+f"{np.round(np.mean(X_MC_one_event), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True}} = $"+f"{np.round(np.std(X_MC_one_event), 2)} [g/cm$^2$]")
        Hist_1D(delta, r"$\Delta X$", "red", "$\Delta X$ [g/cm$^{2}$]", f"{file_dir}/Delta_X", xlim = [-1000, 1000], no_bins = 40, title = rf"$\theta = ({test_theta_bin})^\circ$", weights = weights, text_box = r"$\langle \Delta X\rangle = $"+f"{np.round(np.mean(delta), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X} = $"+f"{np.round(np.std(delta), 2)} [g/cm$^2$]")

        Hist_1D_Superimposed_WithFits([X_pred_one_event, X_MC_one_event], [r"$X_{ML}$", r"$X_{True}$"], ["blue", "orange"], ["-", "-"], "$X$ [g/cm$^{2}$]", [fit_model, fit_model], [fit_pred, fit_mc], f"{file_dir}/Xfit_superimposed.png", xlim = [0, 2000], no_bins = 40, title = rf"$\theta = ({test_theta_bin})^\circ$", weights = [weights, weights], fill = True)

        X_pred_one_event_cut = []
        X_MC_one_event_cut = []
        delta_cut = []
        weights_cut = []

        r = test_dataset_one_event.get_column("r_sp").to_numpy()
        r_cuts = [200, 400, 600]
        for r_c in r_cuts:

            X_pred_one_event_cut.append(X_pred_one_event[r > r_c])
            X_MC_one_event_cut.append(X_MC_one_event[r > r_c])
            delta_cut.append(delta[r > r_c])
            weights_cut.append(weights[r > r_c])

        Hist_1D_Superimposed([X_pred_one_event_cut[0], X_MC_one_event_cut[0], X_pred_one_event_cut[1], X_MC_one_event_cut[1], X_pred_one_event_cut[2], X_MC_one_event_cut[2]], ["$X_{ML, r>200}$", "$X_{True, r>200}$", "$X_{ML, r>400}$", "$X_{True, r>400}$", "$X_{ML, r>600}$", "$X_{True, r>600}$"], ["red", "red", "orange", "orange", "blue", "blue"], ["-", "-.", "-", "-.", "-", "-."], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_rcuts", xlim = [0, 2000], no_bins = 40, title = rf"$\theta = ({test_theta_bin})^\circ$", weights = [weights_cut[0], weights_cut[0], weights_cut[1], weights_cut[1], weights_cut[2], weights_cut[2]], fill = False, text_box = r"$\langle X_{ML, r>200}\rangle = $"+f"{np.round(np.mean(X_pred_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, r>200}} = $"+f"{np.round(np.std(X_pred_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, r>200}\rangle = $"+f"{np.round(np.mean(X_MC_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, r>200}} = $"+f"{np.round(np.std( X_MC_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, r>400}\rangle} = $"+f"{np.round(np.mean(X_pred_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, r>400}} = $"+f"{np.round(np.std(X_pred_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, r>400}\rangle} = $"+f"{np.round(np.mean(X_MC_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, r>400}} = $"+f"{np.round(np.std( X_MC_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, r>600}\rangle} = $"+f"{np.round(np.mean(X_pred_one_event_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, r>600}} = $"+f"{np.round(np.std(X_pred_one_event_cut[2]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, r>600}\rangle} = $"+f"{np.round(np.mean(X_MC_one_event_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, r>600}} = $"+f"{np.round(np.std( X_MC_one_event_cut[2]), 2)} [g/cm$^2$]")

        Hist_1D_Superimposed([delta_cut[0], delta_cut[1], delta_cut[2]], [r"$\Delta X_{r>200}$", r"$\Delta X_{r>400}$", r"$\Delta X_{r>600}$"], ["red", "orange", "blue"], ["-", "-", "-"], "$\Delta X$ [g/cm$^{2}$]", f"{file_dir}/Delta_X_rcuts", xlim = [-1000, 1000], no_bins = 40, title = rf"$\theta = ({test_theta_bin})^\circ$", weights = [weights_cut[0], weights_cut[1], weights_cut[2]], fill = False, text_box = r"$\langle \Delta X_{r>200}\rangle} = $"+f"{np.round(np.mean(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{r>200}} = $"+f"{np.round(np.std(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{r>400}\rangle} = $"+f"{np.round(np.mean(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{r>400}} = $"+f"{np.round(np.std(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{r>600}\rangle} = $"+f"{np.round(np.mean(delta_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{r>600}} = $"+f"{np.round(np.std(delta_cut[2]), 2)} [g/cm$^2$]")

        X_pred_one_event_cut = []
        X_MC_one_event_cut = []
        delta_cut = []
        weights_cut = []

        t_rec = test_dataset_one_event.get_column("t_rec").to_numpy()
        t_rec_cuts = [0, 50, 100]
        for t_rec_c in t_rec_cuts:

            X_pred_one_event_cut.append(X_pred_one_event[t_rec > t_rec_c])
            X_MC_one_event_cut.append(X_MC_one_event[t_rec > t_rec_c])
            delta_cut.append(delta[t_rec > t_rec_c])
            weights_cut.append(weights[t_rec > t_rec_c])

        Hist_1D_Superimposed([X_pred_one_event_cut[0], X_MC_one_event_cut[0], X_pred_one_event_cut[1], X_MC_one_event_cut[1], X_pred_one_event_cut[2], X_MC_one_event_cut[2]], ["$X_{ML, t>0}$", "$X_{True, t>0}$", "$X_{ML, t>50}$", "$X_{True, t>50}$", "$X_{ML, t>100}$", "$X_{True, t>100}$"], ["red", "red", "orange", "orange", "blue", "blue"], ["-", "-.", "-", "-.", "-", "-."], "$X$ [g/cm$^{2}$]", f"{file_dir}/X_tcuts>", xlim = [0, 2000], no_bins = 40, title = rf"{test_primary}, log($E$/GeV) = {test_energy_bin}, $\theta = ({test_theta_bin})^\circ$", weights = [weights_cut[0], weights_cut[0], weights_cut[1], weights_cut[1], weights_cut[2], weights_cut[2]], fill = False, text_box = r"$\langle X_{ML, t>0}\rangle = $"+f"{np.round(np.mean(X_pred_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, t>0}} = $"+f"{np.round(np.std(X_pred_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, t>0}\rangle = $"+f"{np.round(np.mean( X_MC_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, t>0}} = $"+f"{np.round(np.std( X_MC_one_event_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, t>50}\rangle} = $"+f"{np.round(np.mean(X_pred_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, t>50}} = $"+f"{np.round(np.std(X_pred_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, t>50}\rangle} = $"+f"{np.round(np.mean( X_MC_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, t>50}} = $"+f"{np.round(np.std( X_MC_one_event_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle X_{ML, t>100}\rangle} = $"+f"{np.round(np.mean(X_pred_one_event_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{ML, t>100}} = $"+f"{np.round(np.std(X_pred_one_event_cut[2]), 2)} [g/cm$^2$]\n" + r"$\langle X_{True, t>100}\rangle} = $"+f"{np.round(np.mean( X_MC_one_event_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{X_{True, t>100}} = $"+f"{np.round(np.std( X_MC_one_event_cut[2]), 2)} [g/cm$^2$]")

        Hist_1D_Superimposed([delta_cut[0], delta_cut[1], delta_cut[2]], [r"$\Delta X_{t>0}$", r"$\Delta X_{t>50}$", r"$\Delta X_{t>100}$"], ["red", "orange", "blue"], ["-", "-", "-"], "$\Delta X$ [g/cm$^{2}$]", f"{file_dir}/Delta_X_tcuts>", xlim = [-1000, 1000], no_bins = 40, title = rf"{test_primary}, log($E$/GeV) = {test_energy_bin}, $\theta = ({test_theta_bin})^\circ$", weights = [weights_cut[0], weights_cut[1], weights_cut[2]], fill = False, text_box = r"$\langle \Delta X_{t>0}\rangle} = $"+f"{np.round(np.mean(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{t>0}} = $"+f"{np.round(np.std(delta_cut[0]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{t>50}\rangle} = $"+f"{np.round(np.mean(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{t>50}} = $"+f"{np.round(np.std(delta_cut[1]), 2)} [g/cm$^2$]\n" + r"$\langle \Delta X_{t>100}\rangle} = $"+f"{np.round(np.mean(delta_cut[2]), 2)} [g/cm$^2$]\n" + r"$\sigma_{\Delta X_{t>100}} = $"+f"{np.round(np.std(delta_cut[2]), 2)} [g/cm$^2$]")

        X_pred_one_event_cut = []
        X_MC_one_event_cut = []
        delta_cut = []
        weights_cut = []

        t_rec_cuts = [100, 300, 1000]
        for t_rec_c in t_rec_cuts:
            mask = t_rec < t_rec_c
            X_pred_one_event_cut.append(X_pred_one_event[mask])
            X_MC_one_event_cut.append(X_MC_one_event[mask])
            delta_cut.append(delta[mask])
            weights_cut.append(weights[mask])

        Hist_1D_Superimposed(
            [X_pred_one_event_cut[0], X_MC_one_event_cut[0],
            X_pred_one_event_cut[1], X_MC_one_event_cut[1],
            X_pred_one_event_cut[2], X_MC_one_event_cut[2]],
            ["$X_{ML, t<100}$", "$X_{True, t<100}$",
            "$X_{ML, t<300}$", "$X_{True, t<300}$",
            "$X_{ML, t<1000}$", "$X_{True, t<1000}$"],
            ["red", "red", "blue", "blue", "black", "black"],
            ["-", "-.", "-", "-.", "-", "-."],
            "$X$ [g/cm$^{2}$]",
            f"{file_dir}/X_tcuts<",
            xlim=[0, 2000],
            no_bins=40,
            title=rf"{test_primary}, log($E$/GeV) = {test_energy_bin}, $\theta = ({test_theta_bin})^\circ$",
            weights=[
                weights_cut[0], weights_cut[0],
                weights_cut[1], weights_cut[1],
                weights_cut[2], weights_cut[2]
            ],
            fill=False,
            text_box=(
                r"$\langle X_{ML, t<100}\rangle = $" + f"{np.round(np.mean(X_pred_one_event_cut[0]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{X_{ML, t<100}} = $" + f"{np.round(np.std(X_pred_one_event_cut[0]), 2)} [g/cm$^2$]\n"
                r"$\langle X_{True, t<100}\rangle = $" + f"{np.round(np.mean(X_MC_one_event_cut[0]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{X_{True, t<100}} = $" + f"{np.round(np.std(X_MC_one_event_cut[0]), 2)} [g/cm$^2$]\n"

                r"$\langle X_{ML, t<300}\rangle = $" + f"{np.round(np.mean(X_pred_one_event_cut[1]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{X_{ML, t<300}} = $" + f"{np.round(np.std(X_pred_one_event_cut[1]), 2)} [g/cm$^2$]\n"
                r"$\langle X_{True, t<300}\rangle = $" + f"{np.round(np.mean(X_MC_one_event_cut[1]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{X_{True, t<300}} = $" + f"{np.round(np.std(X_MC_one_event_cut[1]), 2)} [g/cm$^2$]\n"

                r"$\langle X_{ML, t<1000}\rangle = $" + f"{np.round(np.mean(X_pred_one_event_cut[2]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{X_{ML, t<1000}} = $" + f"{np.round(np.std(X_pred_one_event_cut[2]), 2)} [g/cm$^2$]\n"
                r"$\langle X_{True, t<1000}\rangle = $" + f"{np.round(np.mean(X_MC_one_event_cut[2]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{X_{True, t<1000}} = $" + f"{np.round(np.std(X_MC_one_event_cut[2]), 2)} [g/cm$^2$]"
            )
        )

        Hist_1D_Superimposed(
            [delta_cut[0], delta_cut[1], delta_cut[2]],
            [rf"$\Delta X_{{t<{t}}}$" for t in t_rec_cuts],
            ["red", "blue", "black"],
            ["-", "-", "-"],
            "$\Delta X$ [g/cm$^{2}$]",
            f"{file_dir}/Delta_X_tcuts<",
            xlim=[-1000, 1000],
            no_bins=40,
            title=rf"{test_primary}, log($E$/GeV) = {test_energy_bin}, $\theta = ({test_theta_bin})^\circ$",
            weights=weights_cut,
            fill=False,
            text_box=(
                r"$\langle \Delta X_{t<100}\rangle = $" + f"{np.round(np.mean(delta_cut[0]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{\Delta X_{t<100}} = $" + f"{np.round(np.std(delta_cut[0]), 2)} [g/cm$^2$]\n"

                r"$\langle \Delta X_{t<300}\rangle = $" + f"{np.round(np.mean(delta_cut[1]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{\Delta X_{t<300}} = $" + f"{np.round(np.std(delta_cut[1]), 2)} [g/cm$^2$]\n"

                r"$\langle \Delta X_{t<1000}\rangle = $" + f"{np.round(np.mean(delta_cut[2]), 2)} [g/cm$^2$]\n"
                r"$\sigma_{\Delta X_{t<1000}} = $" + f"{np.round(np.std(delta_cut[2]), 2)} [g/cm$^2$]"
            )
        )

    test_energies = np.array(test_energies)
    test_zeniths = np.array(test_zeniths)
    cr_spectrum_weights = np.array(cr_spectrum_weights)

    means = np.array(means)
    stds = np.array(stds)

    Hist_1D(means, r"$\langle\Delta X\rangle$", "blue", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/mean_Delta_X", xlim = [-100, 100], no_bins = 50, weights = cr_spectrum_weights, y_label = "$dN/dX$ [A.U.]")
    Hist_1D(stds, r"$\sigma_{\Delta X}$", "blue", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/sigma_Delta_X", xlim = [0, 500], no_bins = 50, weights = cr_spectrum_weights, y_label = "$dN/dX$ [A.U.]")
    Profile_1D(test_energies, means, r"$\langle\Delta X\rangle$", "blue", r"log($E/$GeV)", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/Profile_logE_mean_Delta_X", xlim = [6.95, 7.95], no_bins = 10, weights = cr_spectrum_weights)
    Profile_1D(test_energies, stds, r"$\sigma_{\Delta X}$", "blue", r"log($E/$GeV)", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/Profile_logE_sigma_Delta_X", xlim = [6.95, 7.95], no_bins = 10, weights = cr_spectrum_weights)
    Profile_1D(test_zeniths, means, r"$\langle\Delta X\rangle$", "blue", r"$\theta$ [$^{\circ}$]", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/Profile_Theta_mean_Delta_X", xlim = [0, 66], no_bins = 33, weights = cr_spectrum_weights)
    Profile_1D(test_zeniths, stds, r"$\sigma_{\Delta X}$", "blue", r"$\theta$ [$^{\circ}$]", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/Profile_Theta_sigma_Delta_X", xlim = [0, 66], no_bins = 33, weights = cr_spectrum_weights)
    Profile_2D(test_zeniths, test_energies, means, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{output_dir}/Profile2D_logE_Theta_mean_Delta_X", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10, weights = cr_spectrum_weights)
    Profile_2D(test_zeniths, test_energies, stds, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{output_dir}/Profile2D_logE_Theta_sigma_Delta_X", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10, weights = cr_spectrum_weights)

    xmumax_pred_arr  = np.array(xmumax_pred_list, dtype = float)
    xmumax_mc_arr    = np.array(xmumax_mc_list, dtype = float)
    delta_xmumax_arr = np.array(delta_xmumax_list, dtype = float)
    chi2r_pred_arr   = np.array(chi2r_pred_list, dtype = float)
    chi2r_mc_arr     = np.array(chi2r_mc_list, dtype = float)
    delta_chi2r_arr  = np.array(delta_chi2r_list, dtype = float)

    Hist_1D_Superimposed([xmumax_pred_arr, xmumax_mc_arr], [r"$X_{\max,\,ML}^{\mu}$", r"$X_{\max,\,True}^{\mu}$"], ["blue","orange"], ["-","-"], r"$X_{\max}^{\mu}$ [g/cm$^{2}$]", rf"{output_dir}/Xmumax", xlim = [0, 1000], no_bins = 40, weights = [cr_spectrum_weights, cr_spectrum_weights], y_label = "$dN/dX$ [A.U.]")
    Hist_1D(delta_xmumax_arr, r"$\Delta X_{\max}^{\mu}$", "blue", r"$\Delta X_{\max}^{\mu}$ [g/cm$^{2}$]", rf"{output_dir}/Delta_Xmumax", xlim = [-300, 300], no_bins = 40, weights = cr_spectrum_weights, y_label = "$dN/dX$ [A.U.]")

    Hist_1D_Superimposed([chi2r_pred_arr, chi2r_mc_arr], [r"$\chi^2/\mathrm{ndof}$ (ML)", r"$\chi^2/\mathrm{ndof}$ (MC)"], ["blue", "orange"], ["-","-"], r"$\chi^2/\mathrm{ndof}$", rf"{output_dir}/Chi2r", xlim = [0, 20], no_bins = 40, weights = [cr_spectrum_weights, cr_spectrum_weights], y_label = "$dN/dX$ [A.U.]")
    Hist_1D(delta_chi2r_arr, r"$\Delta \chi^2/\mathrm{ndof}$", "blue", r"$\Delta \chi^2/\mathrm{ndof}$", rf"{output_dir}/Delta_Chi2r", xlim = [-10, 10], no_bins = 40, weights = cr_spectrum_weights, y_label = "$dN/dX$ [A.U.]")

    Profile_1D_with_Relative_Errors(test_energies, [delta_xmumax_arr, (delta_xmumax_arr/xmumax_mc_arr)*100],
            [r"$\langle\Delta X_{\max}^{\mu}\rangle$", r"$\left\langle \frac{\Delta X_{\max}^{\mu}}{X_{\max,\,MC}^{\mu}} \right\rangle$"], ["blue", "red"],
            r"log($E$/GeV)", [r"$\langle\Delta X_{\max}^{\mu}\rangle$ [g/cm$^{2}$]", r"$\%$ error"],
            rf"{output_dir}/Profile_logE_mean_Delta_Xmumax", xlim = [6.95, 7.95], no_bins = 10, weights = cr_spectrum_weights)
    Profile_1D_with_Relative_Errors(test_zeniths,  [delta_xmumax_arr, (delta_xmumax_arr/xmumax_mc_arr)*100],
            [r"$\langle\Delta X_{\max}^{\mu}\rangle$", r"$\left\langle \frac{\Delta X_{\max}^{\mu}}{X_{\max,\,MC}^{\mu}} \right\rangle$"], ["blue", "red"],
            r"$\theta$ [$^{\circ}$]", [r"$\langle\Delta X_{\max}^{\mu}\rangle$ [g/cm$^{2}$]", r"$\%$ error"],
            rf"{output_dir}/Profile_Theta_mean_Delta_Xmumax", xlim = [0, 66], no_bins = 33, weights = cr_spectrum_weights)
    Profile_1D_STD_with_Relative_Errors(test_energies, [delta_xmumax_arr, (delta_xmumax_arr/xmumax_mc_arr)*100],
            [r"$\langle\Delta X_{\max}^{\mu}\rangle$", r"$\left\langle \frac{\Delta X_{\max}^{\mu}}{X_{\max,\,MC}^{\mu}} \right\rangle$"], ["blue", "red"],
            r"log($E$/GeV)", [r"$\sigma_{\Delta X_{\max}^{\mu}}$ [g/cm$^{2}$]", r"$\%$ error"],
            rf"{output_dir}/Profile_logE_sigma_Delta_Xmumax", xlim = [6.95, 7.95], no_bins = 10, weights = cr_spectrum_weights)
    Profile_1D_STD_with_Relative_Errors(test_zeniths,  [delta_xmumax_arr, (delta_xmumax_arr/xmumax_mc_arr)*100],
            [r"$\langle\Delta X_{\max}^{\mu}\rangle$", r"$\left\langle \frac{\Delta X_{\max}^{\mu}}{X_{\max,\,MC}^{\mu}} \right\rangle$"], ["blue", "red"],
            r"$\theta$ [$^{\circ}$]", [r"$\sigma_{\Delta X_{\max}^{\mu}}$ [g/cm$^{2}$]", r"$\%$ error"],
            rf"{output_dir}/Profile_Theta_sigma_Delta_Xmumax", xlim = [0, 66], no_bins = 33, weights = cr_spectrum_weights)
    Profile_2D(test_zeniths, test_energies, delta_xmumax_arr,
            r"$\theta$ [$^{\circ}$]", r"log($E$/GeV)",
            r"$\langle\Delta X_{\max}^{\mu}\rangle$ [g/cm$^{2}$]",
            rf"{output_dir}/Profile2D_logE_Theta_mean_Delta_Xmumax",
            xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10, weights = cr_spectrum_weights)

    Profile_1D_Superimposed([test_energies, test_energies], [chi2r_pred_arr, chi2r_mc_arr],
            [r"$\chi^2/\mathrm{ndof}$ (ML)", r"$\chi^2/\mathrm{ndof}$ (MC)"], ["blue", "orange"],
            r"log($E$/GeV)", r"$\chi^2/\mathrm{ndof}$",
            rf"{output_dir}/Profile_logE_mean_Chi2r", xlim = [6.95, 7.95], no_bins = 10, weights = [cr_spectrum_weights, cr_spectrum_weights])
    Profile_1D_Superimposed([test_zeniths, test_zeniths],  [chi2r_pred_arr, chi2r_mc_arr],
            [r"$\chi^2/\mathrm{ndof}$ (ML)", r"$\chi^2/\mathrm{ndof}$ (MC)"], ["blue", "orange"],
            r"$\theta$ [$^{\circ}$]", r"$\chi^2/\mathrm{ndof}$",
            rf"{output_dir}/Profile_Theta_mean_Chi2r", xlim = [0, 66], no_bins = 33, weights = [cr_spectrum_weights, cr_spectrum_weights])
    Profile_2D(test_zeniths, test_energies, chi2r_pred_arr,
            r"$\theta$ [$^{\circ}$]", r"log($E$/GeV)",
            r"$\chi^2/\mathrm{ndof}$",
            rf"{output_dir}/Profile2D_logE_Theta_mean_Chi2r_pred",
            xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10, weights = cr_spectrum_weights, title = "ML")
    Profile_2D(test_zeniths, test_energies, chi2r_mc_arr,
            r"$\theta$ [$^{\circ}$]", r"log($E$/GeV)",
            r"$\chi^2/\mathrm{ndof}$",
            rf"{output_dir}/Profile2D_logE_Theta_mean_Chi2r_mc",
            xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10, weights = cr_spectrum_weights, title = "MC")    
    
    df_results = pl.DataFrame(
        {
            "Primary": test_primaries,
            "Energy": np.floor(np.array(test_energies)*10)/10,
            "Zenith": np.round(test_zeniths, 2),
            "Mean": means,
            "Std": stds,
            "KS prob": ks_probs,
            "Norm bin diffs all": norm_hist_diffs,
            "Xmumax_pred": xmumax_pred_arr,
            "Xmumax_mc": xmumax_mc_arr,
            "Delta_Xmumax": delta_xmumax_arr,
            "Chi2r_pred": chi2r_pred_arr,
            "Chi2r_mc": chi2r_mc_arr,
            "Delta_Chi2r": delta_chi2r_arr
        }
    ).sort("Primary", "Energy", "Zenith", descending = [True, False, False])

    df_agg_results = df_results.group_by(["Primary", "Energy"]).all()

    for row in df_agg_results.iter_rows(named = True):

        primary = np.array(row["Primary"])
        energy = np.array(row["Energy"])
        zeniths = np.array(row["Zenith"])
        means = np.array(row["Mean"])
        stds = np.array(row["Std"])
        xmumax_preds = np.array(row["Xmumax_pred"])
        xmumax_mcs = np.array(row["Xmumax_mc"])
        delta_xmumaxs = np.array(row["Delta_Xmumax"])
        chi2r_preds = np.array(row["Chi2r_pred"])
        chi2r_mcs = np.array(row["Chi2r_mc"])
        delta_chi2rs = np.array(row["Delta_Chi2r"])

        primary_energy_dir = f"{output_dir}/{primary}/{energy}"
        makedirs(primary_energy_dir, exist_ok = True)
        
        Hist_1D(means, r"$\langle\Delta X\rangle$", "blue", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{primary_energy_dir}/mean_Delta_X", xlim = [-100, 100], no_bins = 40)
        Hist_1D(stds, r"$\sigma_{\Delta X}$", "blue", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{primary_energy_dir}/sigma_Delta_X", xlim = [0, 400], no_bins = 40)

        Profile_1D(zeniths, means, r"$\langle\Delta X\rangle$", "blue", r"$\theta$ [$^{\circ}$]", r"$\langle\Delta X\rangle$ [g/cm$^{2}$]", rf"{primary_energy_dir}/Profile_Theta_mean_Delta_X", xlim = [0, 66], no_bins = 33)
        Profile_1D(zeniths, stds, r"$\sigma_{\Delta X}$", "blue", r"$\theta$ [$^{\circ}$]", r"$\sigma_{\Delta X}$ [g/cm$^{2}$]", rf"{primary_energy_dir}/Profile_Theta_sigma_Delta_X", xlim = [0, 66], no_bins = 33)

        Hist_1D_Superimposed([xmumax_preds, xmumax_mcs], [r"$X_{\max,\,ML}^{\mu}$", r"$X_{\max,\,True}^{\mu}$"], ["blue","orange"], ["-","-"], r"$X_{\max}^{\mu}$ [g/cm$^{2}$]", rf"{primary_energy_dir}/Xmumax", xlim = [0, 1000], no_bins = 40)
        Hist_1D(delta_xmumaxs, r"$\Delta X_{\max}^{\mu}$", "blue", r"$\Delta X_{\max}^{\mu}$ [g/cm$^{2}$]", rf"{primary_energy_dir}/Delta_Xmumax", xlim = [-250, 250], no_bins = 40)

        Hist_1D_Superimposed([chi2r_preds, chi2r_mcs], [r"$\chi^2/\mathrm{ndof}$ (ML)", r"$\chi^2/\mathrm{ndof}$ (MC)"], ["blue", "orange"], ["-","-"], r"$\chi^2/\mathrm{ndof}$", rf"{primary_energy_dir}/Chi2r", xlim = [0, 20], no_bins = 40)
        Hist_1D(delta_chi2rs, r"$\Delta \chi^2/\mathrm{ndof}$", "blue", r"$\Delta \chi^2/\mathrm{ndof}$", rf"{primary_energy_dir}/Delta_Chi2r", xlim = [-10, 10], no_bins = 40)   

        Profile_1D_with_Relative_Errors(zeniths,  [delta_xmumaxs, (delta_xmumaxs/xmumax_mcs)*100], [r"$\langle\Delta X_{\max}^{\mu}\rangle$", r"$\left\langle \frac{\Delta X_{\max}^{\mu}}{X_{\max,\,MC}^{\mu}} \right\rangle$"], ["blue", "red"], r"$\theta$ [$^{\circ}$]", [r"$\langle\Delta X_{\max}^{\mu}\rangle$ [g/cm$^{2}$]", r"$\%$ error"], rf"{primary_energy_dir}/Profile_Theta_mean_Delta_Xmumax", xlim = [0, 66], no_bins = 33)
        Profile_1D_Superimposed([zeniths, zeniths], [chi2r_preds, chi2r_mcs], [r"$\chi^2/\mathrm{ndof}$ (ML)", r"$\chi^2/\mathrm{ndof}$ (MC)"], ["blue", "orange"], r"$\theta$ [$^{\circ}$]", r"$\chi^2/\mathrm{ndof}$", rf"{primary_energy_dir}/Profile_Theta_mean_Chi2r", xlim = [0, 66], no_bins = 33)

    print(f"{df_results}\n\n")

print("Done :)")