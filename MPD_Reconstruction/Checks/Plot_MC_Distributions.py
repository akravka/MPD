import sys
sys.path.append("../Include")

from Functions import *
from Plots import *

#############################################################

pl.Config.set_tbl_hide_column_data_types(False)
pl.Config.set_tbl_hide_dataframe_shape(False)
pl.Config.set_tbl_rows(300)
pl.Config.set_tbl_cols(50)
pl.Config(fmt_str_lengths = 70)  

mpl.rcParams['figure.dpi'] = 300

#############################################################

print("\n\n\nPlotting MC Distributions:")

# -----------------------------------------------------------
# Defining paths
# -----------------------------------------------------------

sim_files_dir = "/data/user/akravka/MPD/IceTop/Data"
check_root_dir = "/home/akravka/MPD_Reconstruction/Checks"

# -----------------------------------------------------------
# Defining dataset features
# -----------------------------------------------------------

if len(sys.argv) == 3:

    hadronic_interactions_models = [h for h in sys.argv[0].split()]
    primary_particles = [p for p in sys.argv[1].split()]
    log_energies = [e for e in sys.argv[2].split()]

    print(hadronic_interactions_models)
    print(primary_particles)
    print(log_energies)

else:

    hadronic_interactions_models = ["SIBYLL"]
    primary_particles = ["proton", "Fe"]
    log_energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

radial_distance_cut = 200
arrival_time_cut = 0

had_name = "+".join(hadronic_interactions_models)
prim_name = "+".join(primary_particles)
logE_name = "-".join([log_energies[0], log_energies[-1]]) if len(log_energies) > 1 else log_energies[0]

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

            parquet_output_file_path =  f"{sim_files_dir}/{primary_particle_dirname}/{energy}/MPD_CORSIKA_ComponentPulses_{had_model}_{primary}_{energy}_new.parquet"

            df_individual = pl.read_parquet(parquet_output_file_path)
            dataframes.append(df_individual)

full_dataset = pl.concat(dataframes)
full_dataset = full_dataset.filter((pl.col("r_sp") >= radial_distance_cut) & (pl.col("t_rec") >= arrival_time_cut))

plot_dataset = full_dataset.select(["Run", "Event", "SubEvent", "primary", "logE", "prim_zenith", "r_sp", "csi", "t_CORSIKA", "t_rec_CORSIKA", "t", "t_rec", "XMUADDI"])

logE_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("logE").to_numpy()
prim_zenith_proton = np.degrees(plot_dataset.filter(pl.col("primary") == "proton").get_column("prim_zenith").to_numpy())
r_sp_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("r_sp").to_numpy()
csi_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("csi").to_numpy()
t_CORSIKA_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("t_CORSIKA").to_numpy()
t_rec_CORSIKA_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("t_rec_CORSIKA").to_numpy()
t_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("t").to_numpy()
t_rec_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("t_rec").to_numpy()

logE_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("logE").to_numpy()
prim_zenith_Fe = np.degrees(plot_dataset.filter(pl.col("primary") == "Fe").get_column("prim_zenith").to_numpy())
r_sp_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("r_sp").to_numpy()
csi_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("csi").to_numpy()
t_CORSIKA_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("t_CORSIKA").to_numpy()
t_rec_CORSIKA_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("t_rec_CORSIKA").to_numpy()
t_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("t").to_numpy()
t_rec_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("t_rec").to_numpy()

XMUADDI_proton = plot_dataset.filter(pl.col("primary") == "proton").get_column("XMUADDI").to_numpy()
XMUADDI_Fe = plot_dataset.filter(pl.col("primary") == "Fe").get_column("XMUADDI").to_numpy()

bins = np.arange(0, 3000, 50, dtype = np.int32)

plot_agg_dataset = plot_dataset.group_by(["Run", "Event", "SubEvent", "primary", "logE", "prim_zenith"]).all().with_columns(
    XMUADDI_mean = pl.col("XMUADDI").list.mean(),
    XMUADDI_max = pl.col("XMUADDI").map_elements(lambda vals: bins[np.histogram(vals, bins)[0].argmax()],return_dtype = pl.Float32)
)

plot_agg_dataset_proton = plot_agg_dataset.filter(pl.col("primary") == "proton")
plot_agg_dataset_Fe = plot_agg_dataset.filter(pl.col("primary") == "Fe")

logE_event_proton = plot_agg_dataset_proton.get_column("logE").to_numpy()
zenith_event_proton = np.degrees(plot_agg_dataset_proton.get_column("prim_zenith").to_numpy())
XMUADDI_mean_proton = plot_agg_dataset_proton.get_column("XMUADDI_mean").to_numpy()
XMUADDI_max_proton = plot_agg_dataset_proton.get_column("XMUADDI_max").to_numpy()

logE_event_Fe = plot_agg_dataset_Fe.get_column("logE").to_numpy()
zenith_event_Fe = np.degrees(plot_agg_dataset_Fe.get_column("prim_zenith").to_numpy())
XMUADDI_mean_Fe = plot_agg_dataset_Fe.get_column("XMUADDI_mean").to_numpy()
XMUADDI_max_Fe = plot_agg_dataset_Fe.get_column("XMUADDI_max").to_numpy()

check_dir = f"{check_root_dir}/CP"
makedirs(check_dir, exist_ok = True)

Hist_1D_Superimposed([r_sp_proton, r_sp_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$r_{SP}$ [m]", f"{check_dir}/r_SP.png", xlim = [0, 2000], no_bins = 100)
Hist_1D_Superimposed([np.log10(r_sp_proton), np.log10(r_sp_Fe)], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}(r_{SP}/$m$)$", f"{check_dir}/log10_r_SP.png", xlim = [2, 4], no_bins = 100)
Hist_1D_Superimposed([csi_proton, csi_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$csi$ [rad]", f"{check_dir}/csi.png", xlim = [-3.14, 3.14], no_bins = 100)
Hist_1D_Superimposed([t_CORSIKA_proton, t_CORSIKA_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t CORSIKA$ [ns]", f"{check_dir}/t_CORSIKA.png", xlim = [-10000, 100000], no_bins = 1000)
Hist_1D_Superimposed([t_rec_CORSIKA_proton, t_rec_CORSIKA_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t_{rec} CORSIKA$ [ns]", f"{check_dir}/t_rec_CORSIKA.png", xlim = [-500, 3000], no_bins = 70)
Hist_1D_Superimposed([np.log10(t_rec_CORSIKA_proton), np.log10(t_rec_CORSIKA_Fe)], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}($t_{rec} CORSIKA/$ns$)$", f"{check_dir}/log10_t_rec_CORSIKA.png", xlim = [-5, 5], no_bins = 100)
Hist_1D_Superimposed([t_proton, t_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t$ [ns]", f"{check_dir}/t.png", xlim = [-10000, 100000], no_bins = 1000)
Hist_1D_Superimposed([t_rec_proton, t_rec_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t_{rec}$ [ns]", f"{check_dir}/t_rec.png", xlim = [-500, 3000], no_bins = 70)
Hist_1D_Superimposed([np.log10(t_rec_proton), np.log10(t_rec_Fe)], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}($t_{rec}/$ns$)$", f"{check_dir}/log10_t_rec.png", xlim = [-5, 5], no_bins = 100)

Hist_1D_Superimposed([XMUADDI_proton, XMUADDI_Fe], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$X$ [g/cm$^{2}$]", f"{check_dir}/X", xlim = [0, 2000], no_bins = 100)

energy_bins = np.arange(7.0, 8.0, 0.1)

for energy_bin_1, energy_bin_2 in zip(energy_bins[:-1], energy_bins[1:]):

    energy_bin_1 = np.round(energy_bin_1, 1)
    energy_bin_2 = np.round(energy_bin_2, 1)

    check_dir_energy = f"Checks/CP/{energy_bin_1}_{energy_bin_2}"
    makedirs(check_dir_energy, exist_ok = True)

    mask_proton = (logE_proton >= energy_bin_1) & (logE_proton < energy_bin_2)
    mask_Fe = (logE_Fe >= energy_bin_1) & (logE_Fe < energy_bin_2)

    Hist_1D_Superimposed([r_sp_proton[mask_proton], r_sp_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$r_{SP}$ [m]", f"{check_dir_energy}/r_SP_{energy_bin_1}_{energy_bin_2}.png", xlim = [0, 2000], no_bins = 100)
    Hist_1D_Superimposed([np.log10(r_sp_proton[mask_proton]), np.log10(r_sp_Fe[mask_Fe])], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}(r_{SP}/$m$)$", f"{check_dir_energy}/log10_r_SP_{energy_bin_1}_{energy_bin_2}.png", xlim = [0, 4], no_bins = 100)
    Hist_1D_Superimposed([csi_proton[mask_proton], csi_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$csi$ [rad]", f"{check_dir_energy}/csi_{energy_bin_1}_{energy_bin_2}.png", xlim = [-3.14, 3.14], no_bins = 100)
    Hist_1D_Superimposed([t_CORSIKA_proton[mask_proton], t_CORSIKA_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t CORSIKA$ [ns]", f"{check_dir_energy}/t_CORSIKA_{energy_bin_1}_{energy_bin_2}.png", xlim = [-10000, 100000], no_bins = 1000)
    Hist_1D_Superimposed([t_rec_CORSIKA_proton[mask_proton], t_rec_CORSIKA_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t_{rec} CORSIKA$ [ns]", f"{check_dir_energy}/t_rec_CORSIKA_{energy_bin_1}_{energy_bin_2}.png", xlim = [-500, 3000], no_bins = 70)
    Hist_1D_Superimposed([np.log10(t_rec_CORSIKA_proton[mask_proton]), np.log10(t_rec_CORSIKA_Fe[mask_Fe])], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}($t_{rec} CORSIKA/$ns$)$", f"{check_dir_energy}/log10_t_rec_CORSIKA_{energy_bin_1}_{energy_bin_2}.png", xlim = [-5, 5], no_bins = 100)
    Hist_1D_Superimposed([t_proton[mask_proton], t_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t$ [ns]", f"{check_dir_energy}/t_{energy_bin_1}_{energy_bin_2}.png", xlim = [-10000, 100000], no_bins = 1000)
    Hist_1D_Superimposed([t_rec_proton[mask_proton], t_rec_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t_{rec}$ [ns]", f"{check_dir_energy}/t_rec_{energy_bin_1}_{energy_bin_2}.png", xlim = [-500, 3000], no_bins = 70)
    Hist_1D_Superimposed([np.log10(t_rec_proton[mask_proton]), np.log10(t_rec_Fe[mask_Fe])], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}($t_{rec}/$ns$)$", f"{check_dir_energy}/log10_t_rec_{energy_bin_1}_{energy_bin_2}.png", xlim = [-5, 5], no_bins = 100)

    Hist_1D_Superimposed([XMUADDI_proton[mask_proton], XMUADDI_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$X$ [g/cm$^{2}$]", f"{check_dir_energy}/X_{energy_bin_1}_{energy_bin_2}.png", xlim = [0, 2000], no_bins = 100)

zenith_bins = np.arange(0, 70, 10)

for zenith_bin_1, zenith_bin_2 in zip(zenith_bins[:-1], zenith_bins[1:]):

    zenith_bin_1 = int(zenith_bin_1)
    zenith_bin_2 = int(zenith_bin_2)

    check_dir_zenith = f"{check_root_dir}/CP/{zenith_bin_1}_{zenith_bin_2}"
    makedirs(check_dir_zenith, exist_ok = True)

    mask_proton = (prim_zenith_proton >= zenith_bin_1) & (prim_zenith_proton < zenith_bin_2)
    mask_Fe = (prim_zenith_Fe >= zenith_bin_1) & (prim_zenith_Fe < zenith_bin_2)

    Hist_1D_Superimposed([r_sp_proton[mask_proton], r_sp_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$r_{SP}$ [m]", f"{check_dir_zenith}/r_SP_{zenith_bin_1}_{zenith_bin_2}", xlim = [0, 2000], no_bins = 100)
    Hist_1D_Superimposed([np.log10(r_sp_proton[mask_proton]), np.log10(r_sp_Fe[mask_Fe])], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}(r_{SP}/$m$)$", f"{check_dir_zenith}/log10_r_SP_{zenith_bin_1}_{zenith_bin_2}", xlim = [2, 4], no_bins = 100)
    Hist_1D_Superimposed([csi_proton[mask_proton], csi_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$csi$ [rad]", f"{check_dir_zenith}/csi_{zenith_bin_1}_{zenith_bin_2}", xlim = [-3.14, 3.14], no_bins = 100)
    Hist_1D_Superimposed([t_CORSIKA_proton[mask_proton], t_CORSIKA_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t CORSIKA$ [ns]", f"{check_dir_zenith}/t_CORSIKA_{zenith_bin_1}_{zenith_bin_2}", xlim = [-10000, 100000], no_bins = 1000)
    Hist_1D_Superimposed([t_rec_CORSIKA_proton[mask_proton], t_rec_CORSIKA_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t_{rec} CORSIKA$ [ns]", f"{check_dir_zenith}/t_rec_CORSIKA_{zenith_bin_1}_{zenith_bin_2}", xlim = [-500, 3000], no_bins = 70)
    Hist_1D_Superimposed([np.log10(t_rec_CORSIKA_proton[mask_proton]), np.log10(t_rec_CORSIKA_Fe[mask_Fe])], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}($t_{rec} CORSIKA/$ns$)$", f"{check_dir_zenith}/log10_t_rec_CORSIKA_{zenith_bin_1}_{zenith_bin_2}", xlim = [-5, 5], no_bins = 100)
    Hist_1D_Superimposed([t_proton[mask_proton], t_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t$ [ns]", f"{check_dir_zenith}/t_{zenith_bin_1}_{zenith_bin_2}", xlim = [-10000, 100000], no_bins = 1000)
    Hist_1D_Superimposed([t_rec_proton[mask_proton], t_rec_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$t_{rec}$ [ns]", f"{check_dir_zenith}/t_rec_{zenith_bin_1}_{zenith_bin_2}", xlim = [-500, 3000], no_bins = 70)
    Hist_1D_Superimposed([np.log10(t_rec_proton[mask_proton]), np.log10(t_rec_Fe[mask_Fe])], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"log$_{10}($t_{rec}/$ns$)$", f"{check_dir_zenith}/log10_t_rec_{zenith_bin_1}_{zenith_bin_2}", xlim = [-5, 5], no_bins = 100)

    Hist_1D_Superimposed([XMUADDI_proton[mask_proton], XMUADDI_Fe[mask_Fe]], ["proton", "Fe"], ["blue", "orange"], ["-", "-"], r"$X$ [g/cm$^{2}$]", f"{check_dir_zenith}/X_{zenith_bin_1}_{zenith_bin_2}", xlim = [0, 2000], no_bins = 100)


Profile_1D_Superimposed([logE_event_proton, logE_event_Fe], [XMUADDI_mean_proton, XMUADDI_mean_Fe], ["proton", "Fe"], ["blue", "orange"], r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_mean_E", xlim = [7.0, 8.0], no_bins = 10)
Profile_1D_Superimposed([zenith_event_proton, zenith_event_Fe], [XMUADDI_mean_proton, XMUADDI_mean_Fe], ["proton", "Fe"], ["blue", "orange"], r"$\theta$ [$^{\circ}$]", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_mean_theta", xlim = [0, 66], no_bins = 33)
Profile_2D(zenith_event_proton, logE_event_proton, XMUADDI_mean_proton, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_mean_theta_E_proton", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)
Profile_2D(zenith_event_Fe, logE_event_Fe, XMUADDI_mean_Fe, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_mean_theta_E_Fe", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)

Profile_1D_Superimposed([logE_event_proton, logE_event_Fe], [XMUADDI_max_proton, XMUADDI_max_Fe], ["proton", "Fe"], ["blue", "orange"], r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_max_E", xlim = [7.0, 8.0], no_bins = 10)
Profile_1D_Superimposed([zenith_event_proton, zenith_event_Fe], [XMUADDI_max_proton, XMUADDI_max_Fe], ["proton", "Fe"], ["blue", "orange"], r"$\theta$ [$^{\circ}$]", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_max_theta", xlim = [0, 66], no_bins = 33)
Profile_2D(zenith_event_proton, logE_event_proton, XMUADDI_max_proton, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_max_theta_E_proton", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)
Profile_2D(zenith_event_Fe, logE_event_Fe, XMUADDI_max_Fe, r"$\theta$ [$^{\circ}$]", r"log($E/$GeV)", r"$\langle X\rangle$ [g/cm$^{2}$]", f"{check_dir}/X_max_theta_E_Fe", xlim = [0, 66], ylim = [7.0, 8.0], no_bins_x = 33, no_bins_y = 10)