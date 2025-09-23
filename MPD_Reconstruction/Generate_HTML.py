import sys
import re

from os import walk, makedirs
from os.path import join

from natsort import natsorted

import matplotlib.pyplot as plt

option = "IceTop_Offline" # ["CORSIKA", "IceTop_CP", "IceTop_Offline", "IceTop_SeededSelected"]

# lgbm_objectives = ["mse", "mae", "huber", "gamma", "poisson", "mape", "quantile", "fair", "tweedie"]
# hpo_objectives = ["ha", "haks", "haw", "hawks", "ks", "w", "wks", "m", "s"]

lgbm_objectives = ["poisson"]
hpo_objectives = ["ha"]

had_models = ["SIBYLL2.3d"]

primaries = ["proton", "Fe"]

energies = ["7.0", "7.1", "7.2", "7.3", "7.4", "7.5", "7.6", "7.7", "7.8", "7.9"]

plot_choice = "" # ["", "_alt", "_kde"]

cuts = ["r200_t0_Ef0", "rtEf=IceTopCuts"]
cut_names = ["core distance > 200 m, arrival time > 0 s", r"90% muon purity cuts"]

####################################################################

if option == "CORSIKA":

    root_plots_path = "/data/user/akravka/MPD/CORSIKA/Plots"
    root_html_path = "/data/user/akravka/MPD/CORSIKA/HTML"

    html_title = "True CORSIKA"

elif option == "IceTop_CP":

    root_plots_path = "/data/user/akravka/MPD/IceTop/Plots/Reconstruction/CP"
    root_html_path = "/data/user/akravka/MPD/IceTop/HTML/Reconstruction/CP" 

    html_title = "Component Pulses"

elif option == "IceTop_Offline":

    root_plots_path = "/data/user/akravka/MPD/IceTop/Plots/Reconstruction/Offline"
    root_html_path = "/data/user/akravka/MPD/IceTop/HTML/Reconstruction/Offline" 

    html_title = "Offline"

elif option == "IceTop_SeededSelected":

    root_plots_path = "/data/user/akravka/MPD/IceTop/Plots/Reconstruction/SeededSelected"
    root_html_path = "/data/user/akravka/MPD/IceTop/HTML/Reconstruction/SeededSelected" 

    html_title = "SeededSelected"

model_names = [f"{lgbm_obj}_{hpo_obj}" for lgbm_obj in lgbm_objectives for hpo_obj in hpo_objectives]
had_name = "+".join(had_models)
prim_name = "+".join(primaries)
logE_name = "-".join([energies[0], energies[-1]]) if len(energies) > 1 else energies[0]

for i, model_name in enumerate(model_names):
        
    for had_model in had_models:

        for primary in primaries:
                
            for energy in energies:

                for cut, cut_name in zip(cuts, cut_names):

                    plots_path = f"{root_plots_path}/{had_model}_{prim_name}_logE{logE_name}_{cut}_Model={model_name}{plot_choice}/{primary}/{energy}"
                    html_path = f"{root_html_path}/{had_model}_{primary}_logE{energy}_{cut}_Model={model_name}{plot_choice}"
                    makedirs(html_path, exist_ok = True)

                    plots = {
                        "X_superimposed": [],
                        "Xfit_superimposed": [],
                        "X_rcuts": [],
                        "X_tcuts>": [],
                        "X_tcuts<": [],
                        "Delta_X": [],
                        "Delta_X_rcuts": [],
                        "Delta_X_tcuts>": [],
                        "Delta_X_tcuts<": []
                    }

                    for root_dir, sub_dirs, files in walk(plots_path):

                        for file in files:

                            if file == "X_superimposed.png": plots["X_superimposed"].append(join(root_dir, file))
                            elif file == "Xfit_superimposed.png": plots["Xfit_superimposed"].append(join(root_dir, file))
                            elif file == "X_rcuts.png": plots["X_rcuts"].append(join(root_dir, file))
                            elif file == "X_tcuts>.png": plots["X_tcuts>"].append(join(root_dir, file))
                            elif file == "X_tcuts<.png": plots["X_tcuts<"].append(join(root_dir, file))
                            elif file == "Delta_X.png": plots["Delta_X"].append(join(root_dir, file))
                            elif file == "Delta_X_rcuts.png": plots["Delta_X_rcuts"].append(join(root_dir, file))
                            elif file == "Delta_X_tcuts>.png": plots["Delta_X_tcuts>"].append(join(root_dir, file))
                            elif file == "Delta_X_tcuts<.png": plots["Delta_X_tcuts<"].append(join(root_dir, file))

                    plots["X_superimposed"] = natsorted(plots["X_superimposed"])
                    plots["Xfit_superimposed"] = natsorted(plots["Xfit_superimposed"])
                    plots["X_rcuts"] = natsorted(plots["X_rcuts"])
                    plots["X_tcuts>"] = natsorted(plots["X_tcuts>"])
                    plots["X_tcuts<"] = natsorted(plots["X_tcuts<"])
                    plots["Delta_X"] = natsorted(plots["Delta_X"])
                    plots["Delta_X_rcuts"] = natsorted(plots["Delta_X_rcuts"])
                    plots["Delta_X_tcuts>"] = natsorted(plots["Delta_X_tcuts>"])
                    plots["Delta_X_tcuts<"] = natsorted(plots["Delta_X_tcuts<"])

                    for key in plots:
                        
                        with open(f"{html_path}/{key}.html", "w") as file:

                            if key == "X_superimposed": file.write("<h1>Reconstructed X<sub>ML</sub> & X<sub>True</sub></h1>\n") 
                            elif key == "Xfit_superimposed": file.write("<h1>Reconstructed X<sub>ML</sub> & X<sub>True</sub> + Xmumax fits</h1>\n") 
                            elif key == "X_rcuts": file.write("<h1>Reconstructed X<sub>ML</sub> & X<sub>True</sub> for various core-distance cuts</h1>\n") 
                            elif key == "X_tcuts>": file.write("<h1>Reconstructed X<sub>ML</sub> & X<sub>True</sub> for arrival times larger than various t-cuts</h1>\n") 
                            elif key == "X_tcuts<": file.write("<h1>Reconstructed X<sub>ML</sub> & X<sub>True</sub> for arrival times smaller than various t-cuts</h1>\n") 
                            elif key == "Delta_X": file.write("<h1>&Delta;X = X<sub>ML</sub> - X<sub>True</sub></h1>\n") 
                            elif key == "Delta_X_rcuts": file.write("<h1>&Delta;X = X<sub>ML</sub> - X<sub>True</sub> for various core-distance cuts</h1>\n") 
                            elif key == "Delta_X_tcuts>": file.write("<h1>&Delta;X = X<sub>ML</sub> - X<sub>True</sub> for arrival times larger than various t-cuts</h1>\n") 
                            elif key == "Delta_X_tcuts<": file.write("<h1>&Delta;X = X<sub>ML</sub> - X<sub>True</sub> for arrival times smaller than various t-cuts</h1>\n") 

                            file.write("<table border=1cellspacing=0>\n")
                            file.write("<tr>\n")        
                            for j, plot in enumerate(plots[key], start = 1):
                                
                                file.write(f'<td><img src="{plot}" width=450 height=350></td>\n')

                                if j % 3 == 0:
                                    file.write("</tr>\n")
                                    file.write("<tr>\n")

                            file.write("</tr>\n")  
                            file.write("</table>\n")

                    with open(f"{html_path}/MPD_plots_cuts.html", "w") as file:

                        file.write(f'<h1>{cut_name}</h1>\n')

                        file.write("<h2>Event-by-Event reconstructions:</h2>\n") 

                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/X_superimposed.html">X<sub>ML</sub> & X<sub>True</sub></a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/Xfit_superimposed.html">X<sub>ML</sub> & X<sub>True</sub> + Xmumax fits</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/X_rcuts.html">X<sub>ML</sub> & X<sub>True</sub> - r > r_cuts</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/X_tcuts>.html">X<sub>ML</sub> & X<sub>True</sub> - t > t_cuts</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/X_tcuts<.html">X<sub>ML</sub> & X<sub>True</sub> - t < t_cuts</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/Delta_X.html">&Delta;X</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/Delta_X_rcuts.html">&Delta;X - r > r_cuts</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/Delta_X_tcuts>.html">&Delta;X - t > t_cuts</a></p>\n')
                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/Delta_X_tcuts<.html">&Delta;X - t < t_cuts</a></p>\n')

                        file.write("<h2>Bias and resolution:</h2>\n") 

                        file.write("<table border=1cellspacing=0>\n")
                        file.write("<tr>\n")        
                        file.write(f"<td><img src={plots_path}/mean_Delta_X.png width=500 height=350></td>\n")
                        file.write(f"<td><img src={plots_path}/sigma_Delta_X.png width=500 height=350></td>\n")
                        file.write("</tr>\n")
                        file.write("<tr>\n")
                        file.write(f"<td><img src={plots_path}/Profile_Theta_mean_Delta_X.png width=500 height=350></td>\n")
                        file.write(f"<td><img src={plots_path}/Profile_Theta_sigma_Delta_X.png width=500 height=350></td>\n")
                        file.write("</tr>\n")
                        file.write("</table>\n")

                        file.write("<h2>X<sub>&mu;</sub><sup>max</sup> results:</h2>\n") 

                        file.write("<table border=1cellspacing=0>\n")
                        file.write("<tr>\n")        
                        file.write(f"<td><img src={plots_path}/Xmumax.png width=500 height=350></td>\n")
                        file.write(f"<td><img src={plots_path}/Delta_Xmumax.png width=500 height=350></td>\n")
                        file.write(f"<td><img src={plots_path}/Profile_Theta_mean_Delta_Xmumax.png width=500 height=350></td>\n")
                        file.write("</tr>\n")
                        file.write("</table>\n")

                        file.write("<h2>Fit parameters:</h2>\n") 

                        file.write("<table border=1cellspacing=0>\n")
                        file.write("<tr>\n")
                        file.write(f"<td><img src={plots_path}/Chi2r.png width=500 height=350></td>\n")
                        file.write(f"<td><img src={plots_path}/Delta_Chi2r.png width=500 height=350></td>\n")
                        file.write(f"<td><img src={plots_path}/Profile_Theta_mean_Chi2r.png width=500 height=350></td>\n")
                        file.write("</tr>\n")
                        file.write("</table>\n")

                with open(f"{root_html_path}/MPD_plots_{had_model}_{primary}_logE{energy}_Model={model_name}{plot_choice}.html", "w") as file:

                    file.write(f'<h1>{had_model}, {primary}, log(E/GeV) = {energy}</h1>\n')

                    file.write("<h2>Cuts on muon observables:</h2>\n")

                    for cut, cut_name in zip(cuts, cut_names):

                        html_path = f"{root_html_path}/{had_model}_{primary}_logE{energy}_{cut}_Model={model_name}{plot_choice}"

                        file.write(f'<p><a href="https://convey.icecube.wisc.edu{html_path}/MPD_plots_cuts.html">{cut_name}</a></p>\n')

    with open(f"{root_html_path}/MPD_Reconstruction_{option}_{model_name}{plot_choice}.html", "w") as file:

        file.write(f'<h1>CORSIKA simulations (2018) - MPD reconstruction - {html_title}</h1>\n')

        for had_model in had_models:

            for energy in energies:

                links = []

                for primary in primaries:

                    link = f'<a href="https://convey.icecube.wisc.edu{root_html_path}/MPD_plots_{had_model}_{primary}_logE{energy}_Model={model_name}{plot_choice}.html" style="font-size: 24px;">{had_model}, {primary}, log(E/GeV) = {energy}</a>'
                    links.append(link)

                file.write(f'<p>{("&nbsp;" * 10).join(links)}</p>\n')

        file.write('<div style="display: flex; flex-wrap: wrap; gap: 40px;">\n')

        for cut, cut_name in zip(cuts, cut_names):

            plots_path = f"{root_plots_path}/{had_model}_{prim_name}_logE{logE_name}_{cut}_Model={model_name}{plot_choice}"

            file.write('<div style="flex: 0 0 auto; max-width: 1020px;">\n')
            file.write(f"<h2>{had_name}, {prim_name}, logE = {logE_name},<br>{cut_name}</h2>\n")
            file.write('<table border=1 cellspacing=0>\n')

            file.write("<tr>\n")        
            file.write(f"<td><img src={plots_path}/mean_Delta_X.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/sigma_Delta_X.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Profile_Theta_mean_Delta_X.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile_Theta_sigma_Delta_X.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Profile_logE_mean_Delta_X.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile_logE_sigma_Delta_X.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Profile2D_logE_Theta_mean_Delta_X.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile2D_logE_Theta_sigma_Delta_X.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("</table>\n")
            file.write("</div>\n")  

            file.write('<div style="flex: 0 0 auto; max-width: 1020px;">\n')
            file.write("<h2>X<sub>&mu;</sub><sup>max</sup> results:</h2>\n")
            file.write('<table border=1 cellspacing=0>\n')

            file.write("<tr>\n")        
            file.write(f"<td><img src={plots_path}/Xmumax.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Delta_Xmumax.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Profile_logE_mean_Delta_Xmumax.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile_Theta_mean_Delta_Xmumax.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile2D_logE_Theta_mean_Delta_Xmumax.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("</table>\n")
            file.write("</div>\n")  

            file.write('<div style="flex: 0 0 auto; max-width: 1020px;">\n')
            file.write("<h2>Fit parameters:</h2>\n")
            file.write('<table border=1 cellspacing=0>\n')

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Chi2r.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Delta_Chi2r.png width=500 height=350></td>\n")

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Profile_logE_mean_Chi2r.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile_Theta_mean_Chi2r.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("<tr>\n")
            file.write(f"<td><img src={plots_path}/Profile2D_logE_Theta_mean_Chi2r_pred.png width=500 height=350></td>\n")
            file.write(f"<td><img src={plots_path}/Profile2D_logE_Theta_mean_Chi2r_mc.png width=500 height=350></td>\n")
            file.write("</tr>\n")

            file.write("</table>\n")
            file.write("</div>\n")  

        file.write('</div>\n') 

    if len(model_names) == 1: break

    if i == 0: file_option = "w"
    else: file_option = "a"

    with open(f"{root_html_path}/MPD_Reconstruction_{option}.html", file_option) as file:

        if i == 0: file.write(f'<h1>CORSIKA simulations (2018) - MPD reconstruction - {html_title}</h1>\n')
        file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_html_path}/MPD_Reconstruction_{option}_{model_name}{plot_choice}.html">{model_name}{plot_choice}</a></p>\n')

if len(model_names) == 1: 
    
    print(f"https://convey.icecube.wisc.edu{root_html_path}/MPD_Reconstruction_{option}_{model_names[0]}{plot_choice}.html")

else: print(f"https://convey.icecube.wisc.edu{root_html_path}/MPD_Reconstruction_{option}.html")


with open("/data/user/akravka/MPD/IceTop/HTML/MPD_Reconstruction.html", "w") as file:

    file.write(f'<h1>CORSIKA simulations (2018) - MPD reconstruction</h1>\n')
    file.write(f'<h2>{had_name}, {prim_name}, log(E/GeV) = {logE_name}</h2>\n')


    file.write(f'<h3>Raw CORSIKA hits</h3>\n')
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/CORSIKA/HTML/MPD_Reconstruction_CORSIKA.html">CORSIKA</a></p>\n')
    file.write(f'<h3>Muon Component Pulses, MPD distribution fitted with the Gaisser-Hillas function</h3>\n')
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/Reconstruction/CP/MPD_Reconstruction_IceTop_CP_poisson_ha.html">ComponentPulses GH</a></p>\n')
    file.write(f'<h3>Muon Component Pulses, merged into discrete zenith bins, MPD distribution fitted with the Gaisser-Hillas function</h3>\n')
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/Reconstruction/CP/MPD_Reconstruction_IceTop_CP_poisson_ha_alt.html">ComponentPulses BinnedTheta GH</a></p>\n')  
    file.write(f'<h3>Muon Component Pulses, Xmumax estimated by Kernel Density Estimation</h3>\n')   
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/Reconstruction/CP/MPD_Reconstruction_IceTop_CP_poisson_ha_kde.html">ComponentPulses KDE</a></p>\n')
    file.write(f'<h3>OfflineIceTopPulses, MPD distribution fitted with the Gaisser-Hillas function</h3>\n')
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/Reconstruction/Offline/MPD_Reconstruction_IceTop_Offline_poisson_ha.html">OfflineIceTopPulses GH</a></p>\n')
    file.write(f'<h3>OfflineIceTopPulses, merged into discrete zenith bins, MPD distribution fitted with the Gaisser-Hillas function</h3>\n')
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/Reconstruction/Offline/MPD_Reconstruction_IceTop_Offline_poisson_ha_alt.html">OfflineIceTopPulses BinnedTheta GH</a></p>\n')
    file.write(f'<h3>OfflineIceTopPulses, Xmumax estimated by Kernel Density Estimation</h3>\n') 
    file.write(f'<p><a href="https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/Reconstruction/Offline/MPD_Reconstruction_IceTop_Offline_poisson_ha_kde.html">OfflineIceTopPulses KDE</a></p>\n')

print("https://convey.icecube.wisc.edu/data/user/akravka/MPD/IceTop/HTML/MPD_Reconstruction.html")
