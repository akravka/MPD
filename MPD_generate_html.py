import sys
import re

from os import walk, makedirs
from os.path import join

from natsort import natsorted

import matplotlib.pyplot as plt

root_path = "/data/user/akravka/MPD/IceTop"

primaries = ["p", "Fe"]

energies = ["5.0", "6.0", "7.0", "7.9", "all"]

theta_ranges = ["0_27", "27_40", "40_53", "53_65"]

for primary in primaries:
        
    for energy in energies:

        plots1D = {
            "misc": [f"{root_path}/Plots/{primary}/{energy}/1D/theta.png", f"{root_path}/Plots/{primary}/{energy}/1D/charge.png"],
            "theta_all": {"r_slices": [], "t_slices": [], "rt_slices": [], "r_cuts": [[], []], "t_cuts": [[], []], "rt_cuts": [[], [], [], []]},
            f"theta_{theta_ranges[0]}": {"r_slices": [], "t_slices": [], "rt_slices": [], "r_cuts": [[], []], "t_cuts": [[], []], "rt_cuts": [[], [], [], []]},
            f"theta_{theta_ranges[1]}": {"r_slices": [], "t_slices": [], "rt_slices": [], "r_cuts": [[], []], "t_cuts": [[], []], "rt_cuts": [[], [], [], []]},
            f"theta_{theta_ranges[2]}": {"r_slices": [], "t_slices": [], "rt_slices": [], "r_cuts": [[], []], "t_cuts": [[], []], "rt_cuts": [[], [], [], []]},
            f"theta_{theta_ranges[3]}": {"r_slices": [], "t_slices": [], "rt_slices": [], "r_cuts": [[], []], "t_cuts": [[], []], "rt_cuts": [[], [], [], []]}
        }
        plots2D = {
            "rsp": [],
            "trec": []
        }

        for root_dir, sub_dirs, files in walk(f"{root_path}/Plots/{primary}/{energy}"):

            dir_name = root_dir.split("/")[-1]
            theta_range = root_dir.split("/")[-2]

            if "1D" in root_dir and "theta_cuts" not in root_dir and "slices" in root_dir:
                plots1D["theta_all"][dir_name] = [join(root_dir, file) for file in natsorted(files)]
            elif "1D" in root_dir and "theta_cuts" in root_dir and "slices" in root_dir: 
                plots1D[f"theta_{theta_range}"][dir_name] = [join(root_dir, file) for file in natsorted(files)]
            elif "1D" in root_dir and "theta_cuts" not in root_dir and "cuts" in root_dir and "rt_cuts" not in root_dir: 
                plots1D["theta_all"][f"{dir_name}_g"] = [join(root_dir, file) for file in natsorted(files) if "_g" in file]
                plots1D["theta_all"][f"{dir_name}_l"] = [join(root_dir, file) for file in natsorted(files) if "_l" in file]
            elif "1D" in root_dir and "theta_cuts" in root_dir and ("r_cuts" in root_dir or "/t_cuts" in root_dir): 
                plots1D[f"theta_{theta_range}"][f"{dir_name}_g"] = [join(root_dir, file) for file in natsorted(files) if "_g" in file]
                plots1D[f"theta_{theta_range}"][f"{dir_name}_l"] = [join(root_dir, file) for file in natsorted(files) if "_l" in file]
            elif "1D" in root_dir and "theta_cuts" not in root_dir and "rt_cuts" in root_dir: 
                plots1D["theta_all"][f"{dir_name}_gg"] = [join(root_dir, file) for file in natsorted(files) if "rsp_g" in file and "trec_g" in file]
                plots1D["theta_all"][f"{dir_name}_gl"] = [join(root_dir, file) for file in natsorted(files) if "rsp_g" in file and "trec_l" in file]
                plots1D["theta_all"][f"{dir_name}_lg"] = [join(root_dir, file) for file in natsorted(files) if "rsp_l" in file and "trec_g" in file]
                plots1D["theta_all"][f"{dir_name}_ll"] = [join(root_dir, file) for file in natsorted(files) if "rsp_l" in file and "trec_l" in file]
            elif "1D" in root_dir and "theta_cuts" in root_dir and "rt_cuts" in root_dir: 
                plots1D[f"theta_{theta_range}"][f"{dir_name}_gg"] = [join(root_dir, file) for file in natsorted(files) if "rsp_g" in file and "trec_g" in file]
                plots1D[f"theta_{theta_range}"][f"{dir_name}_gl"] = [join(root_dir, file) for file in natsorted(files) if "rsp_g" in file and "trec_l" in file]
                plots1D[f"theta_{theta_range}"][f"{dir_name}_lg"] = [join(root_dir, file) for file in natsorted(files) if "rsp_l" in file and "trec_g" in file]
                plots1D[f"theta_{theta_range}"][f"{dir_name}_ll"] = [join(root_dir, file) for file in natsorted(files) if "rsp_l" in file and "trec_l" in file]
            elif "2D" in root_dir:
                plots2D["rsp"] = [join(root_dir, file) for file in natsorted(files) if "rsp" in file]
                plots2D["trec"] = [join(root_dir, file) for file in natsorted(files) if "trec" in file]

        with open(f"{root_path}/HTML/{primary}/{energy}_rslices.html", "w") as file:

            file.write("<h1>r<sub>sp</sub> slices of &#177; 50 m</h1>\n")  

            file.write("<h2>All &Theta;:</h2>\n")  

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")        
            for plot in plots1D["theta_all"]["r_slices"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("</table>\n")

            for theta_range in theta_ranges:

                file.write(f"<h2>&Theta; &#8712; ({theta_range.split('_')[0]}&deg;, {theta_range.split('_')[1]}&deg;):</h2>\n")  

                file.write("<table border=1cellspacing=0>\n")
                file.write("<tr>\n")
                for plot in plots1D[f"theta_{theta_range}"]["r_slices"]: 
                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")
                file.write("</tr>\n")  
                file.write("</table>\n")

        with open(f"{root_path}/HTML/{primary}/{energy}_tslices.html", "w") as file:

            file.write("<h1>t<sub>rec</sub> slices of &#177; 10 ns</h1>\n")  

            file.write("<h2>All &Theta;:</h2>\n")  

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")        
            for plot in plots1D["theta_all"]["t_slices"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("</table>\n")

            for theta_range in theta_ranges:

                file.write(f"<h2>&Theta; &#8712; ({theta_range.split('_')[0]}&deg;, {theta_range.split('_')[1]}&deg;):</h2>\n")  

                file.write("<table border=1cellspacing=0>\n")
                file.write("<tr>\n")
                for plot in plots1D[f"theta_{theta_range}"]["t_slices"]: 
                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")
                file.write("</tr>\n")  
                file.write("</table>\n")

        with open(f"{root_path}/HTML/{primary}/{energy}_rtslices.html", "w") as file:

            file.write("<h1>r<sub>sp</sub> slices of &#177; 50 m + t<sub>rec</sub> slices of &#177; 10 ns</h1>\n") 

            file.write("<h2>All &Theta;:</h2>\n")  

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")        
            for i, plot in enumerate(plots1D["theta_all"]["rt_slices"], start = 1): 

                file.write(f"<td><img src={plot} width=500 height=350></td>\n")

                if i % 11 == 0: #and i != len(plots1D["theta_all"]["rt_cuts"]) - 1:
                    file.write("</tr>\n")
                    file.write("<tr>\n")

            file.write("</tr>\n")  
            file.write("</table>\n")

            for theta_range in theta_ranges:

                file.write(f"<h2>&Theta; &#8712; ({theta_range.split('_')[0]}&deg;, {theta_range.split('_')[1]}&deg;):</h2>\n")  

                file.write("<table border=1cellspacing=0>\n")
                file.write("<tr>\n")        
                for i, plot in enumerate(plots1D[f"theta_{theta_range}"]["rt_slices"], start = 1): 

                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")

                    if i % 11 == 0: # and i != len(plots1D[f"theta_{theta_range}"]["rt_cuts"]) - 1:
                        file.write("</tr>\n")
                        file.write("<tr>\n")

                file.write("</tr>\n")  
                file.write("</table>\n")

        with open(f"{root_path}/HTML/{primary}/{energy}_rcuts.html", "w") as file:

            file.write("<h1>r<sub>sp</sub> cuts</h1>\n")

            file.write("<h2>All &Theta;:</h2>\n")  

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")        
            for plot in plots1D["theta_all"][f"r_cuts_g"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("<tr>\n")        
            for plot in plots1D["theta_all"][f"r_cuts_l"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n") 
            file.write("</table>\n")

            for theta_range in theta_ranges:

                file.write(f"<h2>&Theta; &#8712; ({theta_range.split('_')[0]}&deg;, {theta_range.split('_')[1]}&deg;):</h2>\n")  

                file.write("<table border=1cellspacing=0>\n")
                file.write("<tr>\n")
                for plot in plots1D[f"theta_{theta_range}"][f"r_cuts_g"]: 
                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")
                file.write("</tr>\n")  
                file.write("<tr>\n")
                for plot in plots1D[f"theta_{theta_range}"][f"r_cuts_l"]: 
                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")
                file.write("</tr>\n") 
                file.write("</table>\n")

        with open(f"{root_path}/HTML/{primary}/{energy}_tcuts.html", "w") as file:

            file.write("<h1>r<sub>sp</sub> cuts</h1>\n")

            file.write("<h2>All &Theta;:</h2>\n") 

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")        
            for plot in plots1D["theta_all"][f"t_cuts_g"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("<tr>\n")        
            for plot in plots1D["theta_all"][f"t_cuts_l"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n") 
            file.write("</table>\n")

            for theta_range in theta_ranges:

                file.write(f"<h2>&Theta; &#8712; ({theta_range.split('_')[0]}&deg;, {theta_range.split('_')[1]}&deg;):</h2>\n")  

                file.write("<table border=1cellspacing=0>\n")
                file.write("<tr>\n")
                for plot in plots1D[f"theta_{theta_range}"][f"t_cuts_g"]: 
                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")
                file.write("</tr>\n")  
                file.write("<tr>\n")
                for plot in plots1D[f"theta_{theta_range}"][f"t_cuts_l"]: 
                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")
                file.write("</tr>\n") 
                file.write("</table>\n")

        for opt in ["_gg", "_gl", "_lg", "_ll"]:

            with open(f"{root_path}/HTML/{primary}/{energy}_rtcuts{opt}.html", "w") as file:

                file.write("<h1>r<sub>sp</sub> + t<sub>rec</sub> cuts</h1>\n")

                file.write("<h2>All &Theta;:</h2>\n") 

                file.write("<table border=1cellspacing=0>\n")
                file.write("<tr>\n")        
                for i, plot in enumerate(plots1D["theta_all"][f"rt_cuts{opt}"], start = 1): 

                    file.write(f"<td><img src={plot} width=500 height=350></td>\n")

                    if i != 0 and i % 11 == 0: #and i != len(plots1D["theta_all"]["rt_cuts"]) - 1:
                        file.write("</tr>\n")
                        file.write("<tr>\n")

                file.write("</tr>\n")  
                file.write("</table>\n")

                for theta_range in theta_ranges:

                    file.write(f"<h2>&Theta; &#8712; ({theta_range.split('_')[0]}&deg;, {theta_range.split('_')[1]}&deg;):</h2>\n")  

                    file.write("<table border=1cellspacing=0>\n")
                    file.write("<tr>\n")        
                    for i, plot in enumerate(plots1D[f"theta_{theta_range}"][f"rt_cuts{opt}"], start = 1): 

                        file.write(f"<td><img src={plot} width=500 height=350></td>\n")

                        if i != 0 and i % 11 == 0: # and i != len(plots1D[f"theta_{theta_range}"]["rt_cuts"]) - 1:
                            file.write("</tr>\n")
                            file.write("<tr>\n")

                    file.write("</tr>\n")  
                    file.write("</table>\n")

        with open(f"{root_path}/HTML/{primary}/{energy}_rtcuts.html", "w") as file:

            file.write(f'<h1>CORSIKA simulations (2018), log(E/GeV) {"&#8712; (5.0, 7.9)" if energy == "all" else f"= {energy}"} - r<sub>sp</sub> + t<sub>rec</sub> cuts</h1>\n')

            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rtcuts_gg.html">r<sub>sp</sub> &gt; cut & t<sub>rec</sub> &gt; cut</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rtcuts_gl.html">r<sub>sp</sub> &gt; cut & t<sub>rec</sub> &lt; cut</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rtcuts_lg.html">r<sub>sp</sub> &lt; cut & t<sub>rec</sub> &gt; cut</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rtcuts_ll.html">r<sub>sp</sub> &lt; cut & t<sub>rec</sub> &lt; cut</a></p>\n')

        with open(f"{root_path}/HTML/{primary}/{energy}_2D.html", "w") as file:

            file.write("<h1>2D histograms of tank signals vs r<sub>sp</sub> and t<sub>rec</sub></h1>\n")  
            file.write("<h2>Tank signals vs r<sub>sp</sub>:</h2>\n") 
            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")        
            for plot in plots2D["rsp"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")
            file.write("</table>\n")
            file.write("<h2>Tank signals vs t<sub>rec</sub>:</h2>\n") 
            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")
            for plot in plots2D["trec"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("</table>\n")

        with open(f"{root_path}/HTML/{primary}/{energy}.html", "w") as file:

            file.write(f'<h1>CORSIKA simulations (2018), log(E/GeV) {"&#8712; (5.0, 7.9)" if energy == "all" else f"= {energy}"} - Component Pulses: &mu; & EM</h1>\n')
            
            file.write(f"<h2>Zenith angle distribution (left) + Uncut tank signal distribution (right):</h2>\n")

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")
            for plot in plots1D["misc"]: file.write(f"<td><img src={plot} width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("</table>\n")

            file.write(f"<h2>Tank signal distributions with cuts:</h2>\n")

            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rslices.html">r<sub>sp</sub> slices</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rcuts.html">r<sub>sp</sub> cuts</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_tslices.html">t<sub>rec</sub> slices</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_tcuts.html">t<sub>rec</sub> cuts</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rtslices.html">r<sub>sp</sub> + t<sub>rec</sub> slices</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_rtcuts.html">r<sub>sp</sub> + t<sub>rec</sub> cuts</a></p>\n')
            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/{primary}/{energy}_2D.html">2D histograms</a></p>\n')

            file.write("<h2>Definitions:</h2>\n")
            file.write("<h3>r<sub>sp</sub>: distance from the shower core in shower plane coordinates</h3>\n")
            file.write("<ul>\n")
            file.write("<li>r<sub>sp</sub> = &radic;(x<sub>sp</sub><sup>2</sup> + y<sub>sp</sub><sup>2</sup>)</li>\n")
            file.write("<li>x<sub>sp</sub> = (x - x<sub>core</sub>) &middot; cos(&theta;) &middot; cos(&phi;) + (y - y<sub>core</sub>) &middot; cos(&theta;) &middot; sin(&phi;)</li>\n")
            file.write("<li>y<sub>sp</sub> = - (x - x<sub>core</sub>) &middot; sin(&phi;) + (y - y<sub>core</sub>) &middot; cos(&phi;)</li>\n")
            file.write("</ul>\n")
            file.write("<h3>t<sub>rec</sub>: time with respect to the shower core in shower plane coordinates</h3>\n")
            file.write("<ul>\n")
            file.write("<li>t<sub>rec</sub> = t<sub>abs</sub> - t<sub>core</sub> + &Delta;/c</li>\n")
            file.write("<li>&Delta; = r<sub>sp</sub> &middot; tan(&theta;) &middot; cos(&zeta;)</li>\n")
            file.write("<li>&zeta; = atan2(y<sub>sp</sub>, x<sub>sp</sub>)</li>\n")
            file.write("</ul>\n")
            file.write("<h3>Figure of Merit: Measure of EM and muon separation (S = signal, N = number of particles)</h3>\n")
            file.write("<ul>\n")
            file.write("<li>FoM = f<sub>&mu;</sub> + (1 - f<sub>&mu;</sub>) &middot; &Delta;<sub>peaks</sub>\n")
            file.write('<li>&Delta;<sub>peaks</sub> = |&mu;<sub>S<sub>EM</sub></sub> - &mu;<sub>S<sub>&mu;</sub></sub>| / &radic;(&sigma;<sub>S<sub>EM</sub></sub><sup>2</sup> + &sigma;<sub>S<sub>&mu;</sub></sub><sup>2</sup>)\n')
            file.write('<li>f<sub>&mu;</sub> = N<sub>&mu;</sub> / (N<sub>&mu;</sub> + N<sub>EM</sub>)\n')
            file.write("</ul>\n")
            file.write("<h3>Overlap: How much the &mu; distribution overlaps with the EM distribution near the 1 VEM peak (S = signal, N = number of particles, N<sub>i</sub> = number of particles in i-th bin)</h3>\n")
            file.write("<ul>\n")
            file.write("<li>Overlap = &sum;min(N<sub>i, &mu;</sub>, N<sub>i, EM</sub>)/N<sub>&mu;</sub> for those i for which log<sub>10</sub>S &#8712; (2, 2.5) PE\n")
            file.write("</ul>\n")

            file.write("<table border=1cellspacing=0>\n")
            file.write("<tr>\n")
            file.write(f"<td><img src={root_path}/Plots/MPD_Geometry.png width=500 height=350></td>\n")
            file.write(f"<td><img src={root_path}/Geometry.png width=500 height=350></td>\n")
            file.write("</tr>\n")  
            file.write("</table>\n")

with open(f"{root_path}/HTML/Signal_Plots.html", "w") as file:

        file.write("<h1>CORSIKA simulations (2018) - Component Pulses: &mu; & EM</h1>\n")

        file.write("<h2>Proton, Sibyll 2.3d (dataset 22570)</h2>\n")

        for energy in energies:

            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/p/{energy}.html">log(E/GeV) {"&#8712; (5.0, 7.9)" if energy == "all" else f"= {energy}"}</a></p>\n')

        file.write("<h2>Iron, Sibyll 2.3d (dataset 22586)</h2>\n")

        for energy in energies:

            file.write(f'<p><a href="https://convey.icecube.wisc.edu{root_path}/HTML/Fe/{energy}.html">log(E/GeV) {"&#8712; (5.0, 7.9)" if energy == "all" else f"= {energy}"}</a></p>\n')

print(f"https://convey.icecube.wisc.edu{root_path}/HTML/Signal_Plots.html")

