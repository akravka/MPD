#!/usr/bin/python

from os import walk
from os.path import join, exists
from shutil import rmtree, copytree

from datetime import datetime

import numpy as np

# from icecube import dataclasses

# from pathlib import Path
# import tables
# import simweights

# from I3Tray import I3Tray
# from icecube import hdfwriter, simclasses

import matplotlib as mlp
import matplotlib.pyplot as plt
# import seaborn as sns


def List_of_Files(path_to_files, runs = False, n_directory = False, n_total = False):

    if n_directory and n_total: return "Set a value to EITHER n_directory OR n_total (not both)!"

    list_of_files = []
    i = 0

    for root_dir, sub_dirs, files in walk(path_to_files):

        if not runs: pass 
        elif isinstance(runs, str): 

            if runs not in root_dir: continue 

        elif isinstance(runs, list):

            if all([x not in root_dir for x in runs]): continue

        else: print("Need a string or a list!")

        for file in sorted(files):

            list_of_files.append(join(root_dir, file))
            i += 1

            if n_directory:

                if i == n_directory: i = 0; break

            elif n_total:

                if i == n_total: return sorted(list_of_files)

    if not list_of_files: return "No files found!"
    else: return sorted(list_of_files)


def Book_Sim_Files(input_files_dir, file, output_files_dir):

    input_files_dir_path = Path(input_files_dir)
    input_files = sorted(str(f) for f in input_files_dir_path.glob(file))

    tray = I3Tray()
    tray.Add("I3Reader", FileNameList = input_files)
    tray.Add(
        hdfwriter.I3HDFWriter,
        SubEventStreams = ["IceTopSplit", ""],
        keys = ['I3TopInjectorInfo', 'I3EventHeader', 'IceTopHLCSeedRTPulses', 'IceTopLaputopSeededSelectedHLC', 'IceTopLaputopSeededSelectedSLC', 'LaputopParams', 'OfflineIceTopHLCTankPulses', 'OfflineIceTopSLCTankPulses', 'QFilterMask'],
        output = f"{output_files_dir}/{file[:-7]}.hdf5"
    )

    tray.Execute()


def Get_Frame_ID(run, event):

    frame_id = run*100 + event

    return frame_id


def Get_Weights(file_path):


    file_obj = tables.open_file(file_path, "r")
    weighter = simweights.IceTopWeighter(file_obj)

    flux = simweights.GaisserH4a_IT()
    weights = weighter.get_weights(flux)

    return weights


def Timestamp(i3Time, unit = "s"):

    i3Time_string_array = str(i3Time).split(".")

    i3Time_string_seconds = i3Time_string_array[0]
    timestamp_seconds = int(datetime.timestamp(datetime.strptime(i3Time_string_seconds, "%Y-%m-%d %H:%M:%S")))

    fractions_string_array = i3Time_string_array[1].split(",")

    if unit == "s": remainder = 0
    elif unit == "ms": remainder = int(fractions_string_array[0])
    elif unit == "us": remainder = int(f"{fractions_string_array[0]}{fractions_string_array[1]}")
    elif unit == "ns": remainder = int(f"{fractions_string_array[0]}{fractions_string_array[1]}{fractions_string_array[2]}")

    return timestamp_seconds, remainder


def Calculate_Bin_Errors(data, bins, weights):

    h, edges = np.histogram(data, bins = bins, weights = weights)

    weights = np.array(weights)

    errors = []

    data = np.array(data)
    edges = np.array(edges)

    for left_edge, right_edge in zip(edges[:-1], edges[1:]):

        #indices = np.where((data >= left_edge) & (data < right_edge))[0]
        #indices = np.array([i[0] for i in np.argwhere((data >= left_edge) & (data < right_edge))])
        indices = [i for i, val in enumerate(data) if (val >= left_edge) and (val < right_edge)]

        if not indices: errors.append(0)
        else:
            w = weights[indices]
            w2 = np.power(w, 2)
            sumw2 = np.sum(w2)
            bin_error = np.sqrt(sumw2)
            errors.append(bin_error) 

    return errors

def Calculate_Hist_Ratio_and_Errors(data1, bins1, weights1, data2, bins2, weights2):

    h1, edges1 = np.histogram(data1, bins = bins1, weights = weights1)
    h2, edges2 = np.histogram(data2, bins = bins2, weights = weights2)

    h1_errors = Calculate_Bin_Errors(data1, bins1, weights1)
    h2_errors = Calculate_Bin_Errors(data2, bins2, weights2)

    h1_rel_norm_errors = np.divide(h1_errors, np.sum(h1)*h1, where = (h1 != 0))
    h2_rel_norm_errors = np.divide(h2_errors, np.sum(h2)*h2, where = (h2 != 0))


    hr_rel_norm_errors = np.sqrt(h1_rel_norm_errors**2 + h2_rel_norm_errors**2)

    h1_norm = h1/np.sum(h1)
    h2_norm = h2/np.sum(h2)

    hr = np.divide(h1_norm, h2_norm, where = (h2_norm != 0))

    hr_norm_errors = hr*hr_rel_norm_errors

    bincenters = (edges1[1:] + edges1[:-1])/2

    return bincenters, hr, hr_norm_errors



def Compute_Profile(x, y, x_bins, weights, error_option):
    
    x_bin_centers = []
    y_xbin_weighted_avgs = []
    y_xbin_weighted_errs = []

    for x1, x2 in zip(x_bins[:-1], x_bins[1:]):
    
        y_xbin = y[np.logical_and(x >= x1, x < x2)]
        weights_xbin = weights[np.logical_and(x >= x1, x < x2)]
        
        if len(y_xbin) > 0:

            x_bin_center = (x1 + x2)/2
            y_xbin_weighted_avg = np.average(y_xbin, weights = weights_xbin)

            if error_option == "std" or error_option == "se":

                y_xbin_weighted_var = np.average((y_xbin - y_xbin_weighted_avg)**2, weights = weights_xbin) # weighted variance
                y_xbin_weighted_std = np.sqrt(y_xbin_weighted_var) # weighted standard deviation

                if error_option == "std": y_xbin_weighted_err = y_xbin_weighted_std
                else: y_xbin_weighted_err = y_xbin_weighted_std/np.sqrt(np.sum(weights_xbin)) # weighted standard error

            elif error_option == "mean_error": y_xbin_weighted_err = np.std(y_xbin)*np.sqrt(np.sum(np.power(weights_xbin, 2))) # weighted error of the mean
            
            elif error_option == "bin_error": y_xbin_weighted_err = np.sqrt(np.sum(np.power(weights_xbin, 2)))


            x_bin_centers.append(x_bin_center)
            y_xbin_weighted_avgs.append(y_xbin_weighted_avg)
            y_xbin_weighted_errs.append(y_xbin_weighted_err)


    x_bin_centers = np.array(x_bin_centers)
    y_xbin_weighted_avgs = np.array(y_xbin_weighted_avgs)
    y_xbin_weighted_errs = np.array(y_xbin_weighted_errs)


    return x_bin_centers, y_xbin_weighted_avgs, y_xbin_weighted_errs


def Copy_and_Overwrite(from_path, to_path):
    
    if exists(to_path): rmtree(to_path)
    copytree(from_path, to_path)


def Distance_from_Shower_Axis(x, x_c, y, y_c, n_x, n_y):

    abs_x_sq = np.power((x - x_c), 2) + np.power((y - y_c), 2)

    n_prod_x = n_x * (x - x_c) + n_y * (y - y_c)

    return np.sqrt(abs_x_sq - np.power(n_prod_x, 2))

def Shower_Front_Shape(R):

    a = 0.0004823
    b = 19.41
    sigma = 83.5

    delta_t = (a*(R**2)) + (b*(1 - np.exp(-(R**2)/(2*(sigma**2)))))

    return delta_t

def Time_Model(t_0, x, x_c, y, y_c, n_x, n_y):

    c = 0.299792458

    dot_product = (x - x_c)*n_x + (y - y_c)*n_y

    R = Distance_from_Shower_Axis(x, x_c, y, y_c, n_x, n_y)

    delta_t = Shower_Front_Shape(R)

    t = t_0 + dot_product/c + delta_t

    return t


def Hist_1D(x_var, legend_label, x_label, save_path, x_lim = None, y_lim = None, no_bins = 50, weights = None):

    if x_lim:
        minimum = x_lim[0]
        maximum = x_lim[1]
    else:
        minimum = np.min(x_var)
        maximum = np.max(x_var)

    if not weights: weights = [1 for _ in range(len(x_var))]

    fig, ax = plt.subplots()
    ax.hist(x_var, bins = np.arange(minimum, maximum, (maximum - minimum)/no_bins), weights = weights, label = legend_label)
    #ax.set_yscale("log")
    if x_lim: ax.set_xlim(x_lim[0], x_lim[1])
    if y_lim: ax.set_ylim(y_lim[0], y_lim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel("# entries")
    ax.legend()
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Hist_1D_Superimposed(x_vars, legend_labels, x_label, save_path, x_lim = None, y_lim = None, no_bins = 50):

    if x_lim:
        minimum = x_lim[0]
        maximum = x_lim[1]
    else:
        minimum = np.min([np.min(x_var) for x_var in x_vars])
        maximum = np.max([np.max(x_var) for x_var in x_vars])


    fig, ax = plt.subplots()

    for x_var, legend_label in zip(x_vars, legend_labels):

        if legend_label == "signal": color, h_type = "orange", "stepfilled"
        elif legend_label == "bkg": color, h_type = "C0", "stepfilled"
        elif legend_label == "all": color, h_type = "red", "step"
        else: color, h_type = "green", "stepfilled"

        ax.hist(x_var, bins = np.arange(minimum, maximum, (maximum - minimum)/no_bins), color = color, edgecolor = color, histtype = h_type, alpha = 0.9, label = legend_label)

    ax.set_yscale("log")
    if x_lim: ax.set_xlim(x_lim[0], x_lim[1])
    if y_lim: ax.set_ylim(y_lim[0], y_lim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel("# entries")
    ax.legend()
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)


def Hist_2D(x_var, y_var, x_label, y_label, save_path, x_lim = None, y_lim = None, no_bins_x = 50, no_bins_y = 50):

    if x_lim:
        minimum_x = x_lim[0]
        maximum_x = x_lim[1]
    else:
        minimum_x = np.min(x_var)
        maximum_x = np.max(x_var)

    if y_lim:
        minimum_y = y_lim[0]
        maximum_y = y_lim[1]
    else:
        minimum_y = np.min(y_var)
        maximum_y = np.max(y_var)

    fig, ax = plt.subplots()
    h = ax.hist2d(x_var, y_var, bins = (np.arange(minimum_x, maximum_x, (maximum_x - minimum_x)/no_bins_x), np.arange(minimum_y, maximum_y, (maximum_y - minimum_y)/no_bins_y)), norm = mlp.colors.LogNorm())
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    fig.colorbar(h[3], ax = ax)
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)


def Profile(x_var, y_var, legend_label, x_label, y_label, save_path, x_lim = None, y_lim = None, no_bins = 50):

    if x_lim:
        minimum = x_lim[0]
        maximum = x_lim[1]
    else:
        minimum = np.min(x_var)
        maximum = np.max(x_var)

    fig, ax = plt.subplots()
    sns.regplot(x = x_var, y = y_var, x_bins = np.arange(minimum, maximum, (maximum - minimum)/no_bins), fit_reg = None, marker = "_", scatter_kws = {"color": "blue", "s": 40}, label = legend_label)
    if x_lim: ax.set_xlim(x_lim[0], x_lim[1])
    if y_lim: ax.set_ylim(y_lim[0], y_lim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.legend()
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)


def Profile_Superimposed(x_vars, y_vars, legend_labels, x_label, y_label, save_path, x_lim = None, y_lim = None, no_bins = 50):

    if x_lim:
        minimum_x = x_lim[0]
        maximum_x = x_lim[1]
    else:
        minimum_x = np.min([np.min(x_var) for x_var in x_vars])
        maximum_x = np.max([np.max(x_var) for x_var in x_vars])

    if y_lim:
        minimum_y = y_lim[0]
        maximum_y = y_lim[1]
    else:
        minimum_y = np.min([np.min(y_var) for y_var in y_vars])
        maximum_y = np.max([np.max(y_var) for y_var in y_vars])


    fig, ax = plt.subplots()

    for x_var, y_var, legend_label in zip(x_vars, y_vars, legend_labels):

        if legend_label == "signal": color = "orange"
        elif legend_label == "bkg": color = "blue"
        elif legend_label == "all": color = "red"
        else: color = "green"

        sns.regplot(x = x_var, y = y_var, x_bins = np.arange(minimum_x, maximum_x, (maximum_x - minimum_x)/no_bins), fit_reg = None, marker = "_", scatter_kws = {"color": color, "s": 40}, label = legend_label)
 
    if x_lim: ax.set_xlim(x_lim[0], x_lim[1])
    if y_lim: ax.set_ylim(y_lim[0], y_lim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.legend()
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)


def Compute_2D_Profile(x, y, z, x_bins, y_bins):
    
    x_bin_centers = []
    y_bin_centers = []
    z_avgs = []

    for x1, x2 in zip(x_bins[:-1], x_bins[1:]):

        for y1, y2 in zip(y_bins[:-1], y_bins[1:]):

            x_bin_center = (x1 + x2)/2
            y_bin_center = (y1 + y2)/2

            x_bin_centers.append(x_bin_center)
            y_bin_centers.append(y_bin_center)

            z_xybin = z[np.logical_and(np.logical_and(x >= x1, x < x2), np.logical_and(y >= y1, y < y2))]

            if len(z_xybin) > 0: z_avgs.append(np.mean(z_xybin))
            else: z_avgs.append(-1e10)
    
    return x_bin_centers, y_bin_centers, z_avgs


def Profile_2D(x_var, y_var, z_var, x_label, y_label, z_label, save_path, x_lim = None, y_lim = None, z_lim = None, no_bins_x = 50, no_bins_y = 50):

    if x_lim:
        minimum_x = x_lim[0]
        maximum_x = x_lim[1]
    else:
        minimum_x = np.min(x_var)
        maximum_x = np.max(x_var)

    if y_lim:
        minimum_y = y_lim[0]
        maximum_y = y_lim[1]
    else:
        minimum_y = np.min(y_var)
        maximum_y = np.max(y_var)

    if z_lim:
        minimum_z = z_lim[0]
        maximum_z = z_lim[1]
    else:
        minimum_z = np.min(z_var)
        maximum_z = np.max(z_var)

    x_bins = np.arange(minimum_x, maximum_x, (maximum_x - minimum_x)/no_bins_x)
    y_bins = np.arange(minimum_y, maximum_y, (maximum_y - minimum_y)/no_bins_y)

    x, y, z = Compute_2D_Profile(x_var, y_var, z_var, x_bins, y_bins)

    fig, ax = plt.subplots()
    h = ax.hist2d(x, y, bins = (x_bins, y_bins), weights = z, vmin = minimum_z, vmax = maximum_z, cmin = -1e9)#, norm = mlp.colors.LogNorm())
    if x_lim: ax.set_xlim(x_lim[0], x_lim[1])
    if y_lim: ax.set_ylim(y_lim[0], y_lim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    cbar = fig.colorbar(h[3], ax = ax, label = z_label)
    cbar.set_label(z_label)#, rotation=270)
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)