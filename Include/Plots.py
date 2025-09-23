import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

from Parameters_Constants import *
from Functions import Compute_1D_Profile, Compute_2D_Profile, _fGH, _fUSP, _fSkewGauss, _fParabola, _fSkewParab

# -----------------------------------------------------------
# Matplotlib
# -----------------------------------------------------------

def Hist_1D(x_var, legend_label, color, x_label, save_path, xlim = None, ylim = None, no_bins = 50, title = False, weights = False, logY = False, text_box = False, y_label = False):

    text_box = False

    if xlim:
        minimum = xlim[0]
        maximum = xlim[1]
    else:
        minimum = np.min(x_var)
        maximum = np.max(x_var)

    x_bins = np.arange(minimum, maximum + (maximum - minimum)/no_bins, (maximum - minimum)/no_bins)

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weights = np.ones(len(x_var))

    fig, ax = plt.subplots()
    ax.hist(x_var, bins = x_bins, color = color, edgecolor = color, histtype = "stepfilled", alpha = 0.5, weights = weights, label = legend_label)
    if xlim: ax.set_xlim(xlim[0], xlim[1])
    if ylim: ax.set_ylim(ylim[0], ylim[1])
    if logY: ax.set_yscale("log")
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label) if y_label else ax.set_ylabel("# entries")
    if title: ax.set_title(title, fontweight = "bold")
    legend = ax.legend(loc = "upper right")

    if text_box:

        fig.canvas.draw()  
        bbox = legend.get_window_extent()
        bbox_data = ax.transAxes.inverted().transform(bbox.p0)
        text_x = bbox_data[0]
        text_y = bbox_data[1] - 0.05
        props = dict(boxstyle = "round", facecolor = "wheat", alpha = 0.5)
        
        ax.text(text_x, text_y, text_box, transform = ax.transAxes, fontsize = 10, bbox = props)

    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Hist_1D_Superimposed(x_vars, legend_labels, colors, linestyles, x_label, save_path, xlim = None, ylim = None, no_bins = 50, title = False, weights = False, logY = False, fill = True, text_box = False, y_label = False):

    text_box = False

    if xlim:
        minimum = xlim[0]
        maximum = xlim[1]
    else:
        minimum = np.min([np.min(x_var) for x_var in x_vars])
        maximum = np.max([np.max(x_var) for x_var in x_vars])

    x_bins = np.arange(minimum, maximum + (maximum - minimum)/no_bins, (maximum - minimum)/no_bins)

    htype = "stepfilled" if fill else "step"

    fig, ax = plt.subplots()

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)):

        for x_var, legend_label, color, ls in zip(x_vars, legend_labels, colors, linestyles):

            ax.hist(x_var, bins = x_bins, color = color, edgecolor = color, linestyle = ls, histtype = htype, alpha = 0.5, label = legend_label)

    else:

        for x_var, legend_label, color, ls, weight in zip(x_vars, legend_labels, colors, linestyles, weights):

            ax.hist(x_var, bins = x_bins, color = color, edgecolor = color, linestyle = ls, histtype = htype, alpha = 0.5, weights = weight, label = legend_label)

    if xlim: ax.set_xlim(xlim[0], xlim[1])
    if ylim: ax.set_ylim(ylim[0], ylim[1])
    if logY: ax.set_yscale("log")
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label) if y_label else ax.set_ylabel("# entries")
    if title: ax.set_title(title, fontweight = "bold")
    legend = ax.legend(loc = "upper right")
    if text_box:

        fig.canvas.draw()  
        bbox = legend.get_window_extent()
        bbox_data = ax.transAxes.inverted().transform(bbox.p0)
        text_x = bbox_data[0]
        text_y = bbox_data[1] - 0.05
        props = dict(boxstyle = "round", facecolor = "wheat", alpha = 0.5)

        ax.text(text_x, text_y, text_box, transform = ax.transAxes, fontsize = 10, bbox = props)
    
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Hist_1D_Superimposed_WithFits(
    x_vars, legend_labels, colors, linestyles, x_label,
    models,          
    fit_dicts, save_path,
    xlim=None, ylim=None, no_bins=50, title=False,
    weights=False, logY=False, fill=True, lower_index=1,
    box_margin=0.02, y_label=False
):
    if xlim:
        minimum, maximum = xlim
    else:
        minimum = np.min([np.min(x_var) for x_var in x_vars])
        maximum = np.max([np.max(x_var) for x_var in x_vars])

    step = (maximum - minimum) / no_bins if no_bins > 0 else (maximum - minimum)
    x_bins = np.arange(minimum, maximum + step, step)

    htype = "stepfilled" if fill else "step"
    fig, ax = plt.subplots()

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)):
        for x_var, legend_label, color, ls in zip(x_vars, legend_labels, colors, linestyles):
            ax.hist(
                x_var, bins=x_bins, color=color, edgecolor=color, linestyle=ls,
                linewidth=0.8, histtype=htype, alpha=0.35, label=legend_label
            )
    else:
        for x_var, legend_label, color, ls, weight in zip(x_vars, legend_labels, colors, linestyles, weights):
            ax.hist(
                x_var, bins=x_bins, color=color, edgecolor=color, linestyle=ls,
                linewidth=0.8, histtype=htype, alpha=0.35, weights=weight, label=legend_label
            )

    def _model_func_from_fit(fit):
        m = str(fit.get("model", "")).upper()
        if m == "GH":  return _fGH
        if m == "USP": return _fUSP
        if m == "SG":  return _fSkewGauss
        if m == "P":   return _fParabola
        if m == "SP":  return _fSkewParab

    for (fit, c, lab) in zip(fit_dicts, colors, legend_labels):
        if not fit:
            continue
        lo, hi = fit.get("xrange", (minimum, maximum))
        if xlim:
            lo, hi = max(lo, xlim[0]), min(hi, xlim[1])
        if not (hi > lo):
            continue

        func = _model_func_from_fit(fit)
        params = fit.get("params", None)
        status = str(fit.get("status", "ok")).lower()

        can_plot = (
            func is not None and
            isinstance(params, (list, tuple, np.ndarray)) and
            np.all(np.isfinite(np.asarray(params)))
        )

        if can_plot and status != "fallback":
            x_fit = np.linspace(lo, hi, 400)
            try:
                y_fit = func(x_fit, *params)
                ax.plot(
                    x_fit, y_fit, linestyle="-", linewidth=2.0, color=c, alpha=1.0,
                    label=f"Fit ({fit.get('model','?')}, {lab})"
                )
            except Exception:
                pass

    if xlim: ax.set_xlim(*xlim)
    if ylim: ax.set_ylim(*ylim)
    if logY: ax.set_yscale("log")
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label if y_label else "# entries")
    if title: ax.set_title(title, fontweight="bold")
    legend = ax.legend(loc="upper right")

    show_idxs = []
    if 0 <= lower_index < len(fit_dicts):
        show_idxs.append(lower_index)
    upper_candidate = 0 if lower_index != 0 else (1 if len(fit_dicts) > 1 else None)
    if upper_candidate is not None and 0 <= upper_candidate < len(fit_dicts):
        show_idxs.append(upper_candidate)
    show_idxs = list(dict.fromkeys(show_idxs))[:2]

    boxes = []
    for k, idx in enumerate(show_idxs):
        fit = fit_dicts[idx]
        if not fit:
            continue
        c   = colors[idx]
        lab = legend_labels[idx]

        xm = fit.get("Xmumax", np.nan)
        xm_err = fit.get("xm_err", np.nan)
        chi2 = fit.get("chi2", np.nan)
        ndof = fit.get("ndof", 0)
        status = str(fit.get("status", "ok")).lower()

        if np.isfinite(chi2) and ndof > 0:
            rchi2_str = f"{(chi2 / ndof):.2f}"
        else:
            rchi2_str = "—"

        xm_line = rf"$X_{{\max}}^{{\mu}}$ = {xm:.1f} [g/cm$^2$]"
        if np.isfinite(xm_err):
            xm_line += f" ± {xm_err:.1f}"

        status_tag = " (fallback)" if status == "fallback" else ""
        model_tag = f"{fit.get('model','')}"
        model_tag = f" [{model_tag}]" if model_tag else ""

        text = (
            f"{lab}{status_tag}{model_tag}\n"
            f"{xm_line}\n"
            r"$\chi^2/\mathrm{ndof}$" + f" = {rchi2_str}"
        )

        if k == 0:
            xy = (0.98, 0.02)
            va = "bottom"
        else:
            fig.canvas.draw()
            prev = boxes[-1]
            p1 = prev.get_window_extent(renderer=fig.canvas.get_renderer()).p1
            _, prev_top = ax.transAxes.inverted().transform(p1)
            xy = (0.98, prev_top + box_margin)
            va = "bottom"

        t = ax.text(
            xy[0], xy[1], text,
            transform=ax.transAxes,
            fontsize=10,
            color=c,
            ha="right", va=va,
            bbox=dict(boxstyle="round", facecolor=c, alpha=0.15, edgecolor=c, linewidth=1.5)
        )
        boxes.append(t)

    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Hist_1D_Superimposed_WithKDE(x_vars, legend_labels, colors, linestyles, x_label, kde_dicts, save_path, xlim = None, ylim = None, no_bins = 50, title = False, weights = False, logY = False, fill = True, lower_index = 1, box_margin = 0.02, y_label = False):
    
    #text_box = False

    if xlim:
        minimum, maximum = xlim
    else:
        minimum = np.min([np.min(x_var) for x_var in x_vars])
        maximum = np.max([np.max(x_var) for x_var in x_vars])

    x_bins = np.arange(minimum, maximum + (maximum - minimum) / no_bins, (maximum - minimum) / no_bins)

    htype = "stepfilled" if fill else "step"

    fig, ax = plt.subplots()

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)):

        for x_var, legend_label, color, ls, kde_dict in zip(x_vars, legend_labels, colors, linestyles, kde_dicts):

            ax.hist(x_var, bins = x_bins, density = True, color = color, edgecolor = color, linestyle = ls, linewidth = 0.8, histtype = htype, alpha = 0.35, label = legend_label)
            ax.plot(kde_dict["x"], kde_dict["pdf"], linewidth = 1.0, color = color, linestyle = ls, label = f"{legend_label}" + r" KDE ($X_{\max}^{\mu}$ = " + rf"{kde_dict['Xmumax']:.1f} g/cm$^2$)")
            ax.axvline(kde_dict["Xmumax"], linestyle = "--", color = color, linewidth = 1.2, alpha = 0.8)
    else:

        for x_var, legend_label, color, ls, weight, kde_dict in zip(x_vars, legend_labels, colors, linestyles, weights, kde_dicts):

            ax.hist(x_var, bins = x_bins, density = True, color = color, edgecolor = color, linestyle = ls, linewidth = 0.8, histtype = htype, alpha = 0.35, weights = weight, label = legend_label)
            ax.plot(kde_dict["x"], kde_dict["pdf"], linewidth = 1.0, color = color, linestyle = ls, label = f"{legend_label}" + r" KDE ($X_{\max}^{\mu}$ = " + rf"{kde_dict['Xmumax']:.1f} g/cm$^2$)")
            ax.axvline(kde_dict["Xmumax"], linestyle = "--", color = color, linewidth = 1.2, alpha = 0.8)

    if xlim: ax.set_xlim(xlim)
    if ylim: ax.set_ylim(ylim)
    if logY: ax.set_yscale("log")

    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label if y_label else "Density [A.U.]")
    if title: ax.set_title(title, fontweight = "bold")

    ax.legend(loc = "upper right")
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Hist_2D(x_var, y_var, x_label, y_label, save_path, xlim = None, ylim = None, no_bins_x = 50, no_bins_y = 50, weights = False, logZ = False, cb_label = False):

    if xlim:
        minimum_x = xlim[0]
        maximum_x = xlim[1]
    else:
        minimum_x = np.min(x_var)
        maximum_x = np.max(x_var)

    if ylim:
        minimum_y = ylim[0]
        maximum_y = ylim[1]
    else:
        minimum_y = np.min(y_var)
        maximum_y = np.max(y_var)

    x_bins = np.arange(minimum_x, maximum_x + (maximum_x - minimum_x)/no_bins_x, (maximum_x - minimum_x)/no_bins_x)
    y_bins = np.arange(minimum_y, maximum_y + (maximum_y - minimum_y)/no_bins_y, (maximum_y - minimum_y)/no_bins_y)

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weights = np.ones(len(x_var))

    zscale = "log" if logZ else "linear"

    fig, ax = plt.subplots()
    h = ax.hist2d(x_var, y_var, bins = (x_bins, y_bins), norm = zscale, weights = weights)
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    cb = fig.colorbar(h[3], ax = ax)
    cb.set_label(cb_label) if cb_label else cb.set_label("# entries")
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Profile_1D(x_var, y_var, legend_label, color, x_label, y_label, save_path, xlim = None, ylim = None, no_bins = 50, weights = False, error_option = "se"):

    if xlim:
        minimum = xlim[0]
        maximum = xlim[1]
    else:
        minimum = np.min(x_var)
        maximum = np.max(x_var)

    x_bins = np.arange(minimum, maximum + (maximum - minimum)/no_bins, (maximum - minimum)/no_bins)

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weights = np.ones(len(x_var))

    x, y, y_err = Compute_1D_Profile(x_var, y_var, x_bins, weights, error_option)

    fig, ax = plt.subplots()
    ax.errorbar(x, y, y_err, ecolor = color, color = color, markerfacecolor = color, markeredgecolor = color, markersize = 4, fmt = "o", label = legend_label)
    if xlim: ax.set_xlim(xlim[0], xlim[1])
    if ylim: ax.set_ylim(ylim[0], ylim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.legend()
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Profile_1D_with_Relative_Errors(x_var, y_vars, legend_labels, colors, x_label, y_labels, save_path, xlim = None, ylims = None, no_bins = 50, weights = False, error_option = "se"):

    if xlim:
        minimum = xlim[0]
        maximum = xlim[1]
    else:
        minimum = np.min(x_var)
        maximum = np.max(x_var)

    x_bins = np.arange(minimum, maximum + (maximum - minimum)/no_bins, (maximum - minimum)/no_bins)

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weights = np.ones(len(x_var))

    x, y, y_err = Compute_1D_Profile(x_var, y_vars[0], x_bins, weights, error_option)
    x, y_rel, y_rel_err = Compute_1D_Profile(x_var, y_vars[1], x_bins, weights, error_option)

    fig, (ax1, ax2) = plt.subplots(2, 1, sharex = True, gridspec_kw = {'height_ratios': [3, 1]}, constrained_layout = True)

    ax1.errorbar(x, y, y_err, ecolor = colors[0], color = colors[0], markerfacecolor = colors[0], markeredgecolor = colors[0], markersize = 4, fmt = "o", label = legend_labels[0])
    ax2.errorbar(x, y_rel, y_rel_err, ecolor = colors[1], color = colors[1], markerfacecolor = colors[1], markeredgecolor = colors[1], markersize = 4, fmt = "o", label = legend_labels[1])
    ax2.axhline(0.0, color = "black", linestyle = "--")

    ax1.tick_params(axis = "x", which = "both", labelbottom = False, length = 0)
    ax1.spines["bottom"].set_visible(False)

    for i, ax in enumerate([ax1, ax2]):

        if xlim: ax.set_xlim(xlim[0], xlim[1])
        if ylims: ax.set_ylim(ylims[i][0], ylims[i][1])
        ax.set_ylabel(y_labels[i])

    ax2.set_xlabel(x_label)
    fig.savefig(save_path, bbox_inches = "tight")
    plt.close(fig)

def Profile_1D_STD_with_Relative_Errors(x_var, y_vars, legend_labels, colors, x_label, y_labels, save_path, xlim = None, ylims = None, no_bins = 50, weights = False):

    if xlim:
        minimum = xlim[0]
        maximum = xlim[1]
    else:
        minimum = np.min(x_var)
        maximum = np.max(x_var)

    x_bins = np.arange(minimum, maximum + (maximum - minimum)/no_bins, (maximum - minimum)/no_bins)

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weights = np.ones(len(x_var))

    x, _, y = Compute_1D_Profile(x_var, y_vars[0], x_bins, weights, "std")
    x, _, y_err = Compute_1D_Profile(x_var, y_vars[0], x_bins, weights, "se_std")
    x, _, y_rel = Compute_1D_Profile(x_var, y_vars[1], x_bins, weights, "std")
    x, _, y_rel_err = Compute_1D_Profile(x_var, y_vars[1], x_bins, weights, "se_std")

    fig, (ax1, ax2) = plt.subplots(2, 1, sharex = True, gridspec_kw = {'height_ratios': [3, 1]}, constrained_layout = True)

    ax1.errorbar(x, y, y_err, ecolor = colors[0], color = colors[0], markerfacecolor = colors[0], markeredgecolor = colors[0], markersize = 4, fmt = "o", label = legend_labels[0])
    ax2.errorbar(x, y_rel, y_rel_err, ecolor = colors[1], color = colors[1], markerfacecolor = colors[1], markeredgecolor = colors[1], markersize = 4, fmt = "o", label = legend_labels[1])
    ax2.axhline(0.0, color = "black", linestyle = "--")

    ax1.tick_params(axis = "x", which = "both", labelbottom = False, length = 0)
    ax1.spines["bottom"].set_visible(False)

    for i, ax in enumerate([ax1, ax2]):

        if xlim: ax.set_xlim(xlim[0], xlim[1])
        if ylims: ax.set_ylim(ylims[i][0], ylims[i][1])
        ax.set_ylabel(y_labels[i])

    ax2.set_xlabel(x_label)
    fig.savefig(save_path, bbox_inches = "tight")
    plt.close(fig)

def Profile_1D_Superimposed(x_vars, y_vars, legend_labels, colors, x_label, y_label, save_path, xlim = None, ylim = None, no_bins = 50, weights = False, error_option = "se"):

    if xlim:
        minimum = xlim[0]
        maximum = xlim[1]
    else:
        minimum = np.min([np.min(x_var) for x_var in x_vars])
        maximum = np.max([np.max(x_var) for x_var in x_vars])

    x_bins = np.arange(minimum, maximum + (maximum - minimum)/no_bins, (maximum - minimum)/no_bins)

    fig, ax = plt.subplots()

    for i, (x_var, y_var, legend_label, color) in enumerate(zip(x_vars, y_vars, legend_labels, colors)):

        if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weight = np.ones(len(x_var))
        else: weight = weights[i]

        x, y, y_err = Compute_1D_Profile(x_var, y_var, x_bins, weight, error_option)

        ax.errorbar(x, y, y_err, ecolor = color, color = color, markerfacecolor = color, markeredgecolor = color, markersize = 4, fmt = "o", label = legend_label)

    if xlim: ax.set_xlim(xlim[0], xlim[1])
    if ylim: ax.set_ylim(ylim[0], ylim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.legend()
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

def Profile_2D(x_var, y_var, z_var, x_label, y_label, z_label, save_path, xlim = None, ylim = None, z_lim = None, no_bins_x = 50, no_bins_y = 50, weights = False, logZ = False, title = False):

    if xlim:
        minimum_x = xlim[0]
        maximum_x = xlim[1]
    else:
        minimum_x = np.min(x_var)
        maximum_x = np.max(x_var)

    if ylim:
        minimum_y = ylim[0]
        maximum_y = ylim[1]
    else:
        minimum_y = np.min(y_var)
        maximum_y = np.max(y_var)

    if z_lim:
        minimum_z = z_lim[0]
        maximum_z = z_lim[1]
    else:
        minimum_z = np.min(z_var)
        maximum_z = np.max(z_var)

    x_bins = np.arange(minimum_x, maximum_x + (maximum_x - minimum_x)/no_bins_x, (maximum_x - minimum_x)/no_bins_x)
    y_bins = np.arange(minimum_y, maximum_y + (maximum_y - minimum_y)/no_bins_y, (maximum_y - minimum_y)/no_bins_y)

    if not (isinstance(weights, np.ndarray) or isinstance(weights, list)): weights = np.ones(len(x_var))

    x, y, z = Compute_2D_Profile(x_var, y_var, z_var, x_bins, y_bins, weights)

    zscale = "log" if logZ else "linear"

    fig, ax = plt.subplots()
    h = ax.hist2d(x, y, bins = (x_bins, y_bins), weights = z, vmin = minimum_z, vmax = maximum_z, cmin = -1e9, norm = zscale)
    if xlim: ax.set_xlim(xlim[0], xlim[1])
    if ylim: ax.set_ylim(ylim[0], ylim[1])
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    cbar = fig.colorbar(h[3], ax = ax)
    cbar.set_label(z_label)
    if title: ax.set_title(title, fontweight = "bold")
    plt.tight_layout()
    fig.savefig(save_path)
    plt.close(fig)

