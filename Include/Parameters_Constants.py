import numpy as np
import polars as pl
import lightgbm as LGBM

c = 0.299792458             # Speed of light [m/ns]
m = 0.105568                # Muon mass [GeV]

rho_air = 0.001225          # Average density of air [g/cm^3]

a = 0.0018                  # Average muon ionization losses [GeV/(g/cm^2)]
rho_soil = 2.4              # Average density of soil at PAO [g/cm^3]
AMIGA_depth = 230           # Distance below ground where AMIGA detectors are placed [cm]

obs_level = 2840            # Ground level at IceCube [m]
atm_boundaries = [          # Height where the atmospheric parameters change [cm]
    -100000,
    760000,
    2200000,
    4040000,
    10000000
]
atm_parameters = [          # Parameters of the GDAS atmosphere
    [-69.725899, 1111.699951, 766099.0],
    [-2.797810, 1128.640015, 641716.0],
    [0.262692, 1413.979980, 588082.0],
    [-0.000084, 587.687988, 693300.0],
    [0.002077, 1.0, 5430320128.0]
]

def Create_Features_Target(model_name, base_features, base_target = False):

    zenith_angle = base_features[0]
    azimuth_angle = base_features[1]
    polar_angle = base_features[2]
    radial_distance = base_features[3]
    delta = base_features[4]
    arrival_time = base_features[5]
    charge = base_features[6]

    features = []

    if model_name == "v1":
        features.append(pl.DataFrame(
            {
                "f0": 1/np.cos(zenith_angle),
                "f1": np.cos(polar_angle),
                "f2": radial_distance,
                "f3": arrival_time,            
                "f4": arrival_time/radial_distance,
                "f5": np.log10(radial_distance),
                "f6": np.log10(radial_distance)/np.log10(arrival_time)
            }
        ))
    elif model_name == "v2":
        features.append(pl.DataFrame(
            {
                "f0": np.log10(radial_distance)/np.log10(arrival_time),
                "f1": (1/radial_distance)*(-np.sqrt(arrival_time)),
                "f2": (-np.cos(polar_angle)),
                "f3": (-(1/np.cos(zenith_angle)))*radial_distance,
            }
        ))
    elif model_name == "fair_ha":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": radial_distance*(-delta**2),
                "f3": (-(1/radial_distance))*(-(1/delta**2)),
                "f4": (1/np.sqrt(radial_distance))*(-delta),
            }
        ))
    elif model_name == "fair_haks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (1/np.cos(zenith_angle))*(1/arrival_time**2),
                "f4": (-(1/np.log10(radial_distance))),
                "f5": (-(1/np.sqrt(radial_distance))),
            }
        ))
    elif model_name == "fair_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.sqrt(radial_distance)))+(-np.exp(-delta)),
                "f3": (-(1/np.sin(zenith_angle)))*(-(1/np.sqrt(arrival_time))),
            }
        ))
    elif model_name == "fair_hawks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.log10(radial_distance))),
                "f3": (-np.log10(arrival_time)),
                "f4": radial_distance**2+(1/delta**2),
                "f5": (-(1/np.sqrt(arrival_time))),
                "f6": (-(1/radial_distance**2)),
            }
        ))
    elif model_name == "fair_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(arrival_time),
                "f3": (1/radial_distance**2),
            }
        ))
    elif model_name == "fair_m":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/radial_distance**2),
                "f3": (-(1/radial_distance)),
            }
        ))
    elif model_name == "fair_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (-(1/np.sin(zenith_angle))),
                "f5": (1/arrival_time),
                "f6": np.cos(polar_angle)*np.log10(arrival_time),
                "f7": np.cos(zenith_angle),
                "f8": np.sqrt(radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": (-(1/np.cos(zenith_angle))),
                "f4": (-(1/np.sin(zenith_angle))),
                "f5": (1/arrival_time),
                "f6": (1/np.log10(radial_distance)),
                "f7": np.sqrt(radial_distance),
            }
        ))
    elif model_name == "fair_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.sqrt(radial_distance)),
                "f3": (-np.sqrt(arrival_time)),
                "f4": (-np.sqrt(radial_distance)),
                "f5": (1/np.cos(zenith_angle))*radial_distance**2,
            }
        ))
    elif model_name == "fair_wks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.log10(radial_distance)),
                "f3": (-(1/np.exp(-arrival_time))),
            }
        ))
    elif model_name == "gamma_ha":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (-radial_distance)+(1/delta),
                "f3": (1/np.log10(radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
                "f3": (-radial_distance)+(1/delta),
                "f4": (1/radial_distance),
                "f5": np.sin(azimuth_angle)*(-(1/arrival_time**2)),
                "f6": (1/np.cos(azimuth_angle))*(1/np.exp(-arrival_time)),
            }
        ))
    elif model_name == "gamma_haks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(arrival_time),
                "f3": (1/arrival_time),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(arrival_time),
                "f3": (1/arrival_time),
            }
        ))
    elif model_name == "gamma_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": np.log10(arrival_time),
                "f2": (1/np.cos(polar_angle))*(-(1/arrival_time**2)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(arrival_time),
            }
        ))
    elif model_name == "gamma_hawks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.sqrt(arrival_time)),
                "f3": radial_distance**2,
                "f4": (-(1/np.sqrt(arrival_time))),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.sqrt(arrival_time)),
                "f3": (-(1/np.sqrt(arrival_time))),
            }
        ))
    elif model_name == "gamma_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/arrival_time**2)),
                "f3": (-(1/radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": (-(1/arrival_time**2)),
                "f4": np.sqrt(radial_distance),
                "f5": (-np.sin(zenith_angle))*(-np.log10(arrival_time)),
                "f6": (-(1/radial_distance)),
            }
        ))
    elif model_name == "gamma_m":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.sqrt(radial_distance)+(1/delta),
                "f3": (1/radial_distance),
                "f4": (-(1/np.log10(radial_distance))),
                "f5": (-(1/np.exp(-arrival_time))),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.sqrt(radial_distance)+(1/delta),
                "f3": (1/radial_distance),
                "f4": (-(1/np.log10(radial_distance))),
                "f5": (-(1/np.exp(-arrival_time))),
            }
        ))
    elif model_name == "gamma_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (-np.sin(zenith_angle))*(1/arrival_time),
                "f5": (1/np.cos(zenith_angle)),
                "f6": np.log10(arrival_time),
            }
        ))
    elif model_name == "gamma_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.sqrt(radial_distance))+(1/np.log10(delta)),
                "f3": radial_distance+(-(1/delta**2)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": radial_distance+(-(1/delta**2)),
                "f4": (-(1/np.cos(polar_angle)))*(1/np.log10(arrival_time)),
            }
        ))
    elif model_name == "gamma_wks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": np.log10(arrival_time),
                "f2": (-(1/np.exp(-arrival_time))),
                "f3": (-np.tan(polar_angle))*(1/np.sqrt(arrival_time)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/radial_distance**2))*np.log10(delta),
                "f3": np.log10(arrival_time),
                "f4": (-(1/np.exp(-arrival_time))),
            }
        ))
    elif model_name == "huber_ha":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-radial_distance)*(-(1/delta**2)),
                "f3": (-(1/np.cos(polar_angle)))*(-(1/np.sqrt(arrival_time))),
                "f4": np.sqrt(radial_distance),
                "f5": (-np.cos(polar_angle)),
                "f6": np.exp(-arrival_time),
                "f7": (-(1/arrival_time**2)),
            }
        ))
    elif model_name == "huber_haks":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (1/radial_distance),
                "f5": (-np.cos(zenith_angle))*np.sqrt(arrival_time),
                "f6": (-(1/np.tan(zenith_angle)))*(1/charge**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": (1/radial_distance),
                "f4": (-np.cos(zenith_angle))*np.sqrt(arrival_time),
                "f5": (-(1/np.tan(zenith_angle)))*(1/charge**2),
            }
        ))
    elif model_name == "huber_haw":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": np.log10(arrival_time),
                "f4": (-radial_distance)+(-delta),
            }
        ))
    elif model_name == "huber_hawks":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": arrival_time,
                "f2": charge,
                "f3": radial_distance**2,
                "f4": (-radial_distance),
                "f5": (1/arrival_time**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": radial_distance**2,
                "f3": (-radial_distance**2),
                "f4": (-radial_distance),
                "f5": (1/arrival_time**2),
                "f6": (-(1/radial_distance**2)),
            }
        ))
    elif model_name == "huber_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (1/np.sin(zenith_angle))*(-(1/radial_distance)),
                "f4": (1/np.sqrt(radial_distance)),
            }
        ))
    elif model_name == "huber_m":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/radial_distance**2),
                "f3": (-np.cos(zenith_angle))*(-(1/radial_distance)),
            }
        ))
    elif model_name == "huber_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (1/np.sin(zenith_angle)),
                "f5": (-radial_distance),
                "f6": (-np.tan(zenith_angle))*arrival_time,
                "f7": (-radial_distance)+(-(1/delta)),
            }
        ))
    elif model_name == "huber_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/radial_distance)+(1/delta**2),
                "f3": np.cos(zenith_angle)*(1/radial_distance),
            }
        ))
    elif model_name == "huber_wks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
                "f3": (-radial_distance**2)*(1/delta**2),
                "f4": (-np.cos(zenith_angle))*(-np.exp(-arrival_time)),
                "f5": (-(1/delta**2)),
                "f6": (-np.cos(zenith_angle))*(1/arrival_time),
            }
        ))
    elif model_name == "mae_ha":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.log10(arrival_time)),
                "f3": (1/radial_distance**2)*np.sqrt(delta),
                "f4": (-radial_distance**2)+delta,
            }
        ))
    elif model_name == "mae_haks":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": polar_angle,
                "f2": radial_distance,
                "f3": arrival_time,
                "f4": charge,
                "f5": (-(1/np.cos(polar_angle)))*(1/np.log10(arrival_time)),
                "f6": (1/np.sin(polar_angle)),
            }
        ))
    elif model_name == "mae_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.cos(zenith_angle))*(-arrival_time),
                "f3": (-(1/np.sqrt(radial_distance))),
            }
        ))
    elif model_name == "mae_hawks":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": (-np.log10(arrival_time)),
                "f2": (-np.sqrt(radial_distance)),
                "f3": (1/radial_distance**2),
            }
        ))
    elif model_name == "mae_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.cos(polar_angle))*arrival_time,
                "f3": (-np.log10(radial_distance)),
            }
        ))
    elif model_name == "mae_m":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/radial_distance),
            }
        ))
    elif model_name == "mae_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": np.log10(arrival_time),
                "f5": (1/arrival_time),
                "f6": np.log10(radial_distance),
            }
        ))
    elif model_name == "mae_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.log10(radial_distance))),
                "f3": (1/radial_distance),
                "f4": radial_distance**2+(-(1/np.sqrt(delta))),
                "f5": (1/np.log10(radial_distance)),
            }
        ))
    elif model_name == "mae_wks":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": (-(1/np.log10(arrival_time))),
                "f2": (-(1/np.cos(zenith_angle)))*(-(1/radial_distance**2)),
                "f3": (-radial_distance),
                "f4": np.log10(arrival_time),
            }
        ))
    elif model_name == "mape_ha":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (1/np.sqrt(arrival_time)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (1/radial_distance),
                "f5": (1/np.sqrt(arrival_time)),
            }
        ))
    elif model_name == "mape_haks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.cos(zenith_angle)*arrival_time,
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": np.cos(zenith_angle)*arrival_time,
                "f4": (-(1/np.log10(radial_distance))),
            }
        ))
    elif model_name == "mape_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-arrival_time**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (1/radial_distance**2),
                "f5": (-arrival_time**2),
            }
        ))
    elif model_name == "mape_hawks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.sqrt(arrival_time)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (1/np.sin(zenith_angle)),
                "f4": (1/np.log10(radial_distance)),
                "f5": (-np.sqrt(arrival_time)),
            }
        ))
    elif model_name == "mape_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/radial_distance**2),
                "f3": (-np.cos(zenith_angle))*(1/radial_distance),
                "f4": np.log10(radial_distance),
                "f5": (-charge),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (-np.cos(zenith_angle))*(1/radial_distance),
                "f3": (-charge),
            }
        ))
    elif model_name == "mape_m":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": charge,
                "f2": (-np.cos(polar_angle))*(-arrival_time**2),
                "f3": (-(1/arrival_time**2)),
                "f4": (-radial_distance**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-np.cos(polar_angle))*(-arrival_time**2),
                "f4": (-(1/arrival_time**2)),
                "f5": (-radial_distance**2),
            }
        ))
    elif model_name == "mape_s":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (1/radial_distance),
                "f3": (1/np.cos(zenith_angle))*(-radial_distance**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (1/radial_distance),
                "f3": (1/np.cos(zenith_angle))*(-radial_distance**2),
            }
        ))
    elif model_name == "mape_wks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.sin(zenith_angle)*np.log10(arrival_time),
                "f3": np.log10(radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (1/np.tan(zenith_angle))*(-np.sqrt(charge)),
                "f5": (-np.sqrt(charge)),
                "f6": (-np.sin(zenith_angle)),
                "f7": np.sin(zenith_angle)*np.log10(arrival_time),
                "f8": np.log10(radial_distance),
            }
        ))
    elif model_name == "mse_ha":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": charge,
                "f2": np.cos(zenith_angle),
                "f3": (-np.log10(arrival_time)),
                "f4": radial_distance**2,
            }
        ))
    elif model_name == "mse_haks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-np.tan(zenith_angle))*radial_distance**2,
                "f4": (1/np.log10(radial_distance)),
            }
        ))
    elif model_name == "mse_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.sin(zenith_angle)*np.sqrt(arrival_time),
                "f3": (-radial_distance)*(-np.log10(delta)),
            }
        ))
    elif model_name == "mse_hawks":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (-arrival_time**2),
                "f3": (-np.sqrt(radial_distance)),
                "f4": (-np.cos(zenith_angle))*(-(1/radial_distance)),
            }
        ))
    elif model_name == "mse_ks":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (1/arrival_time**2),
                "f3": (1/np.log10(radial_distance)),
                "f4": (-(1/np.tan(zenith_angle)))*arrival_time,
            }
        ))
    elif model_name == "mse_m":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": np.cos(zenith_angle)*(-(1/radial_distance**2)),
                "f2": (-radial_distance**2),
            }
        ))
    elif model_name == "mse_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (-(1/np.log10(arrival_time))),
                "f5": (-(1/np.log10(radial_distance))),
                "f6": (-np.tan(zenith_angle)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": (-(1/np.log10(arrival_time))),
                "f4": (-(1/np.log10(radial_distance))),
                "f5": (-np.tan(zenith_angle)),
            }
        ))
    elif model_name == "mse_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.cos(zenith_angle)*(-(1/np.sqrt(arrival_time))),
                "f3": (-(1/radial_distance**2)),
            }
        ))
    elif model_name == "mse_wks":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": np.sqrt(radial_distance),
            }
        ))
    elif model_name == "poisson_ha":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
                "f3": np.cos(polar_angle)*(-arrival_time),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
                "f3": np.cos(polar_angle)*(-arrival_time),
            }
        ))
    elif model_name == "poisson_haks":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": np.log10(radial_distance),
                "f5": (1/radial_distance),
                "f6": (-np.sqrt(radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
                "f3": (1/radial_distance),
            }
        ))
    elif model_name == "poisson_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-(1/np.cos(zenith_angle)))*(-(1/np.sqrt(arrival_time))),
                "f4": (-(1/radial_distance)),
                "f5": (-radial_distance**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-(1/np.cos(zenith_angle)))*(-(1/np.sqrt(arrival_time))),
                "f4": (-(1/radial_distance)),
                "f5": (-radial_distance**2),
            }
        ))
    elif model_name == "poisson_hawks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.sqrt(arrival_time)),
                "f3": np.sqrt(radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.sqrt(arrival_time)),
                "f3": np.sqrt(radial_distance),
                "f4": np.cos(zenith_angle)*np.sqrt(arrival_time),
            }
        ))
    elif model_name == "poisson_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.sqrt(radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.sqrt(radial_distance),
            }
        ))
    elif model_name == "poisson_m":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.log10(radial_distance))),
                "f3": (-np.sqrt(arrival_time)),
                "f4": (1/radial_distance**2),
                "f5": (1/np.sqrt(radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.log10(radial_distance))),
                "f3": (-np.sqrt(arrival_time)),
                "f4": (1/radial_distance**2),
                "f5": (1/np.sqrt(radial_distance)),
            }
        ))
    elif model_name == "poisson_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (-(1/np.sin(zenith_angle)))*(-np.log10(arrival_time)),
                "f5": (1/np.tan(zenith_angle)),
                "f6": (-np.log10(radial_distance)),
                "f7": (-(1/arrival_time)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.sin(zenith_angle)))*(-np.log10(arrival_time)),
                "f3": (1/np.tan(zenith_angle)),
                "f4": (1/np.log10(radial_distance)),
            }
        ))
    elif model_name == "poisson_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.cos(polar_angle)))*(1/np.log10(arrival_time)),
                "f3": (-(1/radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.cos(polar_angle)))*(1/np.log10(arrival_time)),
                "f3": (-(1/radial_distance)),
            }
        ))
    elif model_name == "poisson_wks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.log10(radial_distance)),
                "f3": (-np.sqrt(radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.log10(radial_distance)),
                "f3": (-np.sqrt(radial_distance)),
            }
        ))
    elif model_name == "quantile_ha":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.cos(zenith_angle),
                "f3": (-np.log10(radial_distance)),
                "f4": (1/charge**2),
                "f5": (-arrival_time),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.log10(radial_distance)),
                "f3": (-arrival_time),
            }
        ))
    elif model_name == "quantile_haks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-np.log10(radial_distance)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/arrival_time)),
                "f3": (-np.log10(radial_distance)),
            }
        ))
    elif model_name == "quantile_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (1/np.sqrt(arrival_time)),
                "f4": np.log10(arrival_time),
                "f5": (-(1/np.cos(zenith_angle))),
                "f6": (-(1/np.log10(radial_distance))),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.sqrt(arrival_time)),
                "f3": np.log10(arrival_time),
                "f4": (-(1/np.log10(radial_distance))),
            }
        ))
    elif model_name == "quantile_hawks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": arrival_time**2,
                "f4": (-(1/np.sin(zenith_angle)))*(1/radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": arrival_time**2,
                "f3": (-(1/np.sin(zenith_angle)))*(1/radial_distance),
            }
        ))
    elif model_name == "quantile_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/radial_distance**2),
                "f3": np.cos(zenith_angle)*np.sqrt(arrival_time),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": np.cos(zenith_angle)*np.sqrt(arrival_time),
            }
        ))
    elif model_name == "quantile_m":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (-(1/np.cos(zenith_angle))),
                "f5": (-np.log10(radial_distance)),
                "f6": (1/np.sqrt(arrival_time)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": (-(1/np.cos(zenith_angle))),
                "f4": (-np.log10(radial_distance)),
                "f5": (1/np.sqrt(arrival_time)),
                "f6": (1/radial_distance**2),
            }
        ))
    elif model_name == "quantile_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": (1/np.tan(zenith_angle)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": arrival_time,
                "f2": np.sin(zenith_angle),
                "f3": (1/np.sqrt(arrival_time)),
                "f4": np.tan(zenith_angle),
                "f5": (1/np.tan(zenith_angle)),
                "f6": (1/np.exp(-arrival_time)),
            }
        ))
    elif model_name == "quantile_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-np.log10(radial_distance)),
                "f4": (1/np.tan(zenith_angle))*(-(1/np.sqrt(radial_distance))),
                "f5": (1/arrival_time**2),
                "f6": (-np.sqrt(arrival_time)),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-np.log10(radial_distance)),
                "f3": (1/radial_distance**2),
                "f4": (1/np.tan(zenith_angle))*(-(1/np.sqrt(radial_distance))),
                "f5": (1/arrival_time**2),
            }
        ))
    elif model_name == "quantile_wks":
        features.append(pl.DataFrame(
            {
                "f0": arrival_time,
                "f1": charge,
                "f2": (-np.tan(zenith_angle)),
                "f3": (1/np.sqrt(arrival_time)),
                "f4": (-radial_distance)+(-(1/delta)),
                "f5": radial_distance**2,
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/arrival_time**2)),
                "f3": (1/np.log10(radial_distance)),
                "f4": (1/np.sqrt(arrival_time)),
                "f5": (-radial_distance)+(-(1/delta)),
                "f6": radial_distance**2,
                "f7": (-radial_distance**2),
            }
        ))
    elif model_name == "tweedie_ha":
        features.append(pl.DataFrame(
            {
                "f0": polar_angle,
                "f1": radial_distance,
                "f2": charge,
                "f3": (-(1/np.cos(polar_angle)))*np.sqrt(arrival_time),
                "f4": (-(1/radial_distance**2))*(-(1/delta)),
                "f5": (-(1/np.sin(polar_angle)))*(-radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-(1/np.cos(polar_angle)))*np.sqrt(arrival_time),
                "f3": (-radial_distance**2)*delta,
            }
        ))
    elif model_name == "tweedie_haks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": charge,
                "f3": (-np.sqrt(radial_distance))+(1/np.sqrt(delta)),
            }
        ))
    elif model_name == "tweedie_haw":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.sqrt(radial_distance)),
                "f3": (-(1/np.exp(-arrival_time))),
                "f4": (1/np.cos(zenith_angle))*(-(1/np.exp(-arrival_time))),
            }
        ))
    elif model_name == "tweedie_hawks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": np.log10(radial_distance),
                "f3": (1/np.sqrt(radial_distance)),
            }
        ))
    elif model_name == "tweedie_ks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.tan(zenith_angle)),
                "f3": np.exp(-arrival_time),
                "f4": (-radial_distance**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": np.exp(-arrival_time),
                "f4": (-radial_distance**2),
                "f5": (1/radial_distance**2),
                "f6": (-(1/arrival_time)),
            }
        ))
    elif model_name == "tweedie_m":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-arrival_time),
                "f3": (1/radial_distance),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-arrival_time),
                "f3": (1/radial_distance),
            }
        ))
    elif model_name == "tweedie_s":
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": radial_distance,
                "f2": arrival_time,
                "f3": charge,
                "f4": (-np.sin(zenith_angle)),
                "f5": (1/np.sin(zenith_angle)),
                "f6": (1/np.sqrt(radial_distance)),
            }
        ))
    elif model_name == "tweedie_w":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (-radial_distance**2),
                "f3": (-radial_distance),
                "f4": (-(1/np.log10(radial_distance))),
                "f5": (-(1/np.tan(zenith_angle))),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": zenith_angle,
                "f1": arrival_time,
                "f2": (1/np.cos(zenith_angle)),
                "f3": (-(1/np.tan(zenith_angle))),
            }
        ))
    elif model_name == "tweedie_wks":
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.sqrt(radial_distance)),
                "f3": (1/np.tan(zenith_angle))*(1/radial_distance**2),
                "f4": (-(1/radial_distance)),
                "f5": (1/arrival_time**2),
            }
        ))
        features.append(pl.DataFrame(
            {
                "f0": radial_distance,
                "f1": arrival_time,
                "f2": (1/np.sqrt(radial_distance)),
                "f3": (1/np.tan(zenith_angle))*(1/radial_distance**2),
                "f4": (-(1/np.sqrt(radial_distance))),
                "f5": (1/arrival_time**2),
            }
        ))

    if isinstance(base_target, pl.Series):

        zMUADDI = base_target
        target = pl.DataFrame({
            "zMUADDI": zMUADDI if ("poisson" in model_name or "mape" in model_name or "gamma" in model_name or "tweedie" in model_name) else np.log10(zMUADDI)
        })

        return features, target 

    else: return features

def Initiate_LGBM_Models(model_name):

    gbdt_hyperparameter_space = None
    rf_hyperparameter_space = None

    if "v1" in model_name or "v2" in model_name: 

        gbdt_hyperparameter_space = {'learning_rate': 0.6763175496046162, 'num_leaves': 365, 'max_depth': 17, 'min_child_weight': 2773, 'lambda': 34.430333600915816, 'alpha': 66.29566123428816, 'colsample_bytree': 0.44196794762498465, 'subsample': 0.09044264506602878}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 160} 

    elif model_name == "fair_ha":

        gbdt_hyperparameter_space = {'objective': 'fair', 'max_depth': 10, 'num_leaves': 1351, 'max_bin': 832, 'min_child_weight': 2381, 'reg_lambda': 50.987327280345724, 'reg_alpha': 52.06505696344519, 'colsample_bytree': 0.5894242229409994, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9085315077279592, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.2525333525452733, 'other_rate': 0.5533300042519803}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 850, 'bin_size': 170}

    elif model_name == "fair_haks":

        gbdt_hyperparameter_space = {'objective': 'fair', 'max_depth': 3, 'num_leaves': 1628, 'max_bin': 768, 'min_child_weight': 2690, 'reg_lambda': 2.759411008876226, 'reg_alpha': 46.8191316846926, 'colsample_bytree': 0.9261667734069635, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6261345653009943, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.6675739420935903, 'bagging_freq': 2}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 850, 'bin_size': 170}

    elif model_name == "fair_haw":

        gbdt_hyperparameter_space = {'objective': 'fair', 'max_depth': 12, 'num_leaves': 1524, 'max_bin': 576, 'min_child_weight': 6088, 'reg_lambda': 51.010624155462516, 'reg_alpha': 16.932218656925983, 'colsample_bytree': 0.8014740978523123, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7128283035121339, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.1935567476714749, 'bagging_freq': 2}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 200}

    elif model_name == "fair_hawks":

        rf_hyperparameter_space = {'objective': 'fair', 'max_depth': 10, 'num_leaves': 1091, 'max_bin': 832, 'min_child_weight': 685, 'reg_lambda': 12.505406476653267, 'reg_alpha': 18.43735240443288, 'colsample_bytree': 0.5143008989325722, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 100, 'subsample': 0.15944282457867492, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 190}

        rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)

    elif model_name == "fair_ks":

        rf_hyperparameter_space = {'objective': 'fair', 'max_depth': 19, 'num_leaves': 1801, 'max_bin': 64, 'min_child_weight': 460, 'reg_lambda': 17.93738746037287, 'reg_alpha': 3.4643364402351935, 'colsample_bytree': 0.7976295821696803, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 1000, 'subsample': 0.054323113011844476, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 190}

        rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)

    elif model_name == "fair_m":

        rf_hyperparameter_space = {'objective': 'fair', 'max_depth': 20, 'num_leaves': 324, 'max_bin': 192, 'min_child_weight': 185, 'reg_lambda': 53.379140882137534, 'reg_alpha': 0.6909843950655947, 'colsample_bytree': 0.9730098729749681, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 800, 'subsample': 0.8776955759493253, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

        rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)

    elif model_name == "fair_s":

        gbdt_hyperparameter_space = {'objective': 'fair', 'max_depth': 9, 'num_leaves': 235, 'max_bin': 672, 'min_child_weight': 2886, 'reg_lambda': 37.95071399596127, 'reg_alpha': 34.77734949854417, 'colsample_bytree': 0.4112935431166041, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.0993457676909424, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.6259251060207669, 'other_rate': 0.18358245419148855}

        rf_hyperparameter_space = {'objective': 'fair', 'max_depth': 9, 'num_leaves': 235, 'max_bin': 672, 'min_child_weight': 2886, 'reg_lambda': 37.95071399596127, 'reg_alpha': 34.77734949854417, 'colsample_bytree': 0.4112935431166041, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.3399731359834687, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 180}

    elif model_name == "fair_w":

        rf_hyperparameter_space = {'objective': 'fair', 'max_depth': 11, 'num_leaves': 386, 'max_bin': 544, 'min_child_weight': 4919, 'reg_lambda': 74.60775077765862, 'reg_alpha': 53.73535226547849, 'colsample_bytree': 0.7108748237239437, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 900, 'subsample': 0.47843608680529487, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

        rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)

    elif model_name == "fair_wks":

        rf_hyperparameter_space = {'objective': 'fair', 'max_depth': 14, 'num_leaves': 1375, 'max_bin': 672, 'min_child_weight': 4, 'reg_lambda': 9.590994060926704, 'reg_alpha': 12.573943991116224, 'colsample_bytree': 0.9245205892386132, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 100, 'subsample': 0.04761057480956024, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 190}

        rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)

    elif model_name == "gamma_ha":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 20, 'num_leaves': 1040, 'max_bin': 192, 'min_child_weight': 2361, 'reg_lambda': 1.7473413657628338, 'reg_alpha': 3.4953649726482916, 'colsample_bytree': 0.560065399789508, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.8916996824760651, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.9242900504747601, 'bagging_freq': 4}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 20, 'num_leaves': 1040, 'max_bin': 192, 'min_child_weight': 2361, 'reg_lambda': 1.7473413657628338, 'reg_alpha': 3.4953649726482916, 'colsample_bytree': 0.560065399789508, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 500, 'subsample': 0.9242900504747601, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 90}

    elif model_name == "gamma_haks":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 14, 'num_leaves': 1369, 'max_bin': 160, 'min_child_weight': 8987, 'reg_lambda': 6.462905165877373, 'reg_alpha': 63.56592318281578, 'colsample_bytree': 0.822949261213609, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.06454739245400794, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.6465599417667148, 'other_rate': 0.05509508633336422}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 14, 'num_leaves': 1369, 'max_bin': 160, 'min_child_weight': 8987, 'reg_lambda': 6.462905165877373, 'reg_alpha': 63.56592318281578, 'colsample_bytree': 0.822949261213609, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 100, 'subsample': 0.5055433416504262, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 90}

    elif model_name == "gamma_haw":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 4, 'num_leaves': 338, 'max_bin': 224, 'min_child_weight': 3900, 'reg_lambda': 51.484382967441675, 'reg_alpha': 9.96216904314192, 'colsample_bytree': 0.6719306066166, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.722857610488684, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.5896728241063706, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 4, 'num_leaves': 338, 'max_bin': 224, 'min_child_weight': 3900, 'reg_lambda': 51.484382967441675, 'reg_alpha': 9.96216904314192, 'colsample_bytree': 0.6719306066166, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 900, 'subsample': 0.5896728241063706, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 30}

    elif model_name == "gamma_hawks":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 9, 'num_leaves': 451, 'max_bin': 416, 'min_child_weight': 6411, 'reg_lambda': 59.446851779213674, 'reg_alpha': 12.897561567134648, 'colsample_bytree': 0.47219178222828995, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7700671763261042, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.7413559794683848, 'other_rate': 0.10712693259444653}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 9, 'num_leaves': 451, 'max_bin': 416, 'min_child_weight': 6411, 'reg_lambda': 59.446851779213674, 'reg_alpha': 12.897561567134648, 'colsample_bytree': 0.47219178222828995, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 400, 'subsample': 0.1092006154779693, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 40}

    elif model_name == "gamma_ks":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 17, 'num_leaves': 1262, 'max_bin': 992, 'min_child_weight': 19, 'reg_lambda': 6.693504480019416, 'reg_alpha': 23.249652424224035, 'colsample_bytree': 0.8484213632104045, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9239631579904912, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.7686222603822003, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 17, 'num_leaves': 1262, 'max_bin': 992, 'min_child_weight': 19, 'reg_lambda': 6.693504480019416, 'reg_alpha': 23.249652424224035, 'colsample_bytree': 0.8484213632104045, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 1000, 'subsample': 0.7686222603822003, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 30}

    elif model_name == "gamma_m":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 7, 'num_leaves': 992, 'max_bin': 864, 'min_child_weight': 8488, 'reg_lambda': 21.196859028412756, 'reg_alpha': 3.0895385403440985, 'colsample_bytree': 0.4476841319906931, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.021725255285728096, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.8116662724598439, 'bagging_freq': 5}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 7, 'num_leaves': 992, 'max_bin': 864, 'min_child_weight': 8488, 'reg_lambda': 21.196859028412756, 'reg_alpha': 3.0895385403440985, 'colsample_bytree': 0.4476841319906931, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 500, 'subsample': 0.8116662724598439, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 20}

    elif model_name == "gamma_s":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 16, 'num_leaves': 172, 'max_bin': 800, 'min_child_weight': 4357, 'reg_lambda': 34.81158196507398, 'reg_alpha': 57.828197077696075, 'colsample_bytree': 0.7290165596589798, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.03553315991764328, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.7266684124029454, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 190}

    elif model_name == "gamma_w":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 3, 'num_leaves': 1419, 'max_bin': 512, 'min_child_weight': 2007, 'reg_lambda': 57.92437964459493, 'reg_alpha': 65.53953000869265, 'colsample_bytree': 0.4853997771398777, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9602135465683465, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.65556048706387, 'other_rate': 0.16194491552743662}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 3, 'num_leaves': 1419, 'max_bin': 512, 'min_child_weight': 2007, 'reg_lambda': 57.92437964459493, 'reg_alpha': 65.53953000869265, 'colsample_bytree': 0.4853997771398777, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.25686276083188087, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 30}

    elif model_name == "gamma_wks":

        gbdt_hyperparameter_space = {'objective': 'gamma', 'max_depth': 13, 'num_leaves': 1503, 'max_bin': 288, 'min_child_weight': 1641, 'reg_lambda': 14.699215131308911, 'reg_alpha': 21.55674923614724, 'colsample_bytree': 0.38283676566395375, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.1277139928204249, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.6303985008424775, 'other_rate': 0.14484842352664629}

        rf_hyperparameter_space = {'objective': 'gamma', 'max_depth': 13, 'num_leaves': 1503, 'max_bin': 288, 'min_child_weight': 1641, 'reg_lambda': 14.699215131308911, 'reg_alpha': 21.55674923614724, 'colsample_bytree': 0.38283676566395375, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 500, 'subsample': 0.043943655562657065, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 60}

    elif model_name == "huber_ha":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 11, 'num_leaves': 1156, 'max_bin': 928, 'min_child_weight': 4670, 'reg_lambda': 25.930813915798822, 'reg_alpha': 13.706345133843127, 'colsample_bytree': 0.5667279497971713, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9301152537105123, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.24554721197244178, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 100}

    elif model_name == "huber_haks":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 16, 'num_leaves': 950, 'max_bin': 832, 'min_child_weight': 5700, 'reg_lambda': 24.15518174331209, 'reg_alpha': 47.464573809796605, 'colsample_bytree': 0.4280093559974538, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.234933972123751, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.8112228923995899, 'other_rate': 0.05532704020060972}

        rf_hyperparameter_space = {'objective': 'huber', 'max_depth': 16, 'num_leaves': 950, 'max_bin': 832, 'min_child_weight': 5700, 'reg_lambda': 24.15518174331209, 'reg_alpha': 47.464573809796605, 'colsample_bytree': 0.4280093559974538, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 100, 'subsample': 0.6126174677249547, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "huber_haw":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 4, 'num_leaves': 1279, 'max_bin': 896, 'min_child_weight': 2846, 'reg_lambda': 98.11506725273856, 'reg_alpha': 59.98660616157264, 'colsample_bytree': 0.6031901652994256, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7160547688053417, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.5810214918773295, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 200}

    elif model_name == "huber_hawks":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 16, 'num_leaves': 740, 'max_bin': 704, 'min_child_weight': 2749, 'reg_lambda': 16.99465402569225, 'reg_alpha': 52.74952590091682, 'colsample_bytree': 0.5092777868219281, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.1480132462943072, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.5137808209506327, 'other_rate': 0.45390380542943987}

        rf_hyperparameter_space = {'objective': 'huber', 'max_depth': 16, 'num_leaves': 740, 'max_bin': 704, 'min_child_weight': 2749, 'reg_lambda': 16.99465402569225, 'reg_alpha': 52.74952590091682, 'colsample_bytree': 0.5092777868219281, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 1000, 'subsample': 0.6651036880635465, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "huber_ks":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 16, 'num_leaves': 109, 'max_bin': 576, 'min_child_weight': 4981, 'reg_lambda': 80.79713623065882, 'reg_alpha': 63.60309172128935, 'colsample_bytree': 0.932713565758858, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.8195993833400556, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.000823779806080116, 'other_rate': 0.5163049401021286}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "huber_m":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 18, 'num_leaves': 792, 'max_bin': 800, 'min_child_weight': 7098, 'reg_lambda': 47.38077870398995, 'reg_alpha': 51.255364683554646, 'colsample_bytree': 0.8877708168251797, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6072519439150792, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.19519609442763675, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 190}

    elif model_name == "huber_s":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 6, 'num_leaves': 867, 'max_bin': 384, 'min_child_weight': 376, 'reg_lambda': 64.82714106338858, 'reg_alpha': 6.993276776037447, 'colsample_bytree': 0.8022030275548551, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.01570633314260886, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.6802085152549054, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 200}

    elif model_name == "huber_w":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 3, 'num_leaves': 443, 'max_bin': 864, 'min_child_weight': 6213, 'reg_lambda': 84.19170243392442, 'reg_alpha': 85.9654595237316, 'colsample_bytree': 0.7361593302846924, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.5496949012360735, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.9799645063461162, 'other_rate': 0.0004667113951543762}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "huber_wks":

        gbdt_hyperparameter_space = {'objective': 'huber', 'max_depth': 19, 'num_leaves': 1176, 'max_bin': 736, 'min_child_weight': 8875, 'reg_lambda': 26.030532884775802, 'reg_alpha': 13.477473052914284, 'colsample_bytree': 0.511439991723901, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.37266839391215406, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.5624892835282348, 'bagging_freq': 2}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mae_ha":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 5, 'num_leaves': 1997, 'max_bin': 352, 'min_child_weight': 3922, 'reg_lambda': 53.707644840961635, 'reg_alpha': 16.889382516558367, 'colsample_bytree': 0.5977939097118616, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7719759225939011, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.662426349832993, 'bagging_freq': 2}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 150}

    elif model_name == "mae_haks":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 18, 'num_leaves': 871, 'max_bin': 256, 'min_child_weight': 9432, 'reg_lambda': 66.60119723048432, 'reg_alpha': 99.92823806210444, 'colsample_bytree': 0.42120795857519167, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6850184039516509, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.41640083231460534, 'other_rate': 0.21918709351262947}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mae_haw":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 6, 'num_leaves': 1817, 'max_bin': 512, 'min_child_weight': 5090, 'reg_lambda': 20.750795853343657, 'reg_alpha': 32.37412818930916, 'colsample_bytree': 0.9051368556846004, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.5683359436651872, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.1288613241377335, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mae_hawks":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 19, 'num_leaves': 1109, 'max_bin': 864, 'min_child_weight': 1761, 'reg_lambda': 93.72282383701165, 'reg_alpha': 82.36925342060646, 'colsample_bytree': 0.729523785890026, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9170038395063805, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.9343395463924619, 'bagging_freq': 5}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 100}

    elif model_name == "mae_ks":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 8, 'num_leaves': 621, 'max_bin': 352, 'min_child_weight': 4841, 'reg_lambda': 81.45026870706798, 'reg_alpha': 48.7507492749383, 'colsample_bytree': 0.5067272105555944, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.8576022018027725, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.9821111417773589, 'bagging_freq': 5}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 150}

    elif model_name == "mae_m":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 5, 'num_leaves': 1861, 'max_bin': 800, 'min_child_weight': 1772, 'reg_lambda': 0.11250600686435354, 'reg_alpha': 57.661956975444554, 'colsample_bytree': 0.7636956508302509, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9979374297522599, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.4528767072639261, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 150}

    elif model_name == "mae_s":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 13, 'num_leaves': 1079, 'max_bin': 992, 'min_child_weight': 18, 'reg_lambda': 99.00083720515379, 'reg_alpha': 1.1872138191026096, 'colsample_bytree': 0.9993275417235653, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.009275131391070278, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.8669863029282303, 'other_rate': 0.0697647080088503}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 120}

    elif model_name == "mae_w":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 15, 'num_leaves': 1221, 'max_bin': 320, 'min_child_weight': 4583, 'reg_lambda': 77.75384281641387, 'reg_alpha': 76.8982575438021, 'colsample_bytree': 0.9455260642084857, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9180534661223466, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.7457125871167913, 'other_rate': 0.06909336689487013}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mae_wks":

        gbdt_hyperparameter_space = {'objective': 'mae', 'max_depth': 17, 'num_leaves': 1287, 'max_bin': 608, 'min_child_weight': 2956, 'reg_lambda': 64.34591493622646, 'reg_alpha': 8.945811279178585, 'colsample_bytree': 0.3798238248187258, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7299571622304116, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.7145551977127071, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mape_ha":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 14, 'num_leaves': 1110, 'max_bin': 160, 'min_child_weight': 1229, 'reg_lambda': 82.86914724290223, 'reg_alpha': 0.030738128347532784, 'colsample_bytree': 0.6842619429059268, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.2774101439670963, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.4505689872751413, 'bagging_freq': 5}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 14, 'num_leaves': 1110, 'max_bin': 160, 'min_child_weight': 1229, 'reg_lambda': 82.86914724290223, 'reg_alpha': 0.030738128347532784, 'colsample_bytree': 0.6842619429059268, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 400, 'subsample': 0.4505689872751413, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 850, 'bin_size': 180}

    elif model_name == "mape_haks":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1883, 'max_bin': 416, 'min_child_weight': 5898, 'reg_lambda': 7.285007053541174, 'reg_alpha': 0.5412410470373428, 'colsample_bytree': 0.8018780924036775, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.27256415848986987, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.5291062241037645, 'other_rate': 0.40761236453983085}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1883, 'max_bin': 416, 'min_child_weight': 5898, 'reg_lambda': 7.285007053541174, 'reg_alpha': 0.5412410470373428, 'colsample_bytree': 0.8018780924036775, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.501353177223272, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 20}

    elif model_name == "mape_haw":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 12, 'num_leaves': 93, 'max_bin': 64, 'min_child_weight': 5782, 'reg_lambda': 50.89640195896485, 'reg_alpha': 0.1405116424606715, 'colsample_bytree': 0.46250644360277265, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9616532438941225, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.8578998838003647, 'other_rate': 0.09923120743536745}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 12, 'num_leaves': 93, 'max_bin': 64, 'min_child_weight': 5782, 'reg_lambda': 50.89640195896485, 'reg_alpha': 0.1405116424606715, 'colsample_bytree': 0.46250644360277265, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.9153233404906314, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 850, 'bin_size': 80}

    elif model_name == "mape_hawks":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1253, 'max_bin': 736, 'min_child_weight': 3976, 'reg_lambda': 93.41489938665836, 'reg_alpha': 2.5268061903782524, 'colsample_bytree': 0.7142334658903104, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.23379328422519008, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.8696273122703952, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1253, 'max_bin': 736, 'min_child_weight': 3976, 'reg_lambda': 93.41489938665836, 'reg_alpha': 2.5268061903782524, 'colsample_bytree': 0.7142334658903104, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 500, 'subsample': 0.8696273122703952, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 700, 'bin_size': 150}

    elif model_name == "mape_ks":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1325, 'max_bin': 800, 'min_child_weight': 9597, 'reg_lambda': 97.70756878301276, 'reg_alpha': 46.694875134516145, 'colsample_bytree': 0.859153023860049, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.4092341497121015, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.01597743981863342, 'other_rate': 0.959958412746565}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1325, 'max_bin': 800, 'min_child_weight': 9597, 'reg_lambda': 97.70756878301276, 'reg_alpha': 46.694875134516145, 'colsample_bytree': 0.859153023860049, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 100, 'subsample': 0.7375899982391204, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 130}

    elif model_name == "mape_m":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1415, 'max_bin': 768, 'min_child_weight': 305, 'reg_lambda': 63.53929095108197, 'reg_alpha': 0.09453822300046699, 'colsample_bytree': 0.3595774168223869, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7350502812333245, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.74103667700134, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 17, 'num_leaves': 1415, 'max_bin': 768, 'min_child_weight': 305, 'reg_lambda': 63.53929095108197, 'reg_alpha': 0.09453822300046699, 'colsample_bytree': 0.3595774168223869, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.74103667700134, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 60}

    elif model_name == "mape_s":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 4, 'num_leaves': 108, 'max_bin': 320, 'min_child_weight': 2537, 'reg_lambda': 51.862422873909956, 'reg_alpha': 1.7024339148172787, 'colsample_bytree': 0.8949001113094802, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.21588521395681276, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.4205429749707785, 'bagging_freq': 1}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 4, 'num_leaves': 108, 'max_bin': 320, 'min_child_weight': 2537, 'reg_lambda': 51.862422873909956, 'reg_alpha': 1.7024339148172787, 'colsample_bytree': 0.8949001113094802, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 900, 'subsample': 0.4205429749707785, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 350, 'bin_size': 60}

    elif model_name == "mape_wks":

        gbdt_hyperparameter_space = {'objective': 'mape', 'max_depth': 19, 'num_leaves': 64, 'max_bin': 992, 'min_child_weight': 8267, 'reg_lambda': 1.2264071997704997, 'reg_alpha': 0.16321120598871786, 'colsample_bytree': 0.3766537687622417, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.0025021652579813453, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.38488753978857937, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'mape', 'max_depth': 19, 'num_leaves': 64, 'max_bin': 992, 'min_child_weight': 8267, 'reg_lambda': 1.2264071997704997, 'reg_alpha': 0.16321120598871786, 'colsample_bytree': 0.3766537687622417, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 900, 'subsample': 0.38488753978857937, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 120}

    elif model_name == "mse_ha":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 5, 'num_leaves': 544, 'max_bin': 576, 'min_child_weight': 3477, 'reg_lambda': 80.40460375228633, 'reg_alpha': 16.748878114100926, 'colsample_bytree': 0.5279658109974419, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.8501572736290395, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.7073148196266386, 'bagging_freq': 4}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 150}

    elif model_name == "mse_haks":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 7, 'num_leaves': 807, 'max_bin': 960, 'min_child_weight': 3887, 'reg_lambda': 5.555250361511691, 'reg_alpha': 63.02138964221657, 'colsample_bytree': 0.9307371451890847, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7090680293298587, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.04626643815078721, 'other_rate': 0.523333508699139}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mse_haw":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 9, 'num_leaves': 568, 'max_bin': 768, 'min_child_weight': 3575, 'reg_lambda': 39.68387115951358, 'reg_alpha': 60.16078226941253, 'colsample_bytree': 0.5059101477030818, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6600013230787589, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.48769772688813745, 'bagging_freq': 5}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 200}

    elif model_name == "mse_hawks":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 6, 'num_leaves': 1243, 'max_bin': 704, 'min_child_weight': 6760, 'reg_lambda': 80.56556160688126, 'reg_alpha': 97.96641602034228, 'colsample_bytree': 0.9394595454545553, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6611381278936562, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.35677270342213485, 'other_rate': 0.1385448333871456}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 200}

    elif model_name == "mse_ks":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 18, 'num_leaves': 636, 'max_bin': 160, 'min_child_weight': 8267, 'reg_lambda': 26.99597527306804, 'reg_alpha': 38.56727743262106, 'colsample_bytree': 0.5791962668362937, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6717552360310431, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.8699628740923413, 'other_rate': 0.035752300535082965}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 200}

    elif model_name == "mse_m":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 17, 'num_leaves': 909, 'max_bin': 1024, 'min_child_weight': 8147, 'reg_lambda': 54.385703958224966, 'reg_alpha': 34.26967906704175, 'colsample_bytree': 0.8061074746848707, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9626078812010381, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.4121327950344261, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "mse_s":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 6, 'num_leaves': 689, 'max_bin': 224, 'min_child_weight': 9572, 'reg_lambda': 50.788266950986106, 'reg_alpha': 33.664401543933465, 'colsample_bytree': 0.8401010178013506, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.019651770850303216, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.1847146727215348, 'other_rate': 0.2760323571793638}

        rf_hyperparameter_space = {'objective': 'mse', 'max_depth': 6, 'num_leaves': 689, 'max_bin': 224, 'min_child_weight': 9572, 'reg_lambda': 50.788266950986106, 'reg_alpha': 33.664401543933465, 'colsample_bytree': 0.8401010178013506, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.7583397230454691, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 200}

    elif model_name == "mse_w":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 3, 'num_leaves': 1545, 'max_bin': 384, 'min_child_weight': 4129, 'reg_lambda': 55.9645010059992, 'reg_alpha': 8.486379805526653, 'colsample_bytree': 0.6566696805381032, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.6020455198361107, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.7553974236518719, 'other_rate': 0.16474499061367978}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 200}

    elif model_name == "mse_wks":

        gbdt_hyperparameter_space = {'objective': 'mse', 'max_depth': 16, 'num_leaves': 877, 'max_bin': 448, 'min_child_weight': 2, 'reg_lambda': 33.014346982152404, 'reg_alpha': 20.303798706143876, 'colsample_bytree': 0.6823726593563596, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.3366971725426603, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.8864145240457798, 'bagging_freq': 1}

        rf_hyperparameter_space = {'objective': 'mse', 'max_depth': 16, 'num_leaves': 877, 'max_bin': 448, 'min_child_weight': 2, 'reg_lambda': 33.014346982152404, 'reg_alpha': 20.303798706143876, 'colsample_bytree': 0.6823726593563596, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 600, 'subsample': 0.8864145240457798, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 850, 'bin_size': 170}

    elif model_name == "poisson_ha":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 7, 'num_leaves': 435, 'max_bin': 288, 'min_child_weight': 1048, 'reg_lambda': 17.006004693536468, 'reg_alpha': 7.4357487608751995, 'colsample_bytree': 0.49373053220429086, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.0013565700170382333, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.2959740323448108, 'other_rate': 0.09115310364441415}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 7, 'num_leaves': 435, 'max_bin': 288, 'min_child_weight': 1048, 'reg_lambda': 17.006004693536468, 'reg_alpha': 7.4357487608751995, 'colsample_bytree': 0.49373053220429086, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.23542362917736817, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 30}

    elif model_name == "poisson_haks":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 4, 'num_leaves': 513, 'max_bin': 160, 'min_child_weight': 4032, 'reg_lambda': 7.458591293824803, 'reg_alpha': 64.44642092877199, 'colsample_bytree': 0.8937487451059535, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.060115491207423155, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.9568807053065012, 'bagging_freq': 1}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 4, 'num_leaves': 513, 'max_bin': 160, 'min_child_weight': 4032, 'reg_lambda': 7.458591293824803, 'reg_alpha': 64.44642092877199, 'colsample_bytree': 0.8937487451059535, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 900, 'subsample': 0.9568807053065012, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 800, 'bin_size': 120}

    elif model_name == "poisson_haw":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 19, 'num_leaves': 854, 'max_bin': 672, 'min_child_weight': 6543, 'reg_lambda': 15.647901981379324, 'reg_alpha': 6.64095321499083, 'colsample_bytree': 0.7404701197021741, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.462932809623344, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.6675162286351061, 'other_rate': 0.14573900288623004}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 19, 'num_leaves': 854, 'max_bin': 672, 'min_child_weight': 6543, 'reg_lambda': 15.647901981379324, 'reg_alpha': 6.64095321499083, 'colsample_bytree': 0.7404701197021741, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.856412426526489, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 100}

    elif model_name == "poisson_hawks":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 9, 'num_leaves': 472, 'max_bin': 608, 'min_child_weight': 6898, 'reg_lambda': 57.61259632385278, 'reg_alpha': 12.171320732010095, 'colsample_bytree': 0.5283653835157429, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.046208855006206195, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.504648056969287, 'other_rate': 0.3459914730663272}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 9, 'num_leaves': 472, 'max_bin': 608, 'min_child_weight': 6898, 'reg_lambda': 57.61259632385278, 'reg_alpha': 12.171320732010095, 'colsample_bytree': 0.5283653835157429, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 600, 'subsample': 0.39370811104576886, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 30}

    elif model_name == "poisson_ks":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 3, 'num_leaves': 1095, 'max_bin': 800, 'min_child_weight': 4095, 'reg_lambda': 34.2018283617421, 'reg_alpha': 1.7257970194867553, 'colsample_bytree': 0.9078647356453101, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.9420050048120455, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.2300238951348167, 'other_rate': 0.5266230838956621}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 3, 'num_leaves': 1095, 'max_bin': 800, 'min_child_weight': 4095, 'reg_lambda': 34.2018283617421, 'reg_alpha': 1.7257970194867553, 'colsample_bytree': 0.9078647356453101, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.9557982336240981, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 50}

    elif model_name == "poisson_m":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 3, 'num_leaves': 1597, 'max_bin': 864, 'min_child_weight': 1455, 'reg_lambda': 92.02637073131385, 'reg_alpha': 93.37595589002919, 'colsample_bytree': 0.39415703027225774, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.003908643356509006, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.923697892391932, 'other_rate': 0.007842719166132616}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 3, 'num_leaves': 1597, 'max_bin': 864, 'min_child_weight': 1455, 'reg_lambda': 92.02637073131385, 'reg_alpha': 93.37595589002919, 'colsample_bytree': 0.39415703027225774, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 600, 'subsample': 0.608085160177277, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 30}

    elif model_name == "poisson_s":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 4, 'num_leaves': 1678, 'max_bin': 704, 'min_child_weight': 8814, 'reg_lambda': 47.24118349654654, 'reg_alpha': 56.058549649753104, 'colsample_bytree': 0.9041880039067887, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.06846954559507214, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.980520835498821, 'bagging_freq': 2}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 4, 'num_leaves': 1678, 'max_bin': 704, 'min_child_weight': 8814, 'reg_lambda': 47.24118349654654, 'reg_alpha': 56.058549649753104, 'colsample_bytree': 0.9041880039067887, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 100, 'subsample': 0.980520835498821, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 350, 'bin_size': 200}

    elif model_name == "poisson_w":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 9, 'num_leaves': 1388, 'max_bin': 800, 'min_child_weight': 1639, 'reg_lambda': 19.400102356320467, 'reg_alpha': 99.75202017854878, 'colsample_bytree': 0.558530938383923, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.06702024091827069, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.22412888460829866, 'other_rate': 0.05155667654081118}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 9, 'num_leaves': 1388, 'max_bin': 800, 'min_child_weight': 1639, 'reg_lambda': 19.400102356320467, 'reg_alpha': 99.75202017854878, 'colsample_bytree': 0.558530938383923, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 800, 'subsample': 0.1493205422663432, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 30}

    elif model_name == "poisson_wks":

        gbdt_hyperparameter_space = {'objective': 'poisson', 'max_depth': 4, 'num_leaves': 967, 'max_bin': 896, 'min_child_weight': 7157, 'reg_lambda': 99.99179593173719, 'reg_alpha': 84.52063501812303, 'colsample_bytree': 0.8155343172292604, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.16916890644690974, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.720252392083493, 'other_rate': 0.19554445446749882}

        rf_hyperparameter_space = {'objective': 'poisson', 'max_depth': 4, 'num_leaves': 967, 'max_bin': 896, 'min_child_weight': 7157, 'reg_lambda': 99.99179593173719, 'reg_alpha': 84.52063501812303, 'colsample_bytree': 0.8155343172292604, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 800, 'subsample': 0.8185176415612228, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 50}

    elif model_name == "quantile_ha":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 4, 'num_leaves': 69, 'max_bin': 480, 'min_child_weight': 5622, 'reg_lambda': 43.424424373877166, 'reg_alpha': 94.00404227206172, 'colsample_bytree': 0.3437165950234887, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.4928209003093503, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.13696330032774454, 'other_rate': 0.17461612965793172}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 4, 'num_leaves': 69, 'max_bin': 480, 'min_child_weight': 5622, 'reg_lambda': 43.424424373877166, 'reg_alpha': 94.00404227206172, 'colsample_bytree': 0.3437165950234887, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.7352860495109512, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 100}

    elif model_name == "quantile_haks":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 2, 'num_leaves': 950, 'max_bin': 448, 'min_child_weight': 180, 'reg_lambda': 27.972505786185632, 'reg_alpha': 2.0820144376224357, 'colsample_bytree': 0.8794311099660719, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.7052351457977277, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.17549112871189118, 'bagging_freq': 2}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 2, 'num_leaves': 950, 'max_bin': 448, 'min_child_weight': 180, 'reg_lambda': 27.972505786185632, 'reg_alpha': 2.0820144376224357, 'colsample_bytree': 0.8794311099660719, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.17549112871189118, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 100}

    elif model_name == "quantile_haw":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 2, 'num_leaves': 1916, 'max_bin': 288, 'min_child_weight': 9630, 'reg_lambda': 68.80291000794772, 'reg_alpha': 93.1761634016892, 'colsample_bytree': 0.8277984365668382, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.5850339961531841, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.7591117692664169, 'other_rate': 0.14225859861300771}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 2, 'num_leaves': 1916, 'max_bin': 288, 'min_child_weight': 9630, 'reg_lambda': 68.80291000794772, 'reg_alpha': 93.1761634016892, 'colsample_bytree': 0.8277984365668382, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 500, 'subsample': 0.42478229545773744, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 160}

    elif model_name == "quantile_hawks":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 14, 'num_leaves': 368, 'max_bin': 832, 'min_child_weight': 5985, 'reg_lambda': 55.891307754754166, 'reg_alpha': 72.02592556588087, 'colsample_bytree': 0.8736553396265797, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.29088307483401027, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.8200806155373128, 'other_rate': 0.15542934094089528}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 14, 'num_leaves': 368, 'max_bin': 832, 'min_child_weight': 5985, 'reg_lambda': 55.891307754754166, 'reg_alpha': 72.02592556588087, 'colsample_bytree': 0.8736553396265797, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.6542210701456287, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 850, 'bin_size': 170}

    elif model_name == "quantile_ks":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 9, 'num_leaves': 661, 'max_bin': 480, 'min_child_weight': 8698, 'reg_lambda': 76.90919285678754, 'reg_alpha': 33.629493368077334, 'colsample_bytree': 0.6829831046389809, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.5837950282615405, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.12443273311694711, 'other_rate': 0.5335489225875982}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 9, 'num_leaves': 661, 'max_bin': 480, 'min_child_weight': 8698, 'reg_lambda': 76.90919285678754, 'reg_alpha': 33.629493368077334, 'colsample_bytree': 0.6829831046389809, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 300, 'subsample': 0.045635778414100506, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 160}

    elif model_name == "quantile_m":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 15, 'num_leaves': 1791, 'max_bin': 896, 'min_child_weight': 1534, 'reg_lambda': 59.21091853062353, 'reg_alpha': 36.280638110431426, 'colsample_bytree': 0.6967817967945354, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.2936151871755075, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.6624987728094529, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 15, 'num_leaves': 1791, 'max_bin': 896, 'min_child_weight': 1534, 'reg_lambda': 59.21091853062353, 'reg_alpha': 36.280638110431426, 'colsample_bytree': 0.6967817967945354, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 900, 'subsample': 0.6624987728094529, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 180}

    elif model_name == "quantile_s":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 12, 'num_leaves': 972, 'max_bin': 160, 'min_child_weight': 6576, 'reg_lambda': 83.55177008083189, 'reg_alpha': 52.491599303251576, 'colsample_bytree': 0.4575652567428364, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.2172964619490354, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.1956354666126421, 'bagging_freq': 2}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 12, 'num_leaves': 972, 'max_bin': 160, 'min_child_weight': 6576, 'reg_lambda': 83.55177008083189, 'reg_alpha': 52.491599303251576, 'colsample_bytree': 0.4575652567428364, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.1956354666126421, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 200}

    elif model_name == "quantile_w":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 9, 'num_leaves': 487, 'max_bin': 32, 'min_child_weight': 9175, 'reg_lambda': 62.279013809457254, 'reg_alpha': 37.88394851935453, 'colsample_bytree': 0.9254027907863003, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.2967449333493275, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.458120482875663, 'other_rate': 0.04364882702060757}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 9, 'num_leaves': 487, 'max_bin': 32, 'min_child_weight': 9175, 'reg_lambda': 62.279013809457254, 'reg_alpha': 37.88394851935453, 'colsample_bytree': 0.9254027907863003, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 1000, 'subsample': 0.7409340708209288, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 190}

    elif model_name == "quantile_wks":

        gbdt_hyperparameter_space = {'objective': 'quantile', 'max_depth': 11, 'num_leaves': 1172, 'max_bin': 256, 'min_child_weight': 3663, 'reg_lambda': 81.48756657980475, 'reg_alpha': 21.978384405271886, 'colsample_bytree': 0.5150840859905012, 'verbose': -1, 'seed': 69, 'boosting_type': 'gbdt', 'learning_rate': 0.5644167754597631, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.5120138287618762, 'bagging_freq': 2}

        rf_hyperparameter_space = {'objective': 'quantile', 'max_depth': 11, 'num_leaves': 1172, 'max_bin': 256, 'min_child_weight': 3663, 'reg_lambda': 81.48756657980475, 'reg_alpha': 21.978384405271886, 'colsample_bytree': 0.5150840859905012, 'verbose': -1, 'seed': 69, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 800, 'subsample': 0.5120138287618762, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 160}

    elif model_name == "tweedie_ha":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 15, 'num_leaves': 1853, 'max_bin': 800, 'min_child_weight': 4966, 'reg_lambda': 72.12865686874328, 'reg_alpha': 46.21178042905178, 'colsample_bytree': 0.5572929276029047, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.5, 'boosting_type': 'gbdt', 'learning_rate': 0.49926347595783943, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.15254135959572113, 'other_rate': 0.22808293835987378}

        rf_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 15, 'num_leaves': 1853, 'max_bin': 800, 'min_child_weight': 4966, 'reg_lambda': 72.12865686874328, 'reg_alpha': 46.21178042905178, 'colsample_bytree': 0.5572929276029047, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.5, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.8742265125923128, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 80}

    elif model_name == "tweedie_haks":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 4, 'num_leaves': 1613, 'max_bin': 992, 'min_child_weight': 9599, 'reg_lambda': 99.03359905149497, 'reg_alpha': 28.935943605620118, 'colsample_bytree': 0.5504197313720204, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.1, 'boosting_type': 'gbdt', 'learning_rate': 0.5910112720217132, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.7956381770972353, 'bagging_freq': 3}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 1000, 'bin_size': 50}

    elif model_name == "tweedie_haw":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 13, 'num_leaves': 1368, 'max_bin': 256, 'min_child_weight': 3309, 'reg_lambda': 55.21750933639895, 'reg_alpha': 25.066175843949534, 'colsample_bytree': 0.7055921480210277, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.2, 'boosting_type': 'gbdt', 'learning_rate': 0.3949747046813761, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.7430996893288958, 'other_rate': 0.20712362353550223}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 750, 'bin_size': 100}

    elif model_name == "tweedie_hawks":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 4, 'num_leaves': 1672, 'max_bin': 320, 'min_child_weight': 3562, 'reg_lambda': 91.73916727241226, 'reg_alpha': 75.98506144996415, 'colsample_bytree': 0.9353713188498317, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.3, 'boosting_type': 'gbdt', 'learning_rate': 0.9627741369782916, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.3919379347850588, 'other_rate': 0.09133498871418018}

        rf_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 4, 'num_leaves': 1672, 'max_bin': 320, 'min_child_weight': 3562, 'reg_lambda': 91.73916727241226, 'reg_alpha': 75.98506144996415, 'colsample_bytree': 0.9353713188498317, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.3, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 1000, 'subsample': 0.6834976983953831, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 900, 'bin_size': 100}

    elif model_name == "tweedie_ks":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 16, 'num_leaves': 1657, 'max_bin': 1024, 'min_child_weight': 1463, 'reg_lambda': 51.808274873082496, 'reg_alpha': 95.22604319431143, 'colsample_bytree': 0.6028345657448149, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.8, 'boosting_type': 'gbdt', 'learning_rate': 0.7837683490042253, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.9194357186372691, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 16, 'num_leaves': 1657, 'max_bin': 1024, 'min_child_weight': 1463, 'reg_lambda': 51.808274873082496, 'reg_alpha': 95.22604319431143, 'colsample_bytree': 0.6028345657448149, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.8, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 800, 'subsample': 0.9194357186372691, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 750, 'bin_size': 150}

    elif model_name == "tweedie_m":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 3, 'num_leaves': 1959, 'max_bin': 896, 'min_child_weight': 2756, 'reg_lambda': 30.705945113188665, 'reg_alpha': 90.61105564798092, 'colsample_bytree': 0.4631106047788083, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.1, 'boosting_type': 'gbdt', 'learning_rate': 0.015404972797357697, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.18755470743191066, 'bagging_freq': 1}

        rf_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 3, 'num_leaves': 1959, 'max_bin': 896, 'min_child_weight': 2756, 'reg_lambda': 30.705945113188665, 'reg_alpha': 90.61105564798092, 'colsample_bytree': 0.4631106047788083, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.1, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 200, 'subsample': 0.18755470743191066, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 950, 'bin_size': 40}

    elif model_name == "tweedie_s":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 8, 'num_leaves': 1571, 'max_bin': 320, 'min_child_weight': 6261, 'reg_lambda': 18.353559910269205, 'reg_alpha': 38.18869569215678, 'colsample_bytree': 0.7406697798724036, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.6, 'boosting_type': 'gbdt', 'learning_rate': 0.0026261702096371103, 'n_estimators': 5000, 'data_sample_strategy': 'goss', 'top_rate': 0.01464827433286265, 'other_rate': 0.2587964557855915}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 300, 'bin_size': 200}

    elif model_name == "tweedie_w":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 1, 'num_leaves': 1404, 'max_bin': 352, 'min_child_weight': 7546, 'reg_lambda': 28.514628469568304, 'reg_alpha': 84.33600190120654, 'colsample_bytree': 0.37813663970944555, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.5, 'boosting_type': 'gbdt', 'learning_rate': 0.5351145833005814, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.3550244564266213, 'bagging_freq': 3}

        rf_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 1, 'num_leaves': 1404, 'max_bin': 352, 'min_child_weight': 7546, 'reg_lambda': 28.514628469568304, 'reg_alpha': 84.33600190120654, 'colsample_bytree': 0.37813663970944555, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.5, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 700, 'subsample': 0.3550244564266213, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 750, 'bin_size': 200}

    elif model_name == "tweedie_wks":

        gbdt_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 5, 'num_leaves': 1438, 'max_bin': 800, 'min_child_weight': 3469, 'reg_lambda': 80.62394365029054, 'reg_alpha': 71.1312684923996, 'colsample_bytree': 0.9548522085175806, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.6, 'boosting_type': 'gbdt', 'learning_rate': 0.3142923110380792, 'n_estimators': 5000, 'data_sample_strategy': None, 'subsample': 0.8209952300021892, 'bagging_freq': 5}

        rf_hyperparameter_space = {'objective': 'tweedie', 'max_depth': 5, 'num_leaves': 1438, 'max_bin': 800, 'min_child_weight': 3469, 'reg_lambda': 80.62394365029054, 'reg_alpha': 71.1312684923996, 'colsample_bytree': 0.9548522085175806, 'verbose': -1, 'seed': 69, 'tweedie_variance_power': 1.6, 'boosting_type': 'rf', 'data_sample_strategy': None, 'n_estimators': 1000, 'subsample': 0.8209952300021892, 'bagging_freq': 1}

        sampling_space = {'sampling': 'random_undersampler', 'cutoff': 700, 'bin_size': 130}

    gbdt = None
    rf = None

    if gbdt_hyperparameter_space: gbdt = LGBM.LGBMRegressor(**gbdt_hyperparameter_space)
    if rf_hyperparameter_space: rf = LGBM.LGBMRegressor(**rf_hyperparameter_space)

    return gbdt, rf, sampling_space 