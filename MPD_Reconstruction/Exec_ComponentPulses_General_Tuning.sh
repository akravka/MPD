#!/bin/bash

lgbm_loss=$1
hpo_obj=$2

cd /home/akravka/MPD_Reconstruction
python ComponentPulses_General_Tuning.py ${lgbm_loss} ${hpo_obj}