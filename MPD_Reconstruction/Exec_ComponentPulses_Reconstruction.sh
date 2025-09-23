#!/bin/bash

lgbm_loss=$1
hpo_obj=$2

cd /home/akravka/MPD_Reconstruction
python ComponentPulses_Reconstruction.py ${lgbm_loss}_${hpo_obj}