#!/bin/bash

#---------------------------------------------------------------#
#         Submit jobs for running CP MPD reconstruction         #
#---------------------------------------------------------------#

condor_dir="/data/user/akravka/MPD/IceTop/Data"
scratch_dir="/scratch/akravka"
exec_dir="/home/akravka/MPD_Reconstruction"

NPARS=2

if [ $# != ${NPARS} ] ; then
  echo ""
  echo "........................................................................................."
  echo " Running instructions:                                                                   "
  echo " ./HTCondor_ComponentPulses_Reconstruction.sh LGBM_LOSS HPO_OBJ                        "
  echo "                                                                                         "
  echo "                                                                                         "
  echo "List of required input parameters:                                                       "
  echo "*****************************************************************************************"
  echo "* [LGBM_LOSS] - [mse; mae; huber; fair; poisson; quantile; mape; gamma; tweedie]        *"
  echo "* [HPO_OBJ]   - ["m"; "s"; "ha"; "w"; "ks"; "haw"; "haks"; "wks"; "hawks"]              *"
  echo "*****************************************************************************************"
  echo "                                                                                         "
  echo "........................................................................................."
  exit 1
else
  lgbm_loss=$1
  hpo_obj=$2

  if ! case "${lgbm_loss}" in
    mse|mae|huber|fair|poisson|quantile|mape|gamma|tweedie) true ;;
    *) false ;;
  esac; then
    echo "ERROR: lgbm_objective='${lgbm_objective}' is not valid!"
    echo "Choose one of: mse, mae, huber, fair, poisson, quantile, mape, gamma, tweedie"
    exit 2
  fi

  if ! case "${hpo_obj}" in
    m|s|ha|w|ks|haw|haks|wks|hawks) true ;;
    *) false ;;
  esac; then
    echo "ERROR: lgbm_objective='${lgbm_objective}' is not valid!"
    echo "Choose one of: m, s, ha, haw, w, ksha, kshaw"
    exit 3
  fi
fi

params="${lgbm_loss}_${hpo_obj}"

mkdir -p "${condor_dir}/Condor_Files/err" "${condor_dir}/Condor_Files/out"
mkdir -p "${scratch_dir}/submit" "${scratch_dir}/log"

SUB_FILE="${scratch_dir}/submit/CP_reconstruction_${params}.sub"

cat <<EOF > ${SUB_FILE}
universe                = vanilla
executable              = ${exec_dir}/Exec_ComponentPulses_Reconstruction.sh
arguments               = ${lgbm_loss} ${hpo_obj}
getenv                  = True
error                   = ${condor_dir}/Condor_Files/err/CP_reconstruction_${params}.err
log                     = ${scratch_dir}/log/CP_reconstruction_${params}.log
output                  = ${condor_dir}/Condor_Files/out/CP_reconstruction_${params}.out
Request_Memory          = 8192
Request_cpus            = 16
+MaxRuntime             = 60*60*24*3
queue
EOF

condor_submit ${SUB_FILE}

echo ""
echo "### DONE ###"
