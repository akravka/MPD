#!/bin/bash

#---------------------------------------------------------------#
#    Submit jobs for running both ShowerStat and MPD_Writer     #
#---------------------------------------------------------------#

sim_dir="/data/sim/IceTop/2023/generated"
output_dir="/data/user/akravka/MPD/CORSIKA/Data"

exec_dir="/home/akravka/MPD_process_codes/Executables"
scratch_dir="/scratch/akravka"

NPARS=3
NPARS_ALT=4
NPARS_ALT2=5

if [ $# != ${NPARS} -a $# != ${NPARS_ALT} -a $# != ${NPARS_ALT2} ] ; then
  echo ""
  echo "........................................................................................."
  echo " Running instructions:                                                                   "
  echo " Option 1: ./MPD_CORSIKA_Processing_submit HADMOD PRIM LOGE                              "
  echo " Option 2: ./MPD_CORSIKA_Processing_submit HADMOD PRIM LOGE #FILES                       "
  echo " Option 3: ./MPD_CORSIKA_Processing_submit HADMOD PRIM LOGE #FILES FIRST_FILE            "
  echo "                                                                                         "
  echo "                                                                                         "
  echo "List of required (and optional) input parameters:                                        "
  echo "*****************************************************************************************"
  echo "* [HADMOD]     - model of hadronic interactions [Q - QGSJETII-04; S - SIBYLL2.3d]       *"
  echo "* [PRIMID]     - primary particle [p - proton; Fe - iron]                               *"
  echo "* [LOGE]       - logarithm of primary energy [4.0 - 7.9]                                *"
  echo "* [#FILES]     - number of files to run [e.g. 20]                                       *"
  echo "* [FIRST_FILE] - run only for files starting from file DAT###### [e.g. 010000]          *"
  echo "*****************************************************************************************"
  echo "                                                                                         "
  echo "........................................................................................."
  exit 1
else
  had_mod=$1
  prim=$2
  logE=$3

  if [ ${had_mod} != "Q" -a ${had_mod} != "S" ] ; then
    echo "ERROR: Model of hadronic interactions ${had_mod} is not valid!"
    echo "Next time try one of these: [Q - QGSJETII.04; S - SIBYLL 2.3d]"
    exit 2
  else  
    if [ ${had_mod} == "Q" ] ; then
      had_name="QGSJETII.04"
    fi

    if [ ${had_mod} == "S" ] ; then
      had_name="SIBYLL2.3d"
    fi
  fi

  if [ ${prim} != "p" -a ${prim} != "Fe" ] ; then
    echo "ERROR: Primary particle ${prim} is not valid!"
    echo "Next time try one of these: [p - proton; Fe - iron]"
    exit 3
  else  
    if [ ${prim} == "p" ] ; then
      prim_name="proton"
      dataset_name="22335"
    fi

    if [ ${prim} == "Fe" ] ; then
      prim_name="Fe"
      dataset_name="22338"
    fi
  fi
  
  if awk "BEGIN {exit !(${logE} < 4 || ${logE} > 8)}"; then
    echo "ERROR: log10(E)=${logE} is not valid!"
    echo "Next time try one between 4 and 8"
    exit 4
  else
    logE_name="${logE}"
  fi

  if [ $# == ${NPARS_ALT} ] || [ $# == ${NPARS_ALT2} ]; then    
    no_files=$4
    if [ $# == ${NPARS_ALT2} ] ; then
      first_file=$5
      first_file_name="DAT${first_file}"
    fi
  fi
fi

params="${had_name}_${prim_name}_logE${logE}"

mkdir -p "${output_dir}/CORSIKA_DAT/${params}" "${output_dir}/CORSIKA_ROOT/${params}" "${output_dir}/MPD_ROOT/${params}"
mkdir -p "${output_dir}/MPD_ROOT/Condor_files/err/${params}" "${output_dir}/MPD_ROOT/Condor_files/out/${params}"
mkdir -p "${scratch_dir}/submit/${params}" "${scratch_dir}/log/${params}"

file_dir="${sim_dir}/CORSIKA_${had_name}/${prim_name}/${dataset_name}/${logE}"

file_list=($(find "${file_dir}" -maxdepth 1 -type f -name "*.bz2" -printf "%f\n" | sort)) # Stores all files in directory with suffix .bz2 into file_list

iter=0
flag=0

for iFile in "${file_list[@]}" 
  do

    iFile_name=${iFile%.bz2}

    if [ $# == ${NPARS_ALT2} ]; then
      if [ ${iFile_name} != ${first_file_name} -a ${flag} == 0 ]; then
        continue
      else
        ((flag++))
      fi
    fi

    echo ""
    echo "Submitting CORSIKA file ${iFile}"

    SUB_FILE="${scratch_dir}/submit/${params}/${iFile_name}.sub"

    cat <<EOF > ${SUB_FILE}
universe                = vanilla
executable              = ${exec_dir}/exec_MPD_CORSIKA_Processing.sh
arguments               = ${file_dir} ${iFile} ${output_dir} ${params}
getenv                  = True
error                   = ${output_dir}/MPD_ROOT/Condor_files/err/${params}/${iFile_name}.err
log                     = ${scratch_dir}/log/${params}/${iFile_name}.log
output                  = ${output_dir}/MPD_ROOT/Condor_files/out/${params}/${iFile_name}.out
Request_Memory          = 8192
+MaxRuntime             = 60*60*24*3
queue
EOF

    condor_submit ${SUB_FILE}

    if [ $# == ${NPARS_ALT} ] || [ $# == ${NPARS_ALT2} ]; then
      ((iter++))
      if [ ${iter} == ${no_files} ]; then
        break
      fi
    fi
  done

echo ""
echo "### DONE ALL ###"
