#!/bin/bash

#---------------------------------------------------------------#
#        Run corsika_reader over all files in a directory       #
#---------------------------------------------------------------#

input_dir="/data/sim/IceTop/2023/generated"	# input files
exec_dir="/home/akravka/MPD_process_codes/Executables" # executable file
DAT_dir="/data/user/akravka/MPD/CORSIKA/Data/CORSIKA_DAT"	# output files
output_dir="/data/user/akravka/MPD/CORSIKA/Data/CORSIKA_ROOT"	# output files
scratch_dir="/scratch/akravka" # Condor submit, err, log, out


NPARS=3
NPARS_ALT=4
NPARS_ALT2=5

if [ $# != ${NPARS} -a $# != ${NPARS_ALT} -a $# != ${NPARS_ALT2} ] ; then
  echo ""
  echo "........................................................................................."
  echo " Running instructions:                                                                   "
  echo " Option 1: ./Corsika_Reader_submit.sh HADMOD PRIM LOGE                                   "
  echo " Option 2: ./Corsika_Reader_submit.sh HADMOD PRIM LOGE #FILES                            "
  echo " Option 3: ./Corsika_Reader_submit.sh HADMOD PRIM LOGE #FILES FIRST_FILE                 "
  echo "                                                                                         "
  echo "                                                                                         "
  echo "List of required (and optional) input parameters:                                        "
  echo "*****************************************************************************************"
  echo "* [HADMOD]     - model of hadronic interactions [Q - QGSJETII-04; S - SIBYLL 2.3d]      *"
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

Write_Condor_Submit_CORSIKA()
{
  echo "# ------------------------"
  echo "# HTCondor Job Submit File"
  echo "# ------------------------"
  echo ""
  echo "universe                = vanilla"
  echo ""
  echo "executable              = $1/exec_ShowerStat.sh"
  echo "arguments               = $2/$3 $4/$5 $6"
  echo "getenv                  = True"
  echo "error                   = $7/Condor_files/err/$6/$5.err"
  echo "log                     = $8/log/$6/$5.log"
  echo "output                  = $7/Condor_files/out/$6/$5.out"
  echo "Request_Memory          = 4096"
  echo "+MaxRuntime             = 60*60*24*3"
  echo "queue"
}

params="${had_name}_${prim_name}_logE${logE_name}"

# Make a directory for the CORSIKA .root files (if needed)
if [ ! -d "${output_dir}/${params}" ]; then
  mkdir -p "${output_dir}/${params}"
fi

# Make a directory for the Condor_Submit files (if needed)
if [ ! -d "${scratch_dir}/Submit/${params}" ]; then
  mkdir -p "${scratch_dir}/Submit/${params}"
fi

# Make directories for err/log/out files (if needed)
if [ ! -d "${output_dir}/Condor_files/err/${params}" ]; then
  mkdir -p "${output_dir}/Condor_files/err/${params}"
fi
if [ ! -d "${scratch_dir}/log/${params}" ]; then
  mkdir -p "${scratch_dir}/log/${params}"
fi
if [ ! -d "${output_dir}/Condor_files/out/${params}" ]; then
  mkdir -p "${output_dir}/Condor_files/out/${params}"
fi

file_dir="${input_dir}/CORSIKA_${had_name}/${prim_name}/${dataset_name}/${logE_name}"
file_list=($(find "${file_dir}" -maxdepth 1 -type f -name "*.bz2" -printf "%f\n" | sort)) # Stores all files in directory with suffix .bz2 into file_list

flag=0
iter=0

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

    (Write_Condor_Submit_CORSIKA ${exec_dir} ${file_dir} ${iFile} ${DAT_dir} ${iFile_name} ${params} ${output_dir} ${scratch_dir}) > "${scratch_dir}/Submit/${params}/${iFile_name}.sub"
    condor_submit "${scratch_dir}/Submit/${params}/${iFile_name}.sub"

    if [ $# == ${NPARS_ALT} ] || [ $# == ${NPARS_ALT2} ]; then
      ((iter++))
      if [ ${iter} == ${no_files} ]; then
        break
      fi
    fi
  done

echo ""
echo "### DONE ALL ###"

