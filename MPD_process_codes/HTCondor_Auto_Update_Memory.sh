#!/bin/bash

#---------------------------------------------------------------#
#                   Update Memory for held jobs                 #
#---------------------------------------------------------------#

if [ $# != 1 ] ; then
  echo "........................................................................................."
  echo "                                                                                         "
  echo " Running instructions:                                                                   "
  echo " ./HTCondor_Update_Memory.sh UPDATE_INTERVAL (in s)                                      "
  echo "........................................................................................."
  exit 1
else
  INTERVAL=$1
fi

while true; do

  total_jobs=$(condor_q -constraint "Owner == \"${USER}\"" -format "%d\n" ClusterId | wc -l)

  if [[ "${total_jobs}" -eq 0 ]]; then
    echo "$(date '+%Y-%m-%d %H:%M:%S')"
    echo "No more jobs for user ${USER}. Exiting."
    break
  fi

  echo "$(date '+%Y-%m-%d %H:%M:%S')"
  echo "Jobs still in queue for ${USER}: ${total_jobs}"
  echo "Checking for held jobs..."

  held_jobs=$(condor_q -constraint "JobStatus == 5 && Owner == \"${USER}\"" -format "%d." ClusterId -format "%d\n" ProcId)

  for job in ${held_jobs}; do

    # Get current RequestMemory
    mem=$(condor_q -long "${job}" | awk '/^RequestMemory = / {print $3}')

    new_mem=$((mem * 2))
    if (( new_mem > 40960 )); then
      new_mem=40960
    fi
    
    echo "Job ${job} - Current memory: ${mem} MB → ${new_mem} MB"

    condor_qedit "${job}" RequestMemory "${new_mem}"
    condor_release "${job}"
  done

  echo "Sleeping for ${INTERVAL} seconds..."
  echo ""
  sleep ${INTERVAL}
done
