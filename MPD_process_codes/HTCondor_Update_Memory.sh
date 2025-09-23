#!/bin/bash

#---------------------------------------------------------------#
#                   Update Memory for held jobs                 #
#---------------------------------------------------------------#

if [ $# != 1 ] ; then
  echo "........................................................................................."
  echo "                                                                                         "
  echo " Running instructions:                                                                   "
  echo " ./HTCondor_Update_Memory.sh MEMORY                                                      "
  echo "........................................................................................."
  exit 1
else
  memory=$1
fi

held_jobs=$(condor_q -constraint 'JobStatus == 5' -format '%d\n' ClusterId)

for job in ${held_jobs}; 
  do
    condor_qedit "${job}" RequestMemory ${memory}
    condor_release "${job}"
  done

echo ""
echo "### DONE ###"
