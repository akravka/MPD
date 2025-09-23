#!/bin/bash

bz2_file_dir=$1
bz2_file_name=$2
output_dir=$3
params=$4

bz2_file=${bz2_file_dir}/${bz2_file_name}

CORSIKA_DAT_file=${output_dir}/CORSIKA_DAT/${params}/${bz2_file_name%.bz2}
CORSIKA_ROOT_file=${output_dir}/CORSIKA_ROOT/${params}/${bz2_file_name%.bz2}.root

bzip2 -dc ${bz2_file} > ${CORSIKA_DAT_file}
cd /home/akravka/MPD_process_codes/Corsika_Reader
./ShowerStat ${CORSIKA_DAT_file} ${params}
rm -f ${CORSIKA_DAT_file}

cd /home/akravka/MPD_process_codes/MPD_Writer
./ReadTTree ${CORSIKA_ROOT_file}
rm -f ${CORSIKA_ROOT_file}
