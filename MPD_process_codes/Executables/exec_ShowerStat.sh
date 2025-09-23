#!/bin/bash

bzip2 -dc $1 > $2

cd /home/akravka/MPD_process_codes/Corsika_Reader
./ShowerStat $2 $3

rm -f $2
