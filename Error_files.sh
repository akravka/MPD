#!/bin/bash

for prim in proton Fe; do
  for num in {0..9}; do

    folder="/data/user/akravka/MPD/CORSIKA/Data/MPD_ROOT/SIBYLL2.3d_${prim}_logE7.${num}" 
    err_folder="/data/user/akravka/MPD/CORSIKA/Data/MPD_ROOT/Condor_files/err/SIBYLL2.3d_${prim}_logE7.${num}" 
    prefix="MPD_DAT"
    suffix="_SIBYLL2.3d_${prim}_logE7.${num}.root"

    num_int=$((num * 10000))

    num_start=$((700000 + num_int))
    num_end=$((700499 + num_int))

    for run in $(seq $num_start $num_end); do
        filename="${prefix}${run}${suffix}"
        filepath="${folder}/${filename}"
        errfile="${err_folder}/DAT${run}.err"

        if [[ ! -f "$filepath" ]]; then
            continue
        fi

        if [[ -s "$errfile" ]]; then

            echo "Resubmitting due to real error: $filename"

            first_file=$(echo "$filename" | sed -n 's/.*DAT\([0-9]\{6\}\)_.*/\1/p')

            hadmod=$(echo "$filename" | grep -oE 'QGSJETII-04|SIBYLL2.3d')
            case "$hadmod" in
                SIBYLL2.3d) hadmod_code="S" ;;
                QGSJETII-04) hadmod_code="Q" ;;
            esac

            primid=$(echo "$filename" | grep -oE 'proton|Fe')
            case "$primid" in
                proton) primid_code="p" ;;
                Fe) primid_code="Fe" ;;
            esac

            loge=$(echo "$filename" | sed -n 's/.*logE\([0-9.]*\)\.root/\1/p')

            cd /home/akravka/MPD_process_codes
            ./MPD_CORSIKA_Processing_submit.sh "$hadmod_code" "$primid_code" "$loge" 1 "$first_file"
        fi
    done

  done
done