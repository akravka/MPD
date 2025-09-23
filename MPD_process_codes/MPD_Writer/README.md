# Muon_Studies
BEFORE USE:
Create the output directory 'MuonStudies_Outputs' under the top directory which must be defined in the file ReadTTree.cc, lines 83-89

COMPILATION:
$ make

USAGE example:
The program requires two iterations to reconstruct the apparent MPD.

- 1st iteration:
$ ./ReadTTree $PATH/corsika_ROOT/EPOS_LHC_proton_logE17.0_0deg  # Path to directory having the ROOT files generated with corsika_reader

   * All files inside the specified path are processed
   * The muon delay maps are generated and stored under the directory $TOP_DIR/MuonStudies_Outputs/EPOS_LHC_proton_logE17.0_0deg
   * Outputs:
      - DelayMaps_hadmodel_primary_logExx.x_zenithdeg.root    - ROOT file with the [average] delay maps
      - MPD_DAT010001.root                                    - ROOT file with the shower delay maps


 - 2nd iteration:
 $ ./ReadTTree ../../corsika_ROOT/EPOS_LHC_proton_logE17.0_0deg/DAT010001.root DelayMaps_EPOS_LHC_proton_logE17.0_0deg.root # Path to corsika_reader output ROOT file and name of the desired ROOT file having the delay maps

    * Reconstructs the apparent MPD distributions for the ROOT file specified as first argument

    * Outputs:
       - MPD_DAT010001_EPOS_LHC_proton_logE17.0_0deg.root  - TTree tMPD_shower1 having the MPD reconstructions is added to MPD_DAT010001.root

