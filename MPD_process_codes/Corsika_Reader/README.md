**This program is the fist step in the whole analysis chain.**

It converts the information given in the CORSIKA binary files into a ROOT file containing a data tree per each CORSIKA block of data.

BEFORE USE: 
1. Edit the file ShowerStat.cpp and set the PATH (TOP_DIR) variable (lines 101-107) according to your use.
2. Create the output directory corsika_ROOT at $PATH/corsika_ROOT
3. Compile the program

Example usage for a laptop:

string PATH = "../../" ;

$ mkdir ../../corsika_ROOT


BEFORE COMPILATION ON GOLIAS CLUSTER:

compatible version of gcc and root must be sourced, example is:

$ . source_root.sh


PROGRAM COMPILATION AND USAGE:

$ make

$ ./showerstat path_to_corsika_binary_file/DATxxxxxx


OUTPUT: 

ROOT file DATxxxxxx.root stored under the ../../corsika_ROOT directory.

------------------------------------------------------------------------------------
***Usage of the bash script run_corsika_reader.sh for large number of showers***

Example usage: 

$ ./run_corsika_reader.sh E p 17.0 0

* Runs all EPOS-LHC proton initiated showers with log10(E/eV) = 17.0 for 0 deg zenith angle


WARNING: If the script does not work out of the box, give the command:

$ chmod u+x run_corsika_reader.sh

This command gives execution rights (x) to the user (u)
