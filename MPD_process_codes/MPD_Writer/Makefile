# compiler and flags
CXX = g++
CXXFLAGS = -Wall -g -ansi
CLIBS =

# root libraries and flags
ROOTCFLAGS := $(shell root-config --cflags)
ROOTLIBS := $(shell root-config --libs)
ROOTGLIBS := $(shell root-config --glibs)

#sources and libraries
SRC = ReadTTree.cc   
SRC += src/ParticleHistograms.cc src/ReadRUNInfo.cc src/ReadEVTInfo.cc src/ReadLONGInfo.cc src/MPD.cc src/LONGProfiles.cc
LIBS = -I. -I./include/

all: clean ReadTTree

clean:
	rm -f ReadTTree

#create  target
ReadTTree: $(SRC)
	 $(CXX) $(LIBS) $(CXXFLAGS) $(CLIBS) $(ROOTCFLAGS) $(ROOTLIBS) $(ROOTGLIBS) -o ReadTTree $(SRC)


