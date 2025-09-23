//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#include <iostream>
#include <fstream>
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "TROOT.h"                              //ROOT includes
#include "TCanvas.h"
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TMath.h"

using namespace std;

//particle masses  (GeV)
#define PHOTONMASS 0                       //particle code - 1
#define ELECTRONMASS 0.000511              //particle code - 3 
#define POSITRONMASS 0.000511              //particle code - 2
#define MUONMASS 0.105568                  //particle code - 1
#define PROTONMASS 0.938272                //particle code - 14/15
#define NEUTRONMASS 0.939565               //particle code - 13/25
#define PIMASS 0.13957018                  //particle code - 8/9 ?
#define PI0MASS 0.1349766                  //particle code - 7
#define KCMASS 0.493677                    //particle code - 
#define K0MASS 0.497672                    //particle code - 
#define ETAMASS 0.54730                    //particle code - 72/73
#define LAMBDAMASS 1.115683                //particle code - 18/26
#define SIGMAPLUSMASS 1.18937              //particle code - 19/29
#define SIGMAMINUSMASS 1.197449            //particle code - 21/27
#define SIGMA0MASS 1.192642                //particle code - 20/28
#define XI0MASS 1.31483                    //particle code - 
#define XIMINUSMASS 1.32131                //particle code - 
#define OMEGAMINUSMASS 1.67245             //particle code - 



//particle codes (Corsika v 7.5000)
enum ParticleID {NONE=0, GAMMA=1, Eplus=2, Eminus=3, MUplus=5, MUminus=6,
		 PI0=7, PIplus=8, PIminus=9, K0L=10, Kplus=11,
		 Kminus=12, N=13, P=14, Pbar=15, K0S=16,
		 ETA=17, LAMBDA=18, SIGMAplus=19, SIGMA0=20,
		 SIGMAminus=21, XI0=22, XIminus=23, OMEGAminus=24, 
		 Nbar=25, LABMDAbar=26, SIGMAminusbar=27, 
		 SIGMA0bar=28, SIGMAplusbar=29 ,XI0bar=30,
		 XIplusbar=31, OMEGAplusbar=32};


class ParticleHistograms 
{
 public:
  ParticleHistograms(string , string ) ;  // class constructor
 ~ParticleHistograms()                 ;  // class destructor

  void ReadPARTTree(string, int ) ;
  void ReadMotherPARTTree(string, int ) ;
  void ReadGrdMotherPARTTree(string, int ) ;

   
 private: 
  string OutDir ;
  string InputFileName ;
  string OutFileSuffix ;
  TFile* f_out_PART ;  
};

// #endif










