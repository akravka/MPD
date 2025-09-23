//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------

#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <cstring>
#include <cstdio>
#include <vector>
#include <sstream>
#include <iostream>
#include <iomanip>

#include "TROOT.h"                              //ROOT includes
#include "TFile.h"
#include "TTree.h"
#include "TGraph.h"
#include "TAxis.h"

using namespace std;


class LONGProfiles 
{
 public:
  LONGProfiles(string, string ) ; // class constructor
  ~LONGProfiles()            ; // class destructor

  void ReadLONGTTree(int ) ;
  void MakeLongProfiles(int ) ;
  void ClearVectors() ;

 private:
  string OutDir ;
  string InputFileName ;
  string fOutFileSuffix ;
  string fROOTFile ;

  Double_t fTheta ; 
  Double_t fVerticalDepthiStep[26] ;
  Double_t fGammaRaysiStep[26] ;
  Double_t fPositronsiStep[26] ;
  Double_t fElectronsiStep[26] ;
  Double_t fAntiMuonsiStep[26] ;
  Double_t fMuonsiStep[26] ;
  Double_t fHadronsiStep[26] ;
  Double_t fChargedPartiStep[26] ;
  Double_t fNucleiiStep[26] ;
  Double_t fNCherPhotonsiStep[26] ;

  vector <double> vec_VerticalDepth ;
  vector <double> vec_Depth ;
  vector <double> vec_GammaRays ;
  vector <double> vec_Positrons ;
  vector <double> vec_Electrons ;
  vector <double> vec_AntiMuons ;
  vector <double> vec_Muons ;
  vector <double> vec_Hadrons ;
  vector <double> vec_ChargedParts ;
  vector <double> vec_Nuclei ;
  vector <double> vec_NCherPhotons ;

 TFile* f_out_LONG ;

 TGraph* gVertLongProf_Gammas ;
 TGraph* gVertLongProf_Positrons ;
 TGraph* gVertLongProf_Electrons ;
 TGraph* gVertLongProf_AntiMuons ;
 TGraph* gVertLongProf_Muons ;
 TGraph* gVertLongProf_Hadrons ;
 TGraph* gVertLongProf_ChargedParts ;
 TGraph* gVertLongProf_Nuclei ;
 TGraph* gVertLongProf_NCherPhotons ;
 TGraph* gVertLongProf_EM ;
 TGraph* gVertLongProf_MU ; 

 TGraph* gLongProf_Gammas ;
 TGraph* gLongProf_Positrons ;
 TGraph* gLongProf_Electrons ;
 TGraph* gLongProf_AntiMuons ;
 TGraph* gLongProf_Muons ;
 TGraph* gLongProf_Hadrons ;
 TGraph* gLongProf_ChargedParts ;
 TGraph* gLongProf_Nuclei ;
 TGraph* gLongProf_NCherPhotons ;
 TGraph* gLongProf_EM ;
 TGraph* gLongProf_MU ;  
};

// #endif

