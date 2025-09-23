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
#include "TFile.h"
#include "TTree.h"

using namespace std;


class ReadRUNInfo 
{
 public:
  ReadRUNInfo(string ROOTFile) ;  // class constructor
  ~ReadRUNInfo()               ;  // class destructor

  int GetRUNNumber() ;
  long int GetSimulationDate() ;
  double GetCORSIKAVersion() ;
  int GetNObsLevels() ;
  double* GetObsLevels() ;  
  double GetESpectralSlope() ;
  bool GetEGS4flag() ;
  bool GetNKGflag() ;
  double GetKinEcutHad() ;
  double GetKinEcutMu() ;
  double GetKinEcutEl() ;
  double GetKinEcutGa() ;
  double GetXPINCL() ;
  double GetYPINCL() ;
  double GetZPINCL() ; 
  double GetTHINCL() ;
  double GetPHINCL() ;
  int GetNShowers() ;
  double* GetATM_H() ;
  double* GetATM_A() ;
  double* GetATM_B() ;
  double* GetATM_C() ; 
  int GetNProcessedShowers() ;
   
 private: 
  string fROOTFile ;
 
  Int_t fRUNNumber ; 
  Long64_t fSimDate ;
  Double_t fCORSIKAVersion ;
  Int_t fNObsLevels ;
  Double_t fiObsLevels[10] ;
  Double_t fSpectralSlope ;
  Double_t fEGS4flag ;
  Double_t fNKGflag ;
  Double_t fKinEcutHad ;
  Double_t fKinEcutMu ;
  Double_t fKinEcutEl ;
  Double_t fKinEcutGa ;
  Double_t fXPINCL ;
  Double_t fYPINCL ;
  Double_t fZPINCL ;
  Double_t fTHINCL ;
  Double_t fPHINCL ;
  Int_t fNShowers ;
  Double_t fHATM[5] ;
  Double_t fAATM[5] ;
  Double_t fBATM[5] ;
  Double_t fCATM[5] ;
  Int_t fNProcessedShowers ;
};

// #endif

