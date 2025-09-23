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


class ReadLONGInfo 
{
 public:
  ReadLONGInfo(string, int ) ; // class constructor
  ~ReadLONGInfo()            ; // class destructor

  int GetEVTNumber() ;
  int GetPrimPartID() ;
  double GetPrimEnergy() ;
  int GetNLongBlocksEvt() ;
  int GetiLongBlock() ;  
  double GetFirstIntHeight() ;
  double GetTheta() ;
  double GetPhi() ;
  double GetKinEcutHad() ;
  double GetKinEcutMu() ;
  double GetKinEcutEl() ;
  double GetKinEcutGa() ;
  vector <double> GetVerticalDepth() ;
  vector <double> GetGammaRays() ;
  vector <double> GetPositrons() ; 
  vector <double> GetElectrons() ;
  vector <double> GetAntiMuons() ;
  vector <double> GetMuons() ;
  vector <double> GetHadrons() ;
  vector <double> GetChargedParts() ;
  vector <double> GetNuclei() ;
  vector <double> GetNCherPhotons() ; 
  
  void ClearVectors() ;


 private: 
  string fROOTFile ;
 
  Int_t fEvtNumber ; 
  Int_t fPrimPartID ;
  Double_t fPrimPartE ;
  Int_t fNLongBlocksEvt ;
  Int_t fiLongBlock ;
  Double_t fFirstIntHeight ;
  Double_t fTheta ;
  Double_t fPhi ;
  Double_t fKinEcutoffHad ;
  Double_t fKinEcutoffMu ;
  Double_t fKinEcutoffEl ;
  Double_t fKinEcutoffGa ;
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
  vector <double> vec_GammaRays ;
  vector <double> vec_Positrons ;
  vector <double> vec_Electrons ;
  vector <double> vec_AntiMuons ;
  vector <double> vec_Muons ;
  vector <double> vec_Hadrons ;
  vector <double> vec_ChargedParts ;
  vector <double> vec_Nuclei ;
  vector <double> vec_NCherPhotons ;
};

// #endif

