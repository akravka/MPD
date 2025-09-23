//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#include "ReadRUNInfo.h"

using namespace std;

ReadRUNInfo::ReadRUNInfo( string ROOTFile ) 
{
  TFile f_in( ROOTFile.c_str(), "READ" ) ;
  f_in.cd() ;
  TTree* tRUN = (TTree*)f_in.Get( "tRUN" ) ;
  const Int_t N1 = tRUN->GetEntries() ;
 
  tRUN->SetBranchAddress("Number",&fRUNNumber) ;
  tRUN->SetBranchAddress("Date",&fSimDate) ;
  tRUN->SetBranchAddress("ProgVersion",&fCORSIKAVersion) ;
  tRUN->SetBranchAddress("NObsLevels",&fNObsLevels) ;
  tRUN->SetBranchAddress("iObsLevel",fiObsLevels) ;
  tRUN->SetBranchAddress("SlopeESpec",&fSpectralSlope) ;
  tRUN->SetBranchAddress("EGS4flag",&fEGS4flag) ;
  tRUN->SetBranchAddress("NKGflag",&fNKGflag) ;
  tRUN->SetBranchAddress("KinEcutHad",&fKinEcutHad) ;
  tRUN->SetBranchAddress("KinEcutMu",&fKinEcutMu) ;
  tRUN->SetBranchAddress("KinEcutEl",&fKinEcutEl) ;
  tRUN->SetBranchAddress("KinEcutGa",&fKinEcutGa) ;
  tRUN->SetBranchAddress("XPINCL",&fXPINCL) ;
  tRUN->SetBranchAddress("YPINCL",&fYPINCL) ;
  tRUN->SetBranchAddress("ZPINCL",&fZPINCL) ;
  tRUN->SetBranchAddress("THINCL",&fTHINCL) ;
  tRUN->SetBranchAddress("PHINCL",&fPHINCL) ;
  tRUN->SetBranchAddress("NShowers",&fNShowers) ;
  tRUN->SetBranchAddress("HLAY",fHATM) ;
  tRUN->SetBranchAddress("AATM",fAATM) ;
  tRUN->SetBranchAddress("BATM",fBATM) ;
  tRUN->SetBranchAddress("CATM",fCATM) ;

  for( Int_t i = 0; i < N1; i++ )
   tRUN->GetEntry(i) ;

  TTree* tRUNE = (TTree*)f_in.Get( "tRUNE" ) ;
  const Int_t N2 = tRUNE->GetEntries() ;
  tRUNE->SetBranchAddress("NEvtProcessed",&fNProcessedShowers) ;

 for( Int_t i = 0; i < N2; i++ )
  tRUNE->GetEntry(i) ;
 
}

ReadRUNInfo::~ReadRUNInfo() {;} 


//--------------------------------------------------
//--------------------------------------------------

int ReadRUNInfo::GetRUNNumber() { return fRUNNumber ; }

long int ReadRUNInfo::GetSimulationDate() { return fSimDate ;}
 
double ReadRUNInfo::GetCORSIKAVersion() { return fCORSIKAVersion ;}

int ReadRUNInfo::GetNObsLevels() { return fNObsLevels ;} 

double* ReadRUNInfo::GetObsLevels() 
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fiObsLevels[i]  ;

  return vec ; 
}

double ReadRUNInfo::GetESpectralSlope() { return fSpectralSlope ;}

bool ReadRUNInfo::GetEGS4flag() { return (bool)fEGS4flag ;}

bool ReadRUNInfo::GetNKGflag() { return (bool)fNKGflag ;}

double ReadRUNInfo::GetKinEcutHad() { return fKinEcutHad ;}

double ReadRUNInfo::GetKinEcutMu() { return fKinEcutMu ;}

double ReadRUNInfo::GetKinEcutEl() { return fKinEcutEl ;}

double ReadRUNInfo::GetKinEcutGa() { return fKinEcutGa ;}

double ReadRUNInfo::GetXPINCL() { return fXPINCL ;}

double ReadRUNInfo::GetYPINCL() { return fYPINCL ;}

double ReadRUNInfo::GetZPINCL() { return fZPINCL ;}

double ReadRUNInfo::GetTHINCL() { return fTHINCL ;}

double ReadRUNInfo::GetPHINCL() { return fPHINCL ;}

int ReadRUNInfo::GetNShowers() { return fNShowers ;}

double* ReadRUNInfo::GetATM_H() 
{ 
  static double vec[5] ;

  for(int i = 0; i < 5; i++)
   vec[i] = fHATM[i] ;

  return vec ;
}

double* ReadRUNInfo::GetATM_A()
{ 
  static double vec[5] ;

  for(int i = 0; i < 5; i++)
   vec[i] = fAATM[i] ;

  return vec ;
}

double* ReadRUNInfo::GetATM_B()
{ 
  static double vec[5] ;

  for(int i = 0; i < 5; i++)
   vec[i] = fBATM[i] ;

  return vec ;
}

double* ReadRUNInfo::GetATM_C()
{ 
  static double vec[5] ;

  for(int i = 0; i < 5; i++)
   vec[i] = fCATM[i] ;

  return vec ;
}

int ReadRUNInfo::GetNProcessedShowers() { return fNProcessedShowers ;}
