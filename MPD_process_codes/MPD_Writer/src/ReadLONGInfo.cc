//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#include "ReadLONGInfo.h"

using namespace std;

ReadLONGInfo::ReadLONGInfo( string ROOTFile, int iShower ) 
{
  ClearVectors() ;

  TFile f_in( ROOTFile.c_str(), "READ" ) ;
  f_in.cd() ;
  TTree* tLONG = (TTree*)f_in.Get( Form("tLONG_shower%i",iShower ) ) ;
  const Int_t N1 = tLONG->GetEntries() ;

  tLONG->SetBranchAddress("EvtNumber",&fEvtNumber) ;
  tLONG->SetBranchAddress("PartID",&fPrimPartID) ;
  tLONG->SetBranchAddress("TotalE",&fPrimPartE) ;
  tLONG->SetBranchAddress("NLongBlocksEvt",&fNLongBlocksEvt) ;
  tLONG->SetBranchAddress("iLongBlock",&fiLongBlock) ;
  tLONG->SetBranchAddress("FirstIntHeight",&fFirstIntHeight) ;
  tLONG->SetBranchAddress("Theta",&fTheta) ;
  tLONG->SetBranchAddress("Phi",&fPhi) ;
  tLONG->SetBranchAddress("KinECutoffHad",&fKinEcutoffHad) ;
  tLONG->SetBranchAddress("KinECutoffMu",&fKinEcutoffMu) ;
  tLONG->SetBranchAddress("KinECutoffEm",&fKinEcutoffEl) ;
  tLONG->SetBranchAddress("EcutoffGa",&fKinEcutoffGa) ;
  tLONG->SetBranchAddress("VerticalDepthiStep",fVerticalDepthiStep) ;
  tLONG->SetBranchAddress("GammaRaysiStep",fGammaRaysiStep) ;
  tLONG->SetBranchAddress("PositronsiStep",fPositronsiStep) ;
  tLONG->SetBranchAddress("ElectronsiStep",fElectronsiStep) ;
  tLONG->SetBranchAddress("AntiMuonsiStep",fAntiMuonsiStep) ;
  tLONG->SetBranchAddress("MuonsiStep",fMuonsiStep) ;
  tLONG->SetBranchAddress("HadronsiStep",fHadronsiStep) ;
  tLONG->SetBranchAddress("ChargedPartiStep",fChargedPartiStep) ;
  tLONG->SetBranchAddress("NucleiiStep",fNucleiiStep) ;
  tLONG->SetBranchAddress("NCherPhotonsiStep",fNCherPhotonsiStep) ;

  for( Int_t i = 0; i < N1; i++ )
   {
     tLONG->GetEntry(i) ;
     
     for(Int_t j = 0; j < 26; j++)
      {
        vec_VerticalDepth.push_back(fVerticalDepthiStep[j]) ;
        vec_GammaRays.push_back(fGammaRaysiStep[j]) ;
        vec_Positrons.push_back(fPositronsiStep[j]) ;
        vec_Electrons.push_back(fElectronsiStep[j]) ;
        vec_AntiMuons.push_back(fAntiMuonsiStep[j]) ;
        vec_Muons.push_back(fMuonsiStep[j]) ;
        vec_Hadrons.push_back(fHadronsiStep[j]) ; 
        vec_ChargedParts.push_back(fChargedPartiStep[j]) ;
        vec_Nuclei.push_back(fNucleiiStep[j]) ; 
        vec_NCherPhotons.push_back(fNCherPhotonsiStep[j]) ; 
      }
   }
}

ReadLONGInfo::~ReadLONGInfo() {;} 

void ReadLONGInfo::ClearVectors()
{
  vec_VerticalDepth.clear() ;
  vec_GammaRays.clear() ;
  vec_Positrons.clear() ;
  vec_Electrons.clear() ;
  vec_AntiMuons.clear() ;
  vec_Muons.clear() ;
  vec_Hadrons.clear() ;
  vec_ChargedParts.clear() ;
  vec_Nuclei.clear() ;
  vec_NCherPhotons.clear() ;
}
//--------------------------------------------------
//--------------------------------------------------

int ReadLONGInfo::GetEVTNumber() { return fEvtNumber ; }

int ReadLONGInfo::GetPrimPartID() { return fPrimPartID ;}
 
double ReadLONGInfo::GetPrimEnergy() { return fPrimPartE ;}

int ReadLONGInfo::GetNLongBlocksEvt() { return fNLongBlocksEvt ; } 

int ReadLONGInfo::GetiLongBlock() { return fiLongBlock ; }

double ReadLONGInfo::GetFirstIntHeight() { return fFirstIntHeight ;}

double ReadLONGInfo::GetTheta() { return fTheta ;}

double ReadLONGInfo::GetPhi() { return fPhi ;}

double ReadLONGInfo::GetKinEcutHad() { return fKinEcutoffHad ; }

double ReadLONGInfo::GetKinEcutMu() { return fKinEcutoffMu ; }

double ReadLONGInfo::GetKinEcutEl() { return fKinEcutoffEl ; }

double ReadLONGInfo::GetKinEcutGa() { return fKinEcutoffGa ; }

vector <double> ReadLONGInfo::GetVerticalDepth() { return vec_VerticalDepth ; }

vector <double> ReadLONGInfo::GetGammaRays() { return vec_GammaRays ; }

vector <double> ReadLONGInfo::GetPositrons() { return vec_Positrons ; }

vector <double> ReadLONGInfo::GetElectrons() { return vec_Electrons ; }

vector <double> ReadLONGInfo::GetAntiMuons() { return vec_AntiMuons ; }

vector <double> ReadLONGInfo::GetMuons() { return vec_Muons ; }

vector <double> ReadLONGInfo::GetHadrons() { return vec_Hadrons ; }

vector <double> ReadLONGInfo::GetChargedParts() { return vec_ChargedParts ; }

vector <double> ReadLONGInfo::GetNuclei() { return vec_Nuclei ; }

vector <double> ReadLONGInfo::GetNCherPhotons() { return vec_NCherPhotons ; }


