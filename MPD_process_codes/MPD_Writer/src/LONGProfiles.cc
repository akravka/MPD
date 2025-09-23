//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------

#include "LONGProfiles.h"

using namespace std;

LONGProfiles::LONGProfiles( string inOutDir, string inInputFileName )
{
  OutDir = inOutDir ;
  InputFileName = inInputFileName ;

  string str1     = "DAT" ;
  string str2     = "/"   ;

  size_t length = 0  ;
  size_t remove = 14 ;

  length = InputFileName.length() ;
  remove = InputFileName.find(str1) ;

  fOutFileSuffix = InputFileName.substr(remove,length - remove) ;

  string OutFile = Form( "%s/LONG_%s",OutDir.c_str(),fOutFileSuffix.c_str() ) ;
  f_out_LONG = new TFile( OutFile.c_str(), "RECREATE" ) ;
}

LONGProfiles::~LONGProfiles()
{
  f_out_LONG->Close() ;

  ClearVectors() ;

  delete f_out_LONG ;
}

void LONGProfiles::ReadLONGTTree( int iShower ) 
{
  ClearVectors() ;

  TFile f_in( InputFileName.c_str(), "READ" ) ;
  f_in.cd() ;
  TTree* tLONG = (TTree*)f_in.Get( Form("tLONG_shower%i",iShower ) ) ;
  const Int_t N1 = tLONG->GetEntries() ;

  tLONG->SetBranchAddress("Theta",&fTheta) ;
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
        vec_Depth.push_back(fVerticalDepthiStep[j] / cos(fTheta) ) ;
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

 MakeLongProfiles(iShower) ; 

}

void LONGProfiles::ClearVectors()
{
  vec_VerticalDepth.clear() ;
  vec_Depth.clear() ;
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

void LONGProfiles::MakeLongProfiles(int iShower) 
{ 
  gVertLongProf_Gammas       = new TGraph() ;
  gVertLongProf_Positrons    = new TGraph() ;
  gVertLongProf_Electrons    = new TGraph() ;
  gVertLongProf_AntiMuons    = new TGraph() ;
  gVertLongProf_Muons        = new TGraph() ;
  gVertLongProf_Hadrons      = new TGraph() ;
  gVertLongProf_ChargedParts = new TGraph() ;
  gVertLongProf_Nuclei       = new TGraph() ;
  gVertLongProf_NCherPhotons = new TGraph() ;
  gVertLongProf_EM           = new TGraph() ;
  gVertLongProf_MU           = new TGraph() ;

  gLongProf_Gammas       = new TGraph() ;
  gLongProf_Positrons    = new TGraph() ;
  gLongProf_Electrons    = new TGraph() ;
  gLongProf_AntiMuons    = new TGraph() ;
  gLongProf_Muons        = new TGraph() ;
  gLongProf_Hadrons      = new TGraph() ;
  gLongProf_ChargedParts = new TGraph() ;
  gLongProf_Nuclei       = new TGraph() ;
  gLongProf_NCherPhotons = new TGraph() ;
  gLongProf_EM           = new TGraph() ;
  gLongProf_MU           = new TGraph() ;


  const int N = vec_VerticalDepth.size() ;

  for(int i = 0; i < N; i++)
   {
     double EM = vec_Positrons.at(i) + vec_Electrons.at(i) ;
     double MU = vec_AntiMuons.at(i) + vec_Muons.at(i) ;

     gVertLongProf_Gammas->SetPoint(i, vec_VerticalDepth.at(i), vec_GammaRays.at(i) ) ;
     gVertLongProf_Positrons->SetPoint(i, vec_VerticalDepth.at(i), vec_Positrons.at(i) ) ;
     gVertLongProf_Electrons->SetPoint(i, vec_VerticalDepth.at(i), vec_Electrons.at(i) ) ;
     gVertLongProf_AntiMuons->SetPoint(i, vec_VerticalDepth.at(i), vec_AntiMuons.at(i) ) ; 
     gVertLongProf_Muons->SetPoint(i, vec_VerticalDepth.at(i), vec_Muons.at(i) ) ;
     gVertLongProf_Hadrons->SetPoint(i, vec_VerticalDepth.at(i), vec_Hadrons.at(i) ) ;
     gVertLongProf_ChargedParts->SetPoint(i, vec_VerticalDepth.at(i), vec_ChargedParts.at(i) ) ;
     gVertLongProf_Nuclei->SetPoint(i, vec_VerticalDepth.at(i), vec_Nuclei.at(i) ) ;
     gVertLongProf_NCherPhotons->SetPoint(i, vec_VerticalDepth.at(i), vec_NCherPhotons.at(i) ) ; 
     gVertLongProf_EM->SetPoint(i, vec_VerticalDepth.at(i), EM ) ;
     gVertLongProf_MU->SetPoint(i, vec_VerticalDepth.at(i), MU ) ;


     gLongProf_Gammas->SetPoint(i, vec_Depth.at(i), vec_GammaRays.at(i) ) ;
     gLongProf_Positrons->SetPoint(i, vec_Depth.at(i), vec_Positrons.at(i) ) ;
     gLongProf_Electrons->SetPoint(i, vec_Depth.at(i), vec_Electrons.at(i) ) ;
     gLongProf_AntiMuons->SetPoint(i, vec_Depth.at(i), vec_AntiMuons.at(i) ) ; 
     gLongProf_Muons->SetPoint(i, vec_Depth.at(i), vec_Muons.at(i) ) ;
     gLongProf_Hadrons->SetPoint(i, vec_Depth.at(i), vec_Hadrons.at(i) ) ;
     gLongProf_ChargedParts->SetPoint(i, vec_Depth.at(i), vec_ChargedParts.at(i) ) ;
     gLongProf_Nuclei->SetPoint(i, vec_Depth.at(i), vec_Nuclei.at(i) ) ;
     gLongProf_NCherPhotons->SetPoint(i, vec_Depth.at(i), vec_NCherPhotons.at(i) ) ; 
     gLongProf_EM->SetPoint(i, vec_Depth.at(i), EM ) ;
     gLongProf_MU->SetPoint(i, vec_Depth.at(i), MU ) ;
   }

  f_out_LONG->cd() ;

  gVertLongProf_Gammas->SetName( Form("gVertLongProf_Gammas_shower%i",iShower) ) ;
  gVertLongProf_Positrons->SetName( Form("gVertLongProf_Positrons_shower%i",iShower) ) ;
  gVertLongProf_Electrons->SetName( Form("gVertLongProf_Electrons_shower%i",iShower) ) ;
  gVertLongProf_AntiMuons->SetName( Form("gVertLongProf_AntiMuons_shower%i",iShower) ) ;
  gVertLongProf_Muons->SetName( Form("gVertLongProf_Muons_shower%i",iShower) ) ;
  gVertLongProf_Hadrons->SetName( Form("gVertLongProf_Hadrons_shower%i",iShower) ) ;
  gVertLongProf_ChargedParts->SetName( Form("gVertLongProf_ChargedParts_shower%i",iShower) ) ;
  gVertLongProf_Nuclei->SetName( Form("gVertLongProf_Nuclei_shower%i",iShower) ) ;
  gVertLongProf_NCherPhotons->SetName( Form("gVertLongProf_NCherPhotons_shower%i",iShower) ) ;
  gVertLongProf_EM->SetName( Form("gVertLongProf_EM_shower%i",iShower) ) ;
  gVertLongProf_MU->SetName( Form("gVertLongProf_MU_shower%i",iShower) ) ;

  gVertLongProf_Gammas->SetTitle( Form("#gamma - Shower%i",iShower) ) ;
  gVertLongProf_Positrons->SetTitle( Form("e^{+} - Shower%i",iShower) ) ;
  gVertLongProf_Electrons->SetTitle( Form("e^{-} - Shower%i",iShower) ) ;
  gVertLongProf_AntiMuons->SetTitle( Form("#mu^{+} - Shower%i",iShower) ) ;
  gVertLongProf_Muons->SetTitle( Form("#mu^{-} - Shower%i",iShower) ) ;
  gVertLongProf_Hadrons->SetTitle( Form("Hadrons - Shower%i",iShower) ) ;
  gVertLongProf_ChargedParts->SetTitle( Form("Charged Particles - Shower%i",iShower) ) ;
  gVertLongProf_Nuclei->SetTitle( Form("Nuclei - Shower%i",iShower) ) ;
  gVertLongProf_NCherPhotons->SetTitle( Form("Cherenkov -  Shower%i",iShower) ) ;
  gVertLongProf_EM->SetTitle( Form("e^{#pm} Shower%i",iShower) ) ;
  gVertLongProf_MU->SetTitle( Form("#mu^{#pm} Shower%i",iShower) ) ;

  gVertLongProf_Gammas->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_Positrons->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_Electrons->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_AntiMuons->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_Muons->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_Hadrons->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_ChargedParts->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_Nuclei->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_NCherPhotons->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_EM->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;
  gVertLongProf_MU->GetXaxis()->SetTitle("X^{V} [g cm^{-2}]") ;

  gVertLongProf_Gammas->GetYaxis()->SetTitle("N") ;
  gVertLongProf_Positrons->GetYaxis()->SetTitle("N") ;
  gVertLongProf_Electrons->GetYaxis()->SetTitle("N") ;
  gVertLongProf_AntiMuons->GetYaxis()->SetTitle("N") ;
  gVertLongProf_Muons->GetYaxis()->SetTitle("N") ;
  gVertLongProf_Hadrons->GetYaxis()->SetTitle("N") ;
  gVertLongProf_ChargedParts->GetYaxis()->SetTitle("N") ;
  gVertLongProf_Nuclei->GetYaxis()->SetTitle("N") ;
  gVertLongProf_NCherPhotons->GetYaxis()->SetTitle("N") ;
  gVertLongProf_EM->GetYaxis()->SetTitle("N") ;
  gVertLongProf_MU->GetYaxis()->SetTitle("N") ;


  gVertLongProf_Gammas->Write() ;
  gVertLongProf_Positrons->Write() ;
  gVertLongProf_Electrons->Write() ;
  gVertLongProf_AntiMuons->Write() ;
  gVertLongProf_Muons->Write() ;
  gVertLongProf_Hadrons->Write() ;
  gVertLongProf_ChargedParts->Write() ;
  gVertLongProf_Nuclei->Write() ;
  gVertLongProf_NCherPhotons->Write() ;
  gVertLongProf_EM->Write() ;
  gVertLongProf_MU->Write() ;
 

  gLongProf_Gammas->SetName( Form("gLongProf_Gammas_shower%i",iShower) ) ;
  gLongProf_Positrons->SetName( Form("gLongProf_Positrons_shower%i",iShower) ) ;
  gLongProf_Electrons->SetName( Form("gLongProf_Electrons_shower%i",iShower) ) ;
  gLongProf_AntiMuons->SetName( Form("gLongProf_AntiMuons_shower%i",iShower) ) ;
  gLongProf_Muons->SetName( Form("gLongProf_Muons_shower%i",iShower) ) ;
  gLongProf_Hadrons->SetName( Form("gLongProf_Hadrons_shower%i",iShower) ) ;
  gLongProf_ChargedParts->SetName( Form("gLongProf_ChargedParts_shower%i",iShower) ) ;
  gLongProf_Nuclei->SetName( Form("gLongProf_Nuclei_shower%i",iShower) ) ;
  gLongProf_NCherPhotons->SetName( Form("gLongProf_NCherPhotons_shower%i",iShower) ) ;
  gLongProf_EM->SetName( Form("gLongProf_EM_shower%i",iShower) ) ;
  gLongProf_MU->SetName( Form("gLongProf_MU_shower%i",iShower) ) ;

  gLongProf_Gammas->SetTitle( Form("#gamma - Shower%i",iShower) ) ;
  gLongProf_Positrons->SetTitle( Form("e^{+} - Shower%i",iShower) ) ;
  gLongProf_Electrons->SetTitle( Form("e^{-} - Shower%i",iShower) ) ;
  gLongProf_AntiMuons->SetTitle( Form("#mu^{+} - Shower%i",iShower) ) ;
  gLongProf_Muons->SetTitle( Form("#mu^{-} - Shower%i",iShower) ) ;
  gLongProf_Hadrons->SetTitle( Form("Hadrons - Shower%i",iShower) ) ;
  gLongProf_ChargedParts->SetTitle( Form("Charged Particles - Shower%i",iShower) ) ;
  gLongProf_Nuclei->SetTitle( Form("Nuclei - Shower%i",iShower) ) ;
  gLongProf_NCherPhotons->SetTitle( Form("Cherenkov -  Shower%i",iShower) ) ;
  gLongProf_EM->SetTitle( Form("e^{#pm} Shower%i",iShower) ) ;
  gLongProf_MU->SetTitle( Form("#mu^{#pm} Shower%i",iShower) ) ;

  gLongProf_Gammas->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_Positrons->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_Electrons->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_AntiMuons->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_Muons->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_Hadrons->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_ChargedParts->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_Nuclei->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_NCherPhotons->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_EM->GetXaxis()->SetTitle("X [g cm^{-2}]") ;
  gLongProf_MU->GetXaxis()->SetTitle("X [g cm^{-2}]") ;

  gLongProf_Gammas->GetYaxis()->SetTitle("N") ;
  gLongProf_Positrons->GetYaxis()->SetTitle("N") ;
  gLongProf_Electrons->GetYaxis()->SetTitle("N") ;
  gLongProf_AntiMuons->GetYaxis()->SetTitle("N") ;
  gLongProf_Muons->GetYaxis()->SetTitle("N") ;
  gLongProf_Hadrons->GetYaxis()->SetTitle("N") ;
  gLongProf_ChargedParts->GetYaxis()->SetTitle("N") ;
  gLongProf_Nuclei->GetYaxis()->SetTitle("N") ;
  gLongProf_NCherPhotons->GetYaxis()->SetTitle("N") ;
  gLongProf_EM->GetYaxis()->SetTitle("N") ;
  gLongProf_MU->GetYaxis()->SetTitle("N") ;


  gLongProf_Gammas->Write() ;
  gLongProf_Positrons->Write() ;
  gLongProf_Electrons->Write() ;
  gLongProf_AntiMuons->Write() ;
  gLongProf_Muons->Write() ;
  gLongProf_Hadrons->Write() ;
  gLongProf_ChargedParts->Write() ;
  gLongProf_Nuclei->Write() ;
  gLongProf_NCherPhotons->Write() ;
  gLongProf_EM->Write() ;
  gLongProf_MU->Write() ; 
}

