//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#include "ParticleHistograms.h"

using namespace std;

ParticleHistograms::ParticleHistograms( string inOutDir, string inInputFileName ) 
{
  OutDir = inOutDir ;
  InputFileName = inInputFileName ;

  string str1     = "DAT" ;
  string str2     = "/"   ;

  size_t length = 0  ;
  size_t remove = 14 ;

  length = InputFileName.length() ;
  remove = InputFileName.find(str1) ;

  OutFileSuffix = InputFileName.substr(remove,length - remove) ;

  string OutFile = Form( "%s/PART_%s",OutDir.c_str(),OutFileSuffix.c_str() ) ;
  f_out_PART = new TFile( OutFile.c_str(), "RECREATE" ) ;
 
}

ParticleHistograms::~ParticleHistograms() 
{  
  f_out_PART->Close() ;
} 


//--------------------------------------------------
//--------------------------------------------------

void ParticleHistograms::ReadPARTTree( string TTreeName, int iShower )
{
  TH1D* hPartID    = new TH1D( Form("hPartID_shower%02i",iShower),"Particle ID;Particle ID;# counts",100,0.0,100.0) ;


  TH1D* hLDF_GP    = new TH1D( Form("hLDF_GP_shower%02i",iShower),"All - Ground Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;
  TH1D* hLDF_GP_ga = new TH1D( Form("hLDF_GP_ga_shower%02i",iShower),"#gamma - Ground Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;
  TH1D* hLDF_GP_el = new TH1D( Form("hLDF_GP_el_shower%02i",iShower),"e^{#pm} - Ground Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;
  TH1D* hLDF_GP_mu = new TH1D( Form("hLDF_GP_mu_shower%02i",iShower),"#mu^{#pm} - Ground Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;

  TH1D* hLDF_SP    = new TH1D( Form("hLDF_SP_shower%02i",iShower),"All - Shower Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;
  TH1D* hLDF_SP_ga = new TH1D( Form("hLDF_SP_ga_shower%02i",iShower),"#gamma - Shower Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;
  TH1D* hLDF_SP_el = new TH1D( Form("hLDF_SP_el_shower%02i",iShower),"e^{#pm} - Shower Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;
  TH1D* hLDF_SP_mu = new TH1D( Form("hLDF_SP_mu_shower%02i",iShower),"#mu^{#pm} - Shower Plane;r [m];#rho [m^{-1}]",500,0.0,5000.0) ;


  TH2D* hcore_GP    = new TH2D( Form("hcore_GP_shower%02i",iShower),"All - Ground Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;
  TH2D* hcore_GP_ga = new TH2D( Form("hcore_GP_ga_shower%02i",iShower),"#gamma - Ground Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;
  TH2D* hcore_GP_el = new TH2D( Form("hcore_GP_el_shower%02i",iShower),"e^{#pm} - Ground Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;
  TH2D* hcore_GP_mu = new TH2D( Form("hcore_GP_mu_shower%02i",iShower),"#mu^{#pm} - Ground Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;

  TH2D* hcore_SP    = new TH2D( Form("hcore_SP_shower%02i",iShower),"All - Shower Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;
  TH2D* hcore_SP_ga = new TH2D( Form("hcore_SP_ga_shower%02i",iShower),"#gamma - Shower Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;
  TH2D* hcore_SP_el = new TH2D( Form("hcore_SP_el_shower%02i",iShower),"e^{#pm} - Shower Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;
  TH2D* hcore_SP_mu = new TH2D( Form("hcore_SP_mu_shower%02i",iShower),"#mu^{#pm} - Shower Plane;x [m];y [m]",200,-5000.0,5000.0,500,-5000.0,5000.0) ;


  TH3D* hp_vs_rSP_vs_zeta    = new TH3D( Form("hp_vs_rSP_vs_zeta_shower%02i",iShower),"p #gamma e^{#pm} #mu^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ;  
  TH3D* hp_vs_rSP_vs_zeta_ga = new TH3D( Form("hp_vs_rSP_vs_zeta_ga_shower%02i",iShower),"p #gamma;r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
  TH3D* hp_vs_rSP_vs_zeta_el = new TH3D( Form("hp_vs_rSP_vs_zeta_el_shower%02i",iShower),"p e^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
  TH3D* hp_vs_rSP_vs_zeta_mu = new TH3D( Form("hp_vs_rSP_vs_zeta_mu_shower%02i",iShower),"p #mu^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 

  TH3D* hppar_vs_rSP_vs_zeta    = new TH3D( Form("hppar_vs_rSP_vs_zeta_shower%02i",iShower),"p_{par} #gamma e^{#pm} #mu^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
  TH3D* hppar_vs_rSP_vs_zeta_ga = new TH3D( Form("hppar_vs_rSP_vs_zeta_ga_shower%02i",iShower),"p_{par} #gamma;r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ;
  TH3D* hppar_vs_rSP_vs_zeta_el = new TH3D( Form("hppar_vs_rSP_vs_zeta_el_shower%02i",iShower),"p_{par} e^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
  TH3D* hppar_vs_rSP_vs_zeta_mu = new TH3D( Form("hppar_vs_rSP_vs_zeta_mu_shower%02i",iShower),"p_{par} #mu^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
 
  TH3D* hpt_vs_rSP_vs_zeta    = new TH3D( Form("hpt_vs_rSP_vs_zeta_shower%02i",iShower),"p_{t} #gamma e^{#pm} #mu^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
  TH3D* hpt_vs_rSP_vs_zeta_ga = new TH3D( Form("hpt_vs_rSP_vs_zeta_ga_shower%02i",iShower),"p_{t} #gamma;r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
  TH3D* hpt_vs_rSP_vs_zeta_el = new TH3D( Form("hpt_vs_rSP_vs_zeta_el_shower%02i",iShower),"p_{t} e^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ;
  TH3D* hpt_vs_rSP_vs_zeta_mu = new TH3D( Form("hpt_vs_rSP_vs_zeta_mu_shower%02i",iShower),"p_{t} #mu^{#pm};r_{SP} [m];log_{10}[p / GeV/c];#zeta (deg)",100,0.0,5000.0,500,-4.0,6.0,190,-190.0,190.0) ; 
 
  Int_t ID, hadGen, n_obs, muFate ;
  Double_t px, py, pz ;
  Double_t x, y, z ;
  Double_t x_SP, y_SP, r_SP ;
  Double_t t, t_rec ;
  Double_t Delta, csi, E, w ;

  TFile f_in( InputFileName.c_str(), "READ" ) ;
  f_in.cd() ;
  TTree* tPART = (TTree*)f_in.Get( TTreeName.c_str() ) ;
  const Int_t N = tPART->GetEntries() ;  
  cout << "\n\nN entries of TTree tPART is " << N << endl ;

  tPART->SetBranchAddress("ID",&ID) ;
  tPART->SetBranchAddress("hadGen",&hadGen) ;
  tPART->SetBranchAddress("n_obs",&n_obs) ; 
  tPART->SetBranchAddress("muFate",&muFate) ;
  tPART->SetBranchAddress("px",&px) ;
  tPART->SetBranchAddress("py",&py) ;
  tPART->SetBranchAddress("pz",&pz) ;
  tPART->SetBranchAddress("x",&x) ;
  tPART->SetBranchAddress("y",&y) ;
  tPART->SetBranchAddress("z",&z) ;
  tPART->SetBranchAddress("x_SP",&x_SP) ;
  tPART->SetBranchAddress("y_SP",&y_SP) ;
  tPART->SetBranchAddress("r_SP",&r_SP) ;
  tPART->SetBranchAddress("t",&t) ;
  tPART->SetBranchAddress("t_rec",&t_rec) ;
  tPART->SetBranchAddress("Delta",&Delta) ;
  tPART->SetBranchAddress("csi",&csi) ;
  tPART->SetBranchAddress("E",&E) ;
  tPART->SetBranchAddress("w",&w) ;

  for( Int_t i = 0; i < N; i++ )
   {
     tPART->GetEntry(i) ;

     hadGen = hadGen * 10 + n_obs ;
    
     hPartID->Fill(ID,w) ;

     // LDF 
     if( ID == 1 || ID == 2 || ID == 3 || ID == 5 || ID == 6 )
      {
        double r    = sqrt( (x*x) + (y*y) ) ;
        double r_SP = sqrt( (x_SP*x_SP) + (y_SP*y_SP) ) ;

        hLDF_GP->Fill(r,w) ;
        hLDF_SP->Fill(r_SP,w) ;

        if( ID == 1)
         {
           hLDF_GP_ga->Fill(r,w) ;
           hLDF_SP_ga->Fill(r_SP,w) ;
         }

        if( ID == 2 || ID == 3 )
         {
           hLDF_GP_el->Fill(r,w) ;
           hLDF_SP_el->Fill(r_SP,w) ;
         }

        if( ID == 5 || ID == 6 )
         {
           hLDF_GP_mu->Fill(r,w) ; 
           hLDF_SP_mu->Fill(r_SP,w) ;
         }
      }

     // Core position
     if( ID == 1 || ID == 2 || ID == 3 || ID == 5 || ID == 6 )
      {
        hcore_GP->Fill(x,y,w) ;
        hcore_SP->Fill(x_SP,y_SP,w) ;

        if( ID == 1)
         {
           hcore_GP_ga->Fill(x,y,w) ;
           hcore_SP_ga->Fill(x_SP,y_SP,w) ;
         }

        if( ID == 2 || ID == 3 )
         {
           hcore_GP_el->Fill(x,y,w) ;
           hcore_SP_el->Fill(x_SP,y_SP,w) ;
         }

        if( ID == 5 || ID == 6 )
         {
           hcore_GP_mu->Fill(x,y,w) ; 
           hcore_SP_mu->Fill(x_SP,y_SP,w) ;
         }
      }

     // Momentum distributions vs core distance
     if( ID == 1 || ID == 2 || ID == 3 || ID == 5 || ID == 6 || 
         ID == 75 || ID == 76 || ID == 85 || ID == 86 || ID == 95 || ID == 96 )
      {
        double p    = sqrt( (px*px) + (py*py) + (pz*pz) ) ;
        double pt   = sqrt( (px*px) + (py*py) ) ;
        double r_SP = sqrt( (x_SP*x_SP) + (y_SP*y_SP) ) ;
        double zeta = atan2(y_SP,x_SP) * TMath::RadToDeg() ;

        if( ID == 1 || ID == 2 || ID == 3 || ID == 5 || ID == 6 )
         {
           hp_vs_rSP_vs_zeta->Fill(r_SP,p,zeta,w) ;
           hppar_vs_rSP_vs_zeta->Fill(r_SP,pz,zeta,w) ;
           hpt_vs_rSP_vs_zeta->Fill(r_SP,pt,zeta,w) ;
         }

        if( ID == 1)
         {
           hp_vs_rSP_vs_zeta_ga->Fill(r_SP,p,zeta,w) ;
           hppar_vs_rSP_vs_zeta_ga->Fill(r_SP,pz,zeta,w) ;
           hpt_vs_rSP_vs_zeta_ga->Fill(r_SP,pt,zeta,w) ;
         }

        if( ID == 2 || ID == 3 )
         {
           hp_vs_rSP_vs_zeta_el->Fill(r_SP,p,zeta,w) ;
           hppar_vs_rSP_vs_zeta_el->Fill(r_SP,pz,zeta,w) ;
           hpt_vs_rSP_vs_zeta_el->Fill(r_SP,pt,zeta,w) ;
         }

        if( ID == 5 || ID == 6 )
         {
           hp_vs_rSP_vs_zeta_mu->Fill(r_SP,p,zeta,w) ;
           hppar_vs_rSP_vs_zeta_mu->Fill(r_SP,pz,zeta,w) ;
           hpt_vs_rSP_vs_zeta_mu->Fill(r_SP,pt,zeta,w) ;
         }

      }

   }

  f_out_PART->cd() ;
  hPartID->Write() ;
  hLDF_GP->Write() ;
  hLDF_GP_ga->Write() ;
  hLDF_GP_el->Write() ;
  hLDF_GP_mu->Write() ;
  hLDF_SP->Write() ;
  hLDF_SP_ga->Write() ;
  hLDF_SP_el->Write() ;
  hLDF_SP_mu->Write() ;
  hcore_GP->Write() ;
  hcore_GP_ga->Write() ;
  hcore_GP_el->Write() ;
  hcore_GP_mu->Write() ;
  hcore_SP->Write() ;
  hcore_SP_ga->Write() ;
  hcore_SP_el->Write() ;
  hcore_SP_mu->Write() ;
  hp_vs_rSP_vs_zeta->Write() ;
  hp_vs_rSP_vs_zeta_ga->Write() ;
  hp_vs_rSP_vs_zeta_el->Write() ;
  hp_vs_rSP_vs_zeta_mu->Write() ;
  hppar_vs_rSP_vs_zeta->Write() ;
  hppar_vs_rSP_vs_zeta_ga->Write() ;
  hppar_vs_rSP_vs_zeta_el->Write() ;
  hppar_vs_rSP_vs_zeta_mu->Write() ;
  hpt_vs_rSP_vs_zeta->Write() ;
  hpt_vs_rSP_vs_zeta_ga->Write() ;
  hpt_vs_rSP_vs_zeta_el->Write() ;
  hpt_vs_rSP_vs_zeta_mu->Write() ;


  delete hPartID ;
  delete hLDF_GP ;
  delete hLDF_GP_ga ;
  delete hLDF_GP_el ;
  delete hLDF_GP_mu ;
  delete hLDF_SP ;
  delete hLDF_SP_ga ;
  delete hLDF_SP_el ;
  delete hLDF_SP_mu ;
  delete hcore_GP ;
  delete hcore_GP_ga ;
  delete hcore_GP_el ;
  delete hcore_GP_mu ;
  delete hcore_SP ;
  delete hcore_SP_ga ;
  delete hcore_SP_el ;
  delete hcore_SP_mu ;
  delete hp_vs_rSP_vs_zeta ;
  delete hp_vs_rSP_vs_zeta_ga ;
  delete hp_vs_rSP_vs_zeta_el ;
  delete hp_vs_rSP_vs_zeta_mu ;
  delete hppar_vs_rSP_vs_zeta ;
  delete hppar_vs_rSP_vs_zeta_ga ;
  delete hppar_vs_rSP_vs_zeta_el ;
  delete hppar_vs_rSP_vs_zeta_mu ;
  delete hpt_vs_rSP_vs_zeta ;
  delete hpt_vs_rSP_vs_zeta_ga ;
  delete hpt_vs_rSP_vs_zeta_el ;
  delete hpt_vs_rSP_vs_zeta_mu ;
 
}


void ParticleHistograms::ReadMotherPARTTree( string TTreeName, int iShower )
{
  Int_t ID, hadGen, n_obs ;
  Double_t px, py, pz ;
  Double_t x, y, z ;
  Double_t E, w ; 

  TFile f( InputFileName.c_str(), "READ" ) ;
  f.cd() ;
  TTree* tMotherPART = (TTree*)f.Get( TTreeName.c_str() ) ;
  const Int_t N = tMotherPART->GetEntries() ; 
  cout << "N entries of TTree tMotherPART is " << N << endl ;

  tMotherPART->SetBranchAddress("ID",&ID) ;
  tMotherPART->SetBranchAddress("hadGen",&hadGen) ;
  tMotherPART->SetBranchAddress("n_obs",&n_obs) ;
  tMotherPART->SetBranchAddress("px",&px) ;
  tMotherPART->SetBranchAddress("py",&py) ;
  tMotherPART->SetBranchAddress("pz",&pz) ;
  tMotherPART->SetBranchAddress("x",&x) ;
  tMotherPART->SetBranchAddress("y",&y) ;
  tMotherPART->SetBranchAddress("z",&z) ;
  tMotherPART->SetBranchAddress("E",&E) ;
  tMotherPART->SetBranchAddress("w",&w) ;

  for( Int_t i = 0; i < N; i++ )
   {
     tMotherPART->GetEntry(i) ;

   } 
}


void ParticleHistograms::ReadGrdMotherPARTTree( string TTreeName, int iShower )
{
  Int_t ID, hadGen, n_obs ;
  Double_t px, py, pz ;
  Double_t GenCtrMother, PenetrationDepth, Minusz ;
  Double_t E, w ; 

  TFile f( InputFileName.c_str(), "READ" ) ;
  f.cd() ;
  TTree* tGrdMotherPART = (TTree*)f.Get( TTreeName.c_str() ) ;
  const Int_t N = tGrdMotherPART->GetEntries() ; 
  cout << "N entries of TTree tGrdMotherPART is " << N << endl ;

  tGrdMotherPART->SetBranchAddress("ID",&ID) ;
  tGrdMotherPART->SetBranchAddress("hadGen",&hadGen) ;
  tGrdMotherPART->SetBranchAddress("n_obs",&n_obs) ;
  tGrdMotherPART->SetBranchAddress("px",&px) ;
  tGrdMotherPART->SetBranchAddress("py",&py) ;
  tGrdMotherPART->SetBranchAddress("pz",&pz) ;
  tGrdMotherPART->SetBranchAddress("GenCtrMother",&GenCtrMother) ;
  tGrdMotherPART->SetBranchAddress("PenetrationDepth",&PenetrationDepth) ;
  tGrdMotherPART->SetBranchAddress("Minusz",&Minusz) ;
  tGrdMotherPART->SetBranchAddress("E",&E) ;
  tGrdMotherPART->SetBranchAddress("w",&w) ;

  for( Int_t i = 0; i < N; i++ )
   {
     tGrdMotherPART->GetEntry(i) ;

   } 
}


