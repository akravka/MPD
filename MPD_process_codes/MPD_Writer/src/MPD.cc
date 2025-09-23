//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences
//-------------------------------------------------------------------------------

#include "MPD.h"

using namespace std ;

double Round_Digits(double x, int y)
{ 
  return (TMath::Floor((x*(10^y))+0.5)/(10^y)); 
}

//////////////////////////////////////////////////////////////////////////////////////////////
//                                            ***                                           //
//////////////////////////////////////////////////////////////////////////////////////////////


MPD::MPD( string inOutDir, string inInputFileName )
{
  cout << "\n\n***************************** In Apparent MPD TTree *****************************" << endl ;

  OutDir = inOutDir ;
  InputFileName = inInputFileName ;

  string str1     = "DAT" ;
  string str2     = "/"   ;
  string str3     = "CORSIKA_ROOT"   ;

  size_t length = 0  ;
  size_t remove = 14 ;

  length = InputFileName.length() ;
  remove = InputFileName.find(str1) ;

  fOutFileSuffix = InputFileName.substr(remove, length - remove - 5) ;

  string dirName = "" ;
  size_t fdir = InputFileName.rfind(str3) ;
  dirName = InputFileName.substr(fdir + str3.length() + 1, remove - 1 - (fdir + str3.length() + 1)) ;

  cout << "\n\ndirName: " << dirName << endl ;

  fOutFile = Form( "%s/MPD_%s_%s.root", OutDir.c_str(), fOutFileSuffix.c_str(), dirName.c_str() ) ;

  cout << "\n *** WRITING APPARENT MPD OUTPUT FILE " << fOutFile << " ***" << endl ;
  f_out_MPD = new TFile( fOutFile.c_str(), "RECREATE" ) ;

  smear = new TRandom3(time(0)) ;

  Initialize() ;
}


MPD::~MPD()
{
  f_out_MPD->Close() ;

  ClearVectors() ;

  delete smear ;

  delete f_out_MPD ;
}


//--------------------------------------------------
//--------------------------------------------------

void MPD::Initialize()
{
  for( int i = 0; i < 5; i++ ) {

      fHATM[i] = -999999.9 ;
      fAATM[i] = -999999.9 ;
      fBATM[i] = -999999.9 ;
      fCATM[i] = -999999.9 ;
  }

  fTheta       = -999999.9 ;
  fPhi         = -999999.9 ;
  fGroundLevel = -999999.9 ;
  fStartingAltitude = -999999.9 ;

  fB_x         = -999999.9 ;
  fB_z         = -999999.9 ;

  fATMDefined         = 0 ;
  fThetaDefined       = 0 ;
  fPhiDefined         = 0 ;
  fGroundLevelDefined = 0 ;
  fStartingAltitudeDefined = 0 ;

  ClearVectors() ;

  cout << "\n\n  ****************************************************************************************" << endl ;
  cout << "               *** ERROR code in the apparent MPD reconstruction ***" << endl << endl ;
  cout << "                    ***** VALUES FOR RECONSTRUCTED z and X *****" << endl ;
  cout << "    Total delay is negative ---------------------------------------------------  -1000.0 "  << endl ;
  cout << "    Reconstructed zgeom is negative -------------------------------------------   -100.0 "  << endl ;
  cout << "    After first iteraction: ( z <= 0.0 ) --------------------------------------   -200.0 "  << endl ;
  cout << "    After second iteraction: ( z - Delta < 0.0 || z <= 0.0 ) ------------------   -300.0 "  << endl ;
  cout << "    Reconstructed X < 0.0 but ( z - Delta >= 0.0 && z > 0.0 ) -----------------   -400.0 "  << endl ;
  cout << "    Muon did not have enough kinetic energy to reach the AMIGA detectors ------   -500.0 "  << endl ;
  cout << "    Muons with r < 200.0 && r >= 4000.0m --------------------------------------   -550.0 "  << endl << endl ;
  cout << "                   ***** VALUES FOR THE TIME DELAYS *****" << endl ;
  cout << "    Total delay is negative ---------------------------------------------------  -1000.0 "  << endl ;
  cout << "    Muon did not have enough kinetic energy to reach the AMIGA detectors ------   -500.0 "  << endl ;
  cout << "  ****************************************************************************************" << endl ;
  cout << endl ;
}

void MPD::InitTTrreVars()
{
  appMPD.f_wi                      = 0.0 ;
  appMPD.f_wf                      = 0.0 ;
  appMPD.f_hadGen_i                = 0.0 ;
  appMPD.f_hadGen_f                = 0.0 ;
  appMPD.f_x_i                     = 0.0 ;
  appMPD.f_y_i                     = 0.0 ;
  appMPD.f_x_f                     = 0.0 ;
  appMPD.f_y_f                     = 0.0 ;
  appMPD.f_x_i_SP                  = 0.0 ;
  appMPD.f_y_i_SP                  = 0.0 ;
  appMPD.f_x_f_SP                  = 0.0 ;
  appMPD.f_y_f_SP                  = 0.0 ;
  appMPD.f_r_i_SP                  = 0.0 ;
  appMPD.f_r_f_SP                  = 0.0 ;
  appMPD.f_Delta_i                 = 0.0 ;
  appMPD.f_Delta_f                 = 0.0 ;
  appMPD.f_csi_i                   = 0.0 ;
  appMPD.f_csi_f                   = 0.0 ;
  appMPD.f_px_i                    = 0.0 ;
  appMPD.f_py_i                    = 0.0 ;
  appMPD.f_pz_i                    = 0.0 ;
  appMPD.f_px_f                    = 0.0 ;
  appMPD.f_py_f                    = 0.0 ;
  appMPD.f_pz_f                    = 0.0 ;
  appMPD.f_alpha_i                 = 0.0 ;
  appMPD.f_alpha_f                 = 0.0 ;
  appMPD.f_Ei                      = 0.0 ;
  appMPD.f_Ef                      = 0.0 ;
  appMPD.f_ct                      = 0.0 ;
  appMPD.f_ct_rec                  = 0.0 ;
  appMPD.f_zMUADDI                 = 0.0 ;
  appMPD.f_XMUADDI                 = 0.0 ;
  appMPD.f_LogPrimE                = 0.0 ;
  appMPD.f_Zenith                  = 0.0 ;
  appMPD.f_Azimuth                 = 0.0 ;
}

void MPD::ClearVectors()
{
  // General vectors
  vec_wi.clear() ;
  vec_wf.clear() ;

  vec_hadGen_i.clear() ;
  vec_hadGen_f.clear() ;

  // Position vectors
  vec_x_i.clear() ;
  vec_y_i.clear() ;
  vec_x_f.clear() ;
  vec_y_f.clear() ;

  vec_x_i_SP.clear() ;
  vec_y_i_SP.clear() ;
  vec_x_f_SP.clear() ;
  vec_y_f_SP.clear() ;

  vec_r_i_SP.clear() ;
  vec_r_f_SP.clear() ;

  vec_Delta_i.clear() ;
  vec_Delta_f.clear() ;

  vec_csi_i.clear() ;
  vec_csi_f.clear() ;

  // Energy and momentum vectors
  vec_px_i.clear() ;
  vec_py_i.clear() ;
  vec_pz_i.clear() ;

  vec_px_f.clear() ;
  vec_py_f.clear() ;
  vec_pz_f.clear() ;

  vec_alpha_i.clear() ;
  vec_alpha_f.clear() ;

  vec_Ei.clear() ;
  vec_Ef.clear() ;

  // Muons arrival time relative to arrival time fastest particle
  vec_ct.clear() ;
  vec_ct_rec.clear() ;

   // Apparent MPD with MUADDI
  vec_zMUADDI.clear() ;
  vec_XMUADDI.clear() ;

  vec_LogPrimE.clear() ;
  vec_Zenith.clear() ;
  vec_Azimuth.clear() ;
}

void MPD::SetAtmParams( double* fHATM_in,double* fAATM_in,double* fBATM_in,double* fCATM_in )
{
  for(int i = 0; i < 5; i++) {

      fHATM[i] = fHATM_in[i] ;
      fAATM[i] = fAATM_in[i] ;
      fBATM[i] = fBATM_in[i] ;
      fCATM[i] = fCATM_in[i] ;
  }

  fATMDefined = 1 ;

  cout << "Apparent MPD: Setting atmospheric parameters as: " << endl ;
  for(int i = 0; i < 5; i++) {
      cout << "HATM[" << i << "] " << fHATM[i]
	         << "     AATM[" << i << "] " << fAATM[i]
	         << "     BATM[" << i << "] " << fBATM[i]
	         << "     CATM[" << i << "] " << fCATM[i]
	         << endl ;
  }
}

void MPD::SetGeomagneticField(double B_x_in, double B_z_in)
{
  fB_x = B_x_in ;
  fB_z = B_z_in ;
  cout << "Apparent MPD: Setting geomagnetic field components to Bx = " << fB_x
       << " Bz = " << fB_z << " muT" << endl ;
  fGeomagneticFieldDefined = 1 ;
}

void MPD::SetPrimaryTheta(double Theta_in)
{
  fTheta = Theta_in ;
  cout << "Apparent MPD: Setting zenith angle to " << fTheta*TMath::RadToDeg()
       << " deg" << endl ;
  fThetaDefined = 1 ;
}

void MPD::SetPrimaryPhi(double Phi_in)
{
  fPhi = Phi_in ;
  cout << "Apparent MPD: Setting azimuth angle to " << fPhi*TMath::RadToDeg()
       << " deg" << endl ;

  fPhiDefined = 1 ;
}

void MPD::SetGroundLevel(double Ground_in)
{
  fGroundLevel = Ground_in ;
  cout << "Apparent MPD: Setting ground level to " << fGroundLevel
       << " m" << endl ;

  fGroundLevelDefined = 1 ;
}

void MPD::SetStartingAltitude(double StartAltitude)
{
  fStartingAltitude = StartAltitude ;
  cout << "Apparent MPD: Setting starting altitude to " << fStartingAltitude
       << " m" << endl ;

  fStartingAltitudeDefined = 1 ;
}

void MPD::ReadPARTTree( string InputFileName, int iShower )
{
  ClearVectors() ;

  Int_t ID, hadGen, n_obs, muFate ;
  Double_t px, py, pz ;
  Double_t x, y, z ;
  Double_t x_SP, y_SP, r_SP ;
  Double_t t, t_rec ;
  Double_t Delta, csi, alpha, E, w ;

  TFile f_in( InputFileName.c_str(), "READ" ) ;
  f_in.cd() ;
  TTree* tPART = (TTree*)f_in.Get( Form("tPART_shower%i",iShower) ) ;
  const Int_t N = tPART->GetEntries() ;
  cout << "\n\nTotal entries of TTree tPART is " << N << " iShower " << iShower << endl ;

  tPART->SetBranchAddress("ID",&ID) ;
  tPART->SetBranchAddress("hadGen",&hadGen) ;
  tPART->SetBranchAddress("n_obs",&n_obs) ;
  tPART->SetBranchAddress("muFate",&muFate) ;
  tPART->SetBranchAddress("px",&px) ;
  tPART->SetBranchAddress("py",&py) ;
  tPART->SetBranchAddress("pz",&pz) ;
  tPART->SetBranchAddress("z",&z) ;
  tPART->SetBranchAddress("x",&x) ;
  tPART->SetBranchAddress("y",&y) ;
  tPART->SetBranchAddress("x_SP",&x_SP) ;
  tPART->SetBranchAddress("y_SP",&y_SP) ;
  tPART->SetBranchAddress("r_SP",&r_SP) ;
  tPART->SetBranchAddress("t",&t) ;
  tPART->SetBranchAddress("t_rec",&t_rec) ;
  tPART->SetBranchAddress("Delta",&Delta) ;
  tPART->SetBranchAddress("csi",&csi) ;
  tPART->SetBranchAddress("alpha",&alpha) ;
  tPART->SetBranchAddress("E",&E) ;
  tPART->SetBranchAddress("w",&w) ;

  for( Int_t i = 0; i < N; i++ ) {

      tPART->GetEntry(i) ;

      if( ID == 5 || ID == 6 ) {

          double ct = c * t ;
          double ct_rec = c * t_rec ;

	        vec_wf.push_back( w ) ;
	        vec_hadGen_f.push_back( hadGen ) ;

          vec_x_f.push_back( x ) ;
          vec_y_f.push_back( y ) ;

          vec_x_f_SP.push_back( x_SP ) ;
          vec_y_f_SP.push_back( y_SP ) ;

	        vec_r_f_SP.push_back( r_SP ) ;
	        vec_Delta_f.push_back( Delta ) ;
	        vec_csi_f.push_back( csi ) ;

	        vec_ct.push_back( ct ) ;
	        vec_ct_rec.push_back( ct_rec ) ;

	        vec_px_f.push_back( px ) ;
	        vec_py_f.push_back( py ) ;
	        vec_pz_f.push_back( pz ) ;

          vec_alpha_f.push_back(alpha) ;

	        vec_Ef.push_back( E ) ;

      }

      if( ID == 75 || ID == 76 ) {

          MPD_MUADDI(z) ;

          vec_wi.push_back( w ) ;
          vec_hadGen_i.push_back( hadGen ) ;

          vec_x_i.push_back( x ) ;
          vec_y_i.push_back( y ) ;

          vec_x_i_SP.push_back( x_SP ) ;
          vec_y_i_SP.push_back( y_SP ) ;

          vec_r_i_SP.push_back( r_SP ) ;
          vec_Delta_i.push_back( Delta ) ;
          vec_csi_i.push_back( csi ) ;

          vec_px_i.push_back( px ) ;
          vec_py_i.push_back( py ) ;
          vec_pz_i.push_back( pz ) ;

          vec_alpha_i.push_back( alpha ) ;

          vec_Ei.push_back( E ) ;
      }
  } // end of loop in the TTree entries

}

void MPD::FillMPDTree(int iShower, vector<double> Shower_Params)
{
  f_out_MPD->cd() ;

  tMPD = new TTree( Form("tMPD_shower%i",iShower) ,Form("Apparent MPD TTree for shower %i",iShower) ) ;
  tMPD->SetDirectory( f_out_MPD ) ;

  tMPD->Branch( "wi", &appMPD.f_wi ) ;
  tMPD->Branch( "wf", &appMPD.f_wf ) ;

  tMPD->Branch( "hadGen_i", &appMPD.f_hadGen_i ) ;
  tMPD->Branch( "hadGen_f", &appMPD.f_hadGen_f ) ;

  tMPD->Branch( "px_i", &appMPD.f_px_i ) ;
  tMPD->Branch( "py_i", &appMPD.f_py_i ) ;
  tMPD->Branch( "pz_i", &appMPD.f_pz_i ) ;
  tMPD->Branch( "px_f", &appMPD.f_px_f ) ;
  tMPD->Branch( "py_f", &appMPD.f_py_f ) ;
  tMPD->Branch( "pz_f", &appMPD.f_pz_f ) ;

  tMPD->Branch( "alpha_i", &appMPD.f_alpha_i ) ;
  tMPD->Branch( "alpha_f", &appMPD.f_alpha_f ) ;  

  tMPD->Branch( "Ei", &appMPD.f_Ei ) ;
  tMPD->Branch( "Ef", &appMPD.f_Ef ) ;

  tMPD->Branch( "x_i", &appMPD.f_x_i ) ;
  tMPD->Branch( "y_i", &appMPD.f_y_i ) ;
  tMPD->Branch( "x_f", &appMPD.f_x_f ) ;
  tMPD->Branch( "y_f", &appMPD.f_y_f ) ;

  tMPD->Branch( "x_i_SP", &appMPD.f_x_i_SP ) ;
  tMPD->Branch( "y_i_SP", &appMPD.f_y_i_SP ) ;
  tMPD->Branch( "x_f_SP", &appMPD.f_x_f_SP ) ;
  tMPD->Branch( "y_f_SP", &appMPD.f_y_f_SP ) ;

  tMPD->Branch( "r_i_SP", &appMPD.f_r_i_SP ) ;
  tMPD->Branch( "r_f_SP", &appMPD.f_r_f_SP ) ;

  tMPD->Branch( "Delta_i", &appMPD.f_Delta_i ) ;
  tMPD->Branch( "Delta_f", &appMPD.f_Delta_f ) ;

  tMPD->Branch( "csi_i", &appMPD.f_csi_i ) ;
  tMPD->Branch( "csi_f", &appMPD.f_csi_f ) ;

  tMPD->Branch( "ct", &appMPD.f_ct ) ;
  tMPD->Branch( "ct_rec", &appMPD.f_ct_rec ) ;

  tMPD->Branch( "zMUADDI", &appMPD.f_zMUADDI ) ;

  tMPD->Branch( "XMUADDI", &appMPD.f_XMUADDI ) ;

  tMPD->Branch( "LogPrimE", &appMPD.f_LogPrimE ) ;
  tMPD->Branch( "Zenith", &appMPD.f_Zenith ) ;
  tMPD->Branch( "Azimuth", &appMPD.f_Azimuth ) ;

  InitTTrreVars() ;

  cout << "\n\n *** Filling apparent MPD TTree ***" << endl << endl ;

  const int Nvec = vec_wi.size() ;

  for( int i = 0; i < Nvec; i++ ) {

      appMPD.f_wi                      = vec_wi.at(i) ;
      appMPD.f_wf                      = vec_wf.at(i) ;

      appMPD.f_hadGen_i                = vec_hadGen_i.at(i) ;
      appMPD.f_hadGen_f                = vec_hadGen_f.at(i) ;

      appMPD.f_px_i                    = vec_px_i.at(i) ;
      appMPD.f_py_i                    = vec_py_i.at(i) ;
      appMPD.f_pz_i                    = vec_pz_i.at(i) ;
      appMPD.f_px_f                    = vec_px_f.at(i) ;
      appMPD.f_py_f                    = vec_py_f.at(i) ;
      appMPD.f_pz_f                    = vec_pz_f.at(i) ;

      appMPD.f_alpha_i                 = vec_alpha_i.at(i) ;
      appMPD.f_alpha_f                 = vec_alpha_f.at(i) ;

      appMPD.f_Ei                      = vec_Ei.at(i) ;
      appMPD.f_Ef                      = vec_Ef.at(i) ;

      appMPD.f_x_i                     = vec_x_i.at(i) ;
      appMPD.f_y_i                     = vec_y_i.at(i) ;
      appMPD.f_x_f                     = vec_x_f.at(i) ;
      appMPD.f_y_f                     = vec_y_f.at(i) ;

      appMPD.f_x_i_SP                  = vec_x_i_SP.at(i) ;
      appMPD.f_y_i_SP                  = vec_y_i_SP.at(i) ;
      appMPD.f_x_f_SP                  = vec_x_f_SP.at(i) ;
      appMPD.f_y_f_SP                  = vec_y_f_SP.at(i) ;

      appMPD.f_r_i_SP                  = vec_r_i_SP.at(i) ;
      appMPD.f_Delta_i                 = vec_Delta_i.at(i) ;
      appMPD.f_csi_i                   = vec_csi_i.at(i) ;

      appMPD.f_r_f_SP                  = vec_r_f_SP.at(i) ;
      appMPD.f_Delta_f                 = vec_Delta_f.at(i) ;
      appMPD.f_csi_f                   = vec_csi_f.at(i) ;

      appMPD.f_ct                       = vec_ct.at(i) ;
      appMPD.f_ct_rec                   = vec_ct_rec.at(i) ;

      appMPD.f_zMUADDI                  = vec_zMUADDI.at(i) ;

      appMPD.f_XMUADDI                  = vec_XMUADDI.at(i) ;

      if(i == 0)
      {
        appMPD.f_LogPrimE = TMath::Log10( Shower_Params.at(0) ) ;
        appMPD.f_Zenith = Shower_Params.at(1) ;
        appMPD.f_Azimuth = Shower_Params.at(2) ;
      }

      tMPD->Fill() ;
    }

  tMPD->Write() ;


  ClearVectors() ;

  delete tMPD ;

}


void MPD::MPD_MUADDI(double z)
{
  double z_MUADDI = (z - fGroundLevel) / cos(fTheta) ;
  double X_MUADDI = CalculateSlantDepth( z ) ;

  vec_zMUADDI.push_back( z_MUADDI ) ;
  vec_XMUADDI.push_back( X_MUADDI ) ;
}

//////////////////////////////////////////////////////////////////////////
//////////////////////////////////////////////////////////////////////////
// Auxiliary functions

double MPD::CalculateSlantDepth(double h)
{
  if( !fATMDefined || !fThetaDefined ) {

      cout << "ERROR: Atmospheric profile and zenith angle must be defined!\nLeaving!!!" << endl ;
      return -9999999.9 ;
  }

  double X = 0.0 ;
  h = h * 100.0 ; // put the height in cm

  if(h < fHATM[4]) {

      int level = 0 ;

      for( level = 0; level < 4; level++ ) {

          if( h < fHATM[level+1] )
            break ;
      }

      X = fAATM[level] + fBATM[level] * exp( -h / fCATM[level] ) ;
  }

  else
    X = fAATM[4] - fBATM[4] * h / fCATM[4] ;

  if( X > -0.1 && X < 0.0 )
    X = 0.0 ;

  if( X < 0.0 ) {

      cout << "WARNING: In Depth -> depth is " << X ;

      X = -99999.9 ;
      cout << ". Setting it to " << X << endl ;

      return X ;
  }

  X = X / cos(fTheta) ;

  return X ;
}