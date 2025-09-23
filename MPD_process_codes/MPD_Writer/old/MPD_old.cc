//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences
//-------------------------------------------------------------------------------

#include "MPD_old.h"

using namespace std ;

double Round_Digits(double x, int y)
{ 
  return (TMath::Floor((x*(10^y))+0.5)/(10^y)); 
}

// Explicit calculation of the average kinematic delay as described in (astro-ph/0311223)

//Equation 33 (astro-ph/0311223)
//Gives initial energy of muons given that they travelled a distance l
//in an atmosphere of constant density

double E_t(double t,double l)
{
  double m0_mu2 = MUONMASS * MUONMASS ;
  return 0.5 * pk * l * ( 1 + sqrt( 1 + 2 * m0_mu2/(pk * pk * l * c * t) ) );
}

//Derivative of Equation 33 (above)
double dEdt(double t,double l)
{
  double m0_mu2 = MUONMASS * MUONMASS ;
  return 0.5 * pk * l * 1/sqrt( 1 + 2 * m0_mu2 / ( pk * pk * l * c * t) ) * m0_mu2 / (pk * pk * l * c * t * t);
}

//initial spectrum Equation 10 (astro-ph/0311223)
double dNdE(double E,double l,double r, double Eth)
{
  if (E < pk * l + Eth || l <= 0 || r >= l)
    return 0; //ENERGY CUT HERE!!!

  return pow(E,-gam - kappa + lambda + 1) * pow(E - pk * l,kappa)*exp(-E * r/(l * ptc));
}

//final spectrum Equation 11 (astro-ph/0311223)
double dNdEf(double Ef,double l,double r, double Eth)
{
  double E = Ef + pk * l;
  return dNdE(E,l,r,Eth);
}

double dNdlogE(double logE,double l,double r, double Eth)
{
  double E = pow(10,logE);
  return E * log(10) * dNdE(E,l,r,Eth);
}

double dNdlogEf(double logEf,double l,double r, double Eth)
{
  double Ef = pow(10,logEf);
  return Ef * log(10) * dNdEf(Ef,l,r,Eth);
}

//Initial energy spectrum of observed muons function (ie, energy at production)
double fdNdlogE(double *logE,double *p)
{
  return dNdlogE(logE[0],p[0],p[1],p[2]);
}

//Final energy spectrum function
double fdNdlogEf(double *logEf,double *p)
{
  return dNdlogEf(logEf[0],p[0],p[1],p[2]);
}

double dNdt_e(double t,double l,double r,double Eth)
{
  if(t <= 0)
    return 0 ;

  else
    return dNdE(E_t(t,l),l,r,Eth)*dEdt(t,l);
}

//Variable t, Parameters: [0] l, [1] r, and [2] Ethreshold
double ftdNdt_e(double *t,double *r)
{
  return t[0] * dNdt_e(t[0],r[0],r[1],r[2]);
}

//Variable t, Parameters: [0] l, [1] r, and [2] Ethreshold
double fdNdt_e(double *t,double *r)
{
  return dNdt_e(t[0],r[0],r[1],r[2]);
}

double dNdlogt_e(double logt,double l,double r,double Eth)
{
  double t = pow(10,logt);
  return t * log(10) * dNdt_e(t,l,r,Eth);
}

double fdNdlogt_e(double *logt,double *r)
{
  return dNdlogt_e(logt[0],r[0],r[1],r[2]);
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

  fEcut_AMIGA_1_3 = 0.0 ;
  fEcut_AMIGA_2_3 = 0.0 ;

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
  appMPD.f_x_extrap_geom           = 0.0 ;
  appMPD.f_y_extrap_geom           = 0.0 ;
  appMPD.f_x_extrap_geom_SP        = 0.0 ;
  appMPD.f_y_extrap_geom_SP        = 0.0 ;
  appMPD.f_alpha_geomag_x          = 0.0 ;
  appMPD.f_alpha_geomag_y          = 0.0 ;
  appMPD.f_x_extrap_geom_geomag    = 0.0 ;
  appMPD.f_y_extrap_geom_geomag    = 0.0 ;
  appMPD.f_x_extrap_geom_geomag_SP = 0.0 ;
  appMPD.f_y_extrap_geom_geomag_SP = 0.0 ;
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
  appMPD.f_Ekinmu_AMIGA_1_3        = 0.0 ;
  appMPD.f_Ekinmu_AMIGA_2_3        = 0.0 ;
  appMPD.f_Ekinthmu_AMIGA_1_3      = 0.0 ;
  appMPD.f_Ekinthmu_AMIGA_2_3      = 0.0 ;
  appMPD.f_ct                      = 0.0 ;
  appMPD.f_ct_rec                  = 0.0 ;
  appMPD.f_cte_param               = 0.0 ;
  appMPD.f_cte_SD                  = 0.0 ;
  appMPD.f_cte_muEth_AMIGA_1_3     = 0.0 ;
  appMPD.f_cte_Eth_AMIGA_1_3       = 0.0 ;
  appMPD.f_cte_muEth_AMIGA_2_3     = 0.0 ;
  appMPD.f_cte_Eth_AMIGA_2_3       = 0.0 ;
  appMPD.f_MCcteps                 = 0.0 ;
  appMPD.f_MCctg                   = 0.0 ;
  appMPD.f_MCctgII                 = 0.0 ;
  appMPD.f_MCctE                   = 0.0 ;
  appMPD.f_MCcteps_l_true          = 0.0 ;
  appMPD.f_MCctg_l_true            = 0.0 ;
  appMPD.f_MCctgII_l_true          = 0.0 ;
  appMPD.f_MCctE_l_true            = 0.0 ;
  appMPD.f_zMUADDI                 = 0.0 ;
  appMPD.f_zgeom                   = 0.0 ;
  appMPD.f_z_te_param              = 0.0 ;
  appMPD.f_z_SD                    = 0.0 ;
  appMPD.f_z_muEth_AMIGA_1_3       = 0.0 ;
  appMPD.f_z_Eth_AMIGA_1_3         = 0.0 ;
  appMPD.f_z_muEth_AMIGA_2_3       = 0.0 ;
  appMPD.f_z_Eth_AMIGA_2_3         = 0.0 ;
  appMPD.f_z_MC_ctg                = 0.0 ;
  appMPD.f_z_MC_ctgII              = 0.0 ;
  appMPD.f_z_MC_ctg_l_true         = 0.0 ;
  appMPD.f_z_MC_ctgII_l_true       = 0.0 ;
  appMPD.f_XMUADDI                 = 0.0 ;
  appMPD.f_Xgeom                   = 0.0 ;
  appMPD.f_X_te_param              = 0.0 ;
  appMPD.f_X_SD                    = 0.0 ;
  appMPD.f_X_muEth_AMIGA_1_3       = 0.0 ;
  appMPD.f_X_Eth_AMIGA_1_3         = 0.0 ;
  appMPD.f_X_muEth_AMIGA_2_3       = 0.0 ;
  appMPD.f_X_Eth_AMIGA_2_3         = 0.0 ;
  appMPD.f_X_MC_ctg                = 0.0 ;
  appMPD.f_X_MC_ctgII              = 0.0 ;
  appMPD.f_X_MC_ctg_l_true         = 0.0 ;
  appMPD.f_X_MC_ctgII_l_true       = 0.0 ;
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

  // Position vectors - extrapolate muon trajectory to ground
  vec_x_extrap_geom.clear() ;
  vec_y_extrap_geom.clear() ;
  vec_x_extrap_geom_SP.clear() ;
  vec_y_extrap_geom_SP.clear() ;

  vec_alpha_geomag_x.clear() ;
  vec_alpha_geomag_y.clear() ;

  vec_x_extrap_geom_geomag.clear() ;
  vec_y_extrap_geom_geomag.clear() ;
  vec_x_extrap_geom_geomag_SP.clear() ;
  vec_y_extrap_geom_geomag_SP.clear() ;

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

  vec_Ekinmu_AMIGA_1_3.clear() ;
  vec_Ekinmu_AMIGA_2_3.clear() ;

  vec_Ekinthmu_AMIGA_1_3.clear() ;
  vec_Ekinthmu_AMIGA_2_3.clear() ;

  // Muons arrival time relative to arrival time fastest particle
  vec_ct.clear() ;
  vec_ct_rec.clear() ;

   // Apparent MPD with MUADDI
  vec_zMUADDI.clear() ;
  vec_XMUADDI.clear() ;

  // Apparent MPD considering only the geometric delay contribution
  vec_zgeom.clear() ;
  vec_Xgeom.clear() ;

  // Apparent MPD reconstructed with MC values
  vec_z_MC_ctg.clear() ;
  vec_X_MC_ctg.clear() ;

  vec_z_MC_ctgII.clear() ;
  vec_X_MC_ctgII.clear() ;

  vec_z_MC_ctg_l_true.clear() ;
  vec_X_MC_ctg_l_true.clear() ;

  vec_z_MC_ctgII_l_true.clear() ;
  vec_X_MC_ctgII_l_true.clear() ;

  // For MPDCalc_StdSDparam
  vec_cte_param.clear() ;
  vec_z_te_param.clear() ;
  vec_X_te_param.clear() ;

  // For MPDCalc_Old
  vec_cte_SD.clear() ;
  vec_z_SD.clear() ;
  vec_X_SD.clear() ;

  // AMIGA @ 1.3m muon-by-muon Eth
  vec_cte_muEth_AMIGA_1_3.clear() ;
  vec_z_muEth_AMIGA_1_3.clear() ;
  vec_X_muEth_AMIGA_1_3.clear() ;

  // AMIGA @ 2.3m muon-by-muon Eth
  vec_cte_muEth_AMIGA_2_3.clear() ;
  vec_z_muEth_AMIGA_2_3.clear() ;
  vec_X_muEth_AMIGA_2_3.clear() ;

  // AMIGA @ 1.3m Eth / cos(theta)
  vec_cte_Eth_AMIGA_1_3.clear() ;
  vec_z_Eth_AMIGA_1_3.clear() ;
  vec_X_Eth_AMIGA_1_3.clear() ;

  // AMIGA @ 2.3m Eth / cos(theta)
  vec_cte_Eth_AMIGA_2_3.clear() ;
  vec_z_Eth_AMIGA_2_3.clear() ;
  vec_X_Eth_AMIGA_2_3.clear() ;

  // MC Time delays
  vec_MCcteps.clear() ;
  vec_MCctg.clear() ;
  vec_MCctgII.clear() ;
  vec_MCctE.clear() ;

  // MC Time delays from l_true
  vec_MCcteps_l_true.clear() ;
  vec_MCctg_l_true.clear() ;
  vec_MCctgII_l_true.clear() ;
  vec_MCctE_l_true.clear() ;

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

double MPD::GetEcut_AMIGA_1_3(){ return fEcut_AMIGA_1_3 ; }

double MPD::GetEcut_AMIGA_2_3(){ return fEcut_AMIGA_2_3 ; }


void MPD::ReadPARTTree( string InputFileName, int iShower )
{
  ClearVectors() ;

  fEcut_AMIGA_1_3 = ApproxMuonEkinAtAMIGA(1.3E2) ;
  fEcut_AMIGA_2_3 = ApproxMuonEkinAtAMIGA(2.3E2) ;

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

	        // Energy cut of muons knowing exactly its 3-momenta
	        double Eth_muon_AMIGA_1_3 = CalculateMuonEthAtAMIGA( E, px, py, pz, 1.3E2 ) ;
	        double Eth_muon_AMIGA_2_3 = CalculateMuonEthAtAMIGA( E, px, py, pz, 2.3E2 ) ;

	        vec_Ekinthmu_AMIGA_1_3.push_back( Eth_muon_AMIGA_1_3 ) ;
	        vec_Ekinthmu_AMIGA_2_3.push_back( Eth_muon_AMIGA_2_3 ) ;

	        // Know if the muon is energetic enough to reach the AMIGA detectors with E > Eth_muon
	        double Ekin_muon_AMIGA_1_3 = CalculateMuonEkinAtAMIGA( E, px, py, pz, 1.3E2 ) ;
	        double Ekin_muon_AMIGA_2_3 = CalculateMuonEkinAtAMIGA( E, px, py, pz, 2.3E2 ) ;

	        vec_Ekinmu_AMIGA_1_3.push_back( Ekin_muon_AMIGA_1_3 ) ;
	        vec_Ekinmu_AMIGA_2_3.push_back( Ekin_muon_AMIGA_2_3 ) ;

	        // Know if the muon is energetic enough to reach the AMIGA detectors with E > Eth / cos(theta)
	        double Ekin_AMIGA_1_3 = E - MUONMASS - fEcut_AMIGA_1_3 ;

	        if( Ekin_AMIGA_1_3 < 0.0 )
	          Ekin_AMIGA_1_3 = 0.0 ;

	        double Ekin_AMIGA_2_3 = E - MUONMASS - fEcut_AMIGA_2_3 ;

	        if( Ekin_AMIGA_2_3 < 0.0 )
	          Ekin_AMIGA_2_3 = 0.0 ;

          if( ct_rec > 0.0 ) {

              MPDCalc_StdSDparam(ct_rec,r_SP,Delta) ;

              if( r_SP >= 200.0 && r_SP < 4000.0 ) {

                  // Using the explicit calculation of the average kinematic delay
                  MPDCalc_Old( ct_rec,r_SP,Delta,0.0,E-MUONMASS,1 ) ; // SD case

                  // Muon-by-muon Eth
                  MPDCalc_Old( ct_rec,r_SP,Delta,Eth_muon_AMIGA_1_3,Ekin_muon_AMIGA_1_3,2 ) ; // AMIGA @ 1.3m
                  MPDCalc_Old( ct_rec,r_SP,Delta,Eth_muon_AMIGA_2_3,Ekin_muon_AMIGA_2_3,3 ) ; // AMIGA @ 2.3m

                  // Approximate Eth / cos(theta) - more realistic
                  MPDCalc_Old( ct_rec,r_SP,Delta,fEcut_AMIGA_1_3,Ekin_AMIGA_1_3,4 ) ; // AMIGA @ 1.3m
                  MPDCalc_Old( ct_rec,r_SP,Delta,fEcut_AMIGA_2_3,Ekin_AMIGA_2_3,5 ) ; // AMIGA @ 2.3m
              } // end of if( r_SP >= 200.0 && r_SP < 4000.0 )

              else {

                  double err = -550.0 ;

                  vec_cte_SD.push_back( err ) ;
                  vec_z_SD.push_back( err ) ;
                  vec_X_SD.push_back( err ) ;

                  vec_cte_muEth_AMIGA_1_3.push_back( err ) ;
                  vec_z_muEth_AMIGA_1_3.push_back( err ) ;
                  vec_X_muEth_AMIGA_1_3.push_back( err ) ;

                  vec_cte_muEth_AMIGA_2_3.push_back( err ) ;
                  vec_z_muEth_AMIGA_2_3.push_back( err ) ;
                  vec_X_muEth_AMIGA_2_3.push_back( err ) ;

                  vec_cte_Eth_AMIGA_1_3.push_back( err ) ;
                  vec_z_Eth_AMIGA_1_3.push_back( err ) ;
                  vec_X_Eth_AMIGA_1_3.push_back( err ) ;

                  vec_cte_Eth_AMIGA_2_3.push_back( err ) ;
                  vec_z_Eth_AMIGA_2_3.push_back( err ) ;
                  vec_X_Eth_AMIGA_2_3.push_back( err ) ;
              } // if( r_SP < 200.0 || r_SP >= 4000.0 )
          } // end of if( ct_rec > 0.0 )

          else {

              double err = -1000.0;

              vec_zgeom.push_back( err ) ;
              vec_Xgeom.push_back( err ) ;

              vec_cte_param.push_back( err ) ;
              vec_z_te_param.push_back( err ) ;
              vec_X_te_param.push_back( err ) ;

              vec_cte_SD.push_back( err ) ;
              vec_z_SD.push_back( err ) ;
              vec_X_SD.push_back( err ) ;

              vec_cte_muEth_AMIGA_1_3.push_back( err ) ;
              vec_z_muEth_AMIGA_1_3.push_back( err ) ;
              vec_X_muEth_AMIGA_1_3.push_back( err ) ;

              vec_cte_muEth_AMIGA_2_3.push_back( err ) ;
              vec_z_muEth_AMIGA_2_3.push_back( err ) ;
              vec_X_muEth_AMIGA_2_3.push_back( err ) ;

              vec_cte_Eth_AMIGA_1_3.push_back( err ) ;
              vec_z_Eth_AMIGA_1_3.push_back( err ) ;
              vec_X_Eth_AMIGA_1_3.push_back( err ) ;

              vec_cte_Eth_AMIGA_2_3.push_back( err ) ;
              vec_z_Eth_AMIGA_2_3.push_back( err ) ;
              vec_X_Eth_AMIGA_2_3.push_back( err ) ;
          } // end of if( ct_rec < 0.0 )

      } // end of if( ID == 5 || ID == 6 )

      if( ID == 75 || ID == 76 ) {

          MPD_MUADDI(z) ;

          double z_ = z - fGroundLevel ;

          // Calculate the extrapolated arrival coordinates of muons
          // Geometric position - Detector plane
          double f_x_extrap_geom_grd = x + (z_) * px / pz ;
          double f_y_extrap_geom_grd = y + (z_) * py / pz ;
          // double l_geom_grd = sqrt((x - f_x_extrap_geom_grd) * (x - f_x_extrap_geom_grd) + (y - f_y_extrap_geom_grd) * (y - f_y_extrap_geom_grd) + (z_) * (z_) ) ;

          // Geometric position - Shower plane
          double phi = fPhi ;
          double f_x_extrap_geom_grd_SP = f_x_extrap_geom_grd * cos(fTheta) * cos(phi) + f_y_extrap_geom_grd * cos(fTheta) * sin(phi) ;
          double f_y_extrap_geom_grd_SP = - f_x_extrap_geom_grd * sin(phi) + f_y_extrap_geom_grd * cos(phi) ;
          // double l_geom_SP = sqrt((x_SP - f_x_extrap_geom_grd_SP) * (x_SP - f_x_extrap_geom_grd_SP) + (y_SP - f_y_extrap_geom_grd_SP) * (y_SP - f_y_extrap_geom_grd_SP) + (z_ / cos(fTheta)) * (z_ / cos(fTheta))) ;

          // Adding contribution due to geomagnetic field
          double f_alpha_geomag_x = -9999999.9 ;
          double f_alpha_geomag_y = -9999999.9 ;

          double f_x_extrap_geom_geomag_grd =  -9999999.9 ;
          double f_y_extrap_geom_geomag_grd = -9999999.9 ;
          // double l_B_grd = -9999999.9 ;

          double f_x_extrap_geom_geomag_grd_SP =  -9999999.9 ;
          double f_y_extrap_geom_geomag_grd_SP = -9999999.9 ;
          // double l_B_SP = -9999999.9 ;

          if( fGeomagneticFieldDefined ) {

              // Angle with the (x,y) coordinates due to the deflection of particles in the geomagnetic field
              f_alpha_geomag_x = Coulomb * fB_z * 1.0E-6 * z_ / cos(fTheta) / ( sqrt( px * px + py * py + pz * pz) * GeV_c_to_SI) ;
              f_alpha_geomag_y = Coulomb * (fB_x - fB_z) * 1.0E-6 * z_ / cos(fTheta) / ( sqrt( px * px + py * py + pz * pz) * GeV_c_to_SI) ;

              if( abs(f_alpha_geomag_x) > 2*TMath::Pi() )
                cout << "\n\n ****WARNING: f_alpha_geomag_x = " << f_alpha_geomag_x << " rad -> " << f_alpha_geomag_x*TMath::RadToDeg() << " deg!!!! ***" << endl ;

              if( abs(f_alpha_geomag_y) > 2*TMath::Pi() )
                cout << "\n\n ****WARNING: f_alpha_geomag_y = " << f_alpha_geomag_y << " rad -> " << f_alpha_geomag_y*TMath::RadToDeg() << " deg!!!! ***" << endl ;

              // Extrapolated arrival coordinates of muons after deflection in the geomagnetic field
              // Geometric position + geomagnetic deflection - Detector plane
              f_x_extrap_geom_geomag_grd = f_x_extrap_geom_grd * ( 1.0 - sin(f_alpha_geomag_x) ) ;
              f_y_extrap_geom_geomag_grd = f_y_extrap_geom_grd * ( 1.0 - sin(f_alpha_geomag_y) ) ;
              // l_B_grd = sqrt( ( x - f_x_extrap_geom_geomag_grd ) * ( x - f_x_extrap_geom_geomag_grd ) + ( y - f_y_extrap_geom_geomag_grd ) * ( y - f_y_extrap_geom_geomag_grd ) + z_  * z_ ) ;

              // Geometric position + geomagnetic deflection - Shower plane
              f_x_extrap_geom_geomag_grd_SP = f_x_extrap_geom_geomag_grd * cos(fTheta) * cos(phi) + f_y_extrap_geom_geomag_grd * cos(fTheta) * sin(phi) ;
              f_y_extrap_geom_geomag_grd_SP = - f_x_extrap_geom_geomag_grd * sin(phi) + f_y_extrap_geom_geomag_grd * cos(phi) ;
              // l_B_SP = sqrt( ( x_SP - f_x_extrap_geom_geomag_grd_SP ) * ( x_SP - f_x_extrap_geom_geomag_grd_SP ) + ( y_SP - f_y_extrap_geom_geomag_grd_SP ) * ( y_SP - f_y_extrap_geom_geomag_grd_SP ) + ( z_ / cos(fTheta) ) * (z_ / cos(fTheta) ) ) ;
          } // end of if( fGeomagneticFieldDefined )

          vec_wi.push_back( w ) ;
          vec_hadGen_i.push_back( hadGen ) ;

          vec_x_i.push_back( x ) ;
          vec_y_i.push_back( y ) ;

          vec_x_i_SP.push_back( x_SP ) ;
          vec_y_i_SP.push_back( y_SP ) ;

          vec_r_i_SP.push_back( r_SP ) ;
          vec_Delta_i.push_back( Delta ) ;
          vec_csi_i.push_back( csi ) ;

          vec_alpha_geomag_x.push_back( f_alpha_geomag_x ) ;
          vec_alpha_geomag_y.push_back( f_alpha_geomag_y ) ;

          vec_x_extrap_geom.push_back( f_x_extrap_geom_grd ) ;
          vec_y_extrap_geom.push_back( f_y_extrap_geom_grd ) ;

          vec_x_extrap_geom_geomag.push_back( f_x_extrap_geom_geomag_grd ) ;
          vec_y_extrap_geom_geomag.push_back( f_y_extrap_geom_geomag_grd ) ;

          vec_x_extrap_geom_SP.push_back( f_x_extrap_geom_grd_SP ) ;
          vec_y_extrap_geom_SP.push_back( f_y_extrap_geom_grd_SP ) ;

          vec_x_extrap_geom_geomag_SP.push_back( f_x_extrap_geom_geomag_grd_SP ) ;
          vec_y_extrap_geom_geomag_SP.push_back( f_y_extrap_geom_geomag_grd_SP ) ;

          vec_px_i.push_back( px ) ;
          vec_py_i.push_back( py ) ;
          vec_pz_i.push_back( pz ) ;

          vec_alpha_i.push_back( alpha ) ;

          vec_Ei.push_back( E ) ;
      }
  } // end of loop in the TTree entries

  if( vec_Ei.size() == vec_Ef.size() ) {

      CalculateMC_timedelays() ;

  }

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

  tMPD->Branch( "Ekinmu_AMIGA_1_3", &appMPD.f_Ekinmu_AMIGA_1_3 ) ;
  tMPD->Branch( "Ekinmu_AMIGA_2_3", &appMPD.f_Ekinmu_AMIGA_2_3 ) ;
  tMPD->Branch( "Ekinthmu_AMIGA_1_3", &appMPD.f_Ekinthmu_AMIGA_1_3 ) ;
  tMPD->Branch( "Ekinthmu_AMIGA_2_3", &appMPD.f_Ekinthmu_AMIGA_2_3 ) ;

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

  tMPD->Branch( "alpha_geomag_x", &appMPD.f_alpha_geomag_x ) ;
  tMPD->Branch( "alpha_geomag_y", &appMPD.f_alpha_geomag_y ) ;
  tMPD->Branch( "x_extrap_geom", &appMPD.f_x_extrap_geom ) ;
  tMPD->Branch( "y_extrap_geom", &appMPD.f_y_extrap_geom ) ;
  tMPD->Branch( "x_extrap_geom_geomag", &appMPD.f_x_extrap_geom_geomag ) ;
  tMPD->Branch( "y_extrap_geom_geomag", &appMPD.f_y_extrap_geom_geomag ) ;
  tMPD->Branch( "x_extrap_geom_SP", &appMPD.f_x_extrap_geom_SP ) ;
  tMPD->Branch( "y_extrap_geom_SP", &appMPD.f_y_extrap_geom_SP ) ;
  tMPD->Branch( "x_extrap_geom_geomag_SP", &appMPD.f_x_extrap_geom_geomag_SP ) ;
  tMPD->Branch( "y_extrap_geom_geomag_SP", &appMPD.f_y_extrap_geom_geomag_SP ) ;

  tMPD->Branch( "ct", &appMPD.f_ct ) ;
  tMPD->Branch( "ct_rec", &appMPD.f_ct_rec ) ;
  tMPD->Branch( "cte_param", &appMPD.f_cte_param ) ;
  tMPD->Branch( "cte_SD", &appMPD.f_cte_SD ) ;
  tMPD->Branch( "cte_muEth_AMIGA_1_3", &appMPD.f_cte_muEth_AMIGA_1_3 ) ;
  tMPD->Branch( "cte_Eth_AMIGA_1_3", &appMPD.f_cte_Eth_AMIGA_1_3 ) ;
  tMPD->Branch( "cte_muEth_AMIGA_2_3", &appMPD.f_cte_muEth_AMIGA_2_3 ) ;
  tMPD->Branch( "cte_Eth_AMIGA_2_3", &appMPD.f_cte_Eth_AMIGA_2_3 ) ;
  tMPD->Branch( "MCcteps", &appMPD.f_MCcteps ) ;
  tMPD->Branch( "MCctg", &appMPD.f_MCctg ) ;
  tMPD->Branch( "MCctgII", &appMPD.f_MCctgII ) ;
  tMPD->Branch( "MCctE", &appMPD.f_MCctE ) ;
  tMPD->Branch( "MCcteps_l_true", &appMPD.f_MCcteps_l_true ) ;
  tMPD->Branch( "MCctg_l_true", &appMPD.f_MCctg_l_true ) ;
  tMPD->Branch( "MCctgII_l_true", &appMPD.f_MCctgII_l_true ) ;
  tMPD->Branch( "MCctE_l_true", &appMPD.f_MCctE_l_true ) ;

  tMPD->Branch( "zMUADDI", &appMPD.f_zMUADDI ) ;
  tMPD->Branch( "zgeom", &appMPD.f_zgeom ) ;
  tMPD->Branch( "z_te_param", &appMPD.f_z_te_param ) ;
  tMPD->Branch( "z_SD", &appMPD.f_z_SD ) ;
  tMPD->Branch( "z_muEth_AMIGA_1_3", &appMPD.f_z_muEth_AMIGA_1_3 ) ;
  tMPD->Branch( "z_Eth_AMIGA_1_3", &appMPD.f_z_Eth_AMIGA_1_3 ) ;
  tMPD->Branch( "z_muEth_AMIGA_2_3", &appMPD.f_z_muEth_AMIGA_2_3 ) ;
  tMPD->Branch( "z_Eth_AMIGA_2_3", &appMPD.f_z_Eth_AMIGA_2_3 ) ;
  tMPD->Branch( "z_MC_ctg", &appMPD.f_z_MC_ctg ) ;
  tMPD->Branch( "z_MC_ctgII", &appMPD.f_z_MC_ctgII ) ;
  tMPD->Branch( "z_MC_ctg_l_true", &appMPD.f_z_MC_ctg_l_true ) ;
  tMPD->Branch( "z_MC_ctgII_l_true", &appMPD.f_z_MC_ctgII_l_true ) ;

  tMPD->Branch( "XMUADDI", &appMPD.f_XMUADDI ) ;
  tMPD->Branch( "Xgeom", &appMPD.f_Xgeom ) ;
  tMPD->Branch( "X_te_param", &appMPD.f_X_te_param ) ;
  tMPD->Branch( "X_SD", &appMPD.f_X_SD ) ;
  tMPD->Branch( "X_muEth_AMIGA_1_3", &appMPD.f_X_muEth_AMIGA_1_3 ) ;
  tMPD->Branch( "X_Eth_AMIGA_1_3", &appMPD.f_X_Eth_AMIGA_1_3 ) ;
  tMPD->Branch( "X_muEth_AMIGA_2_3", &appMPD.f_X_muEth_AMIGA_2_3 ) ;
  tMPD->Branch( "X_Eth_AMIGA_2_3", &appMPD.f_X_Eth_AMIGA_2_3 ) ;
  tMPD->Branch( "X_MC_ctg", &appMPD.f_X_MC_ctg ) ;
  tMPD->Branch( "X_MC_ctgII", &appMPD.f_X_MC_ctgII ) ;
  tMPD->Branch( "X_MC_ctg_l_true", &appMPD.f_X_MC_ctg_l_true ) ;
  tMPD->Branch( "X_MC_ctgII_l_true", &appMPD.f_X_MC_ctgII_l_true ) ;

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

      appMPD.f_Ekinmu_AMIGA_1_3        = vec_Ekinmu_AMIGA_1_3.at(i) ;
      appMPD.f_Ekinmu_AMIGA_2_3        = vec_Ekinmu_AMIGA_2_3.at(i) ;
      appMPD.f_Ekinthmu_AMIGA_1_3      = vec_Ekinthmu_AMIGA_1_3.at(i) ;
      appMPD.f_Ekinthmu_AMIGA_2_3      = vec_Ekinthmu_AMIGA_2_3.at(i) ;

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

      appMPD.f_alpha_geomag_x          = vec_alpha_geomag_x.at(i) ;
      appMPD.f_alpha_geomag_y          = vec_alpha_geomag_y.at(i) ;

      appMPD.f_x_extrap_geom           = vec_x_extrap_geom.at(i) ;
      appMPD.f_y_extrap_geom           = vec_y_extrap_geom.at(i) ;
      appMPD.f_x_extrap_geom_geomag    = vec_x_extrap_geom_geomag.at(i) ;
      appMPD.f_y_extrap_geom_geomag    = vec_y_extrap_geom_geomag.at(i) ;

      appMPD.f_x_extrap_geom_SP        = vec_x_extrap_geom_SP.at(i) ;
      appMPD.f_y_extrap_geom_SP        = vec_y_extrap_geom_SP.at(i) ;
      appMPD.f_x_extrap_geom_geomag_SP = vec_x_extrap_geom_geomag_SP.at(i) ;
      appMPD.f_y_extrap_geom_geomag_SP = vec_y_extrap_geom_geomag_SP.at(i) ;

      appMPD.f_ct                       = vec_ct.at(i) ;
      appMPD.f_ct_rec                   = vec_ct_rec.at(i) ;
      appMPD.f_cte_param                = vec_cte_param.at(i) ;
      appMPD.f_cte_SD                   = vec_cte_SD.at(i) ;
      appMPD.f_cte_muEth_AMIGA_1_3      = vec_cte_muEth_AMIGA_1_3.at(i) ;
      appMPD.f_cte_Eth_AMIGA_1_3        = vec_cte_Eth_AMIGA_1_3.at(i) ;
      appMPD.f_cte_muEth_AMIGA_2_3      = vec_cte_muEth_AMIGA_2_3.at(i) ;
      appMPD.f_cte_Eth_AMIGA_2_3        = vec_cte_Eth_AMIGA_2_3.at(i) ;
      appMPD.f_MCcteps                  = vec_MCcteps.at(i) ;
      appMPD.f_MCctg                    = vec_MCctg.at(i) ;
      appMPD.f_MCctgII                  = vec_MCctgII.at(i) ;
      appMPD.f_MCctE                    = vec_MCctE.at(i) ;
      appMPD.f_MCcteps_l_true           = vec_MCcteps_l_true.at(i) ;
      appMPD.f_MCctg_l_true             = vec_MCctg_l_true.at(i) ;
      appMPD.f_MCctgII_l_true           = vec_MCctgII_l_true.at(i) ;
      appMPD.f_MCctE_l_true             = vec_MCctE_l_true.at(i) ;

      appMPD.f_zMUADDI                  = vec_zMUADDI.at(i) ;
      appMPD.f_zgeom                    = vec_zgeom.at(i) ;
      appMPD.f_z_te_param               = vec_z_te_param.at(i) ;
      appMPD.f_z_SD                     = vec_z_SD.at(i) ;
      appMPD.f_z_muEth_AMIGA_1_3        = vec_z_muEth_AMIGA_1_3.at(i) ;
      appMPD.f_z_Eth_AMIGA_1_3          = vec_z_Eth_AMIGA_1_3.at(i) ;
      appMPD.f_z_muEth_AMIGA_2_3        = vec_z_muEth_AMIGA_2_3.at(i) ;
      appMPD.f_z_Eth_AMIGA_2_3          = vec_z_Eth_AMIGA_2_3.at(i) ;
      appMPD.f_z_MC_ctg                 = vec_z_MC_ctg.at(i) ;
      appMPD.f_z_MC_ctgII               = vec_z_MC_ctgII.at(i) ;
      appMPD.f_z_MC_ctg_l_true          = vec_z_MC_ctg_l_true.at(i) ;
      appMPD.f_z_MC_ctgII_l_true        = vec_z_MC_ctgII_l_true.at(i) ;

      appMPD.f_XMUADDI                  = vec_XMUADDI.at(i) ;
      appMPD.f_Xgeom                    = vec_Xgeom.at(i) ;
      appMPD.f_X_te_param               = vec_X_te_param.at(i) ;
      appMPD.f_X_SD                     = vec_X_SD.at(i) ;
      appMPD.f_X_muEth_AMIGA_1_3        = vec_X_muEth_AMIGA_1_3.at(i) ;
      appMPD.f_X_Eth_AMIGA_1_3          = vec_X_Eth_AMIGA_1_3.at(i) ;
      appMPD.f_X_muEth_AMIGA_2_3        = vec_X_muEth_AMIGA_2_3.at(i) ;
      appMPD.f_X_Eth_AMIGA_2_3          = vec_X_Eth_AMIGA_2_3.at(i) ;
      appMPD.f_X_MC_ctg                 = vec_X_MC_ctg.at(i) ;
      appMPD.f_X_MC_ctgII               = vec_X_MC_ctgII.at(i) ;
      appMPD.f_X_MC_ctg_l_true          = vec_X_MC_ctg_l_true.at(i) ;
      appMPD.f_X_MC_ctgII_l_true        = vec_X_MC_ctgII_l_true.at(i) ;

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
  double X = CalculateSlantDepth( z ) ;

  vec_zMUADDI.push_back( z_MUADDI ) ;
  vec_XMUADDI.push_back( X ) ;
}

// Closest MPD to MUADDI - uses zMUADDI and true energies, 2 different methods of obtaining ctg and 2 different geometries
//                         (one for muons originating in the shower axis and one for the true muon production position)
void MPD::MPD_fromMCparams(int N, string option)
{
    for( int i = 0; i < N; i++ )
    {
        double X = -100.0 ;
        double z = -100.0 ;

        double Delta = vec_Delta_f.at(i) ;
        double ctg;
        if(option == "ctg"){ctg = vec_MCctg.at(i) ;}
        else if(option == "ctgII"){ctg = vec_MCctgII.at(i) ;}
        else if(option == "ctg_l_true"){ctg = vec_MCctg_l_true.at(i) ;}
        else if(option == "ctgII_l_true"){ctg = vec_MCctgII_l_true.at(i) ;}

        double r = vec_r_f_SP.at(i) ;

        if( ctg > 0.0 )
        {
            z = z_calc( r, ctg, Delta ) ;

	        if( z - Delta >= 0.0 && z > 0.0 )
            {
                X = CalculateSlantDepth( (z * cos(fTheta) + fGroundLevel) ) ;

	            if( X < 0.0 )
                {
                    z = -400.0 ;
                    X = -400.0 ;
                }
	        }

	        else
            {
                z = -300.0 ;
	            X = -300.0 ;
	        }
        }

        if(option == "ctg")
        {
            vec_z_MC_ctg.push_back( z ) ;
            vec_X_MC_ctg.push_back( X ) ;
        }
        else if(option == "ctgII")
        {
            vec_z_MC_ctgII.push_back( z ) ;
            vec_X_MC_ctgII.push_back( X ) ;
        }
        else if(option == "ctg_l_true")
        {
            vec_z_MC_ctg_l_true.push_back( z ) ;
            vec_X_MC_ctg_l_true.push_back( X ) ;
        }
        else if(option == "ctgII_l_true")
        {
            vec_z_MC_ctgII_l_true.push_back( z ) ;
            vec_X_MC_ctgII_l_true.push_back( X ) ;
        }
  }
}



void MPD::MPDCalc_StdSDparam(double ct_rec,double r_SP,double Delta)
{
  double X = -100.0 ;
  double cteps_param = -100.0 ;

  // Calculating the "geometric" z and X assuming that all delay is geometric
  double z = z_calc( r_SP, ct_rec, Delta ) ;

  if( z > 0.0 )
    X = CalculateSlantDepth( (z * cos(fTheta) + fGroundLevel) ) ;

  // cout << "\n\nDEBUG: Geom:  ct_rec " << ct_rec << "  z " << z << "  X " << X << " r_SP " << r_SP << endl ;

  if ( z <= 0.0 )
  {
      z = -100.0 ;
      X = -100.0 ;

  }

  vec_zgeom.push_back( z ) ;
  vec_Xgeom.push_back( X ) ;

  if( z > 0.0 ) {
      // Now correcting for the kinematic delay using the parametrization given in
      // (astro-ph/0311223 by Cazon et. al 2003, and Ave et al. in ICRC 2001 #1175)

      double l = sqrt( r_SP * r_SP + (z - Delta) * (z - Delta) ) ;

      cteps_param  = epsilon_rz( r_SP, z ) ;
      cteps_param = cteps_param * 0.5 * r_SP * r_SP / l ;

      // correcting the first estimate for z considering the kinematic delay
      z = z_calc( r_SP, ct_rec-cteps_param, Delta ) ;

      // cout << "z " << z << " z - Delta " << z - Delta << " cteps_param " << cteps_param << endl ;

      if( z > 0.0 ) {

	        // re-iterate to refine the z value
	        l = sqrt( r_SP * r_SP + (z - Delta) * (z - Delta) ) ;

	        cteps_param = epsilon_rz( r_SP, z ) ;
	        cteps_param = cteps_param * 0.5 * r_SP * r_SP / l ;

	        z = z_calc( r_SP, ct_rec-cteps_param, Delta ) ;
	        // cout << "z " << z << " z - Delta " << z - Delta << " cteps_param " << cteps_param ;

	        if( z - Delta >= 0.0 && z > 0.0 ) {

	            X = CalculateSlantDepth( (z * cos(fTheta) + fGroundLevel) );
	            // cout << "  ---> X " << X << endl ;

	            if( X < 0.0 ) {

		              z = -400.0 ;
		              X = -400.0 ;
		          }
	        }

	        else {

	            z = -300.0 ;
	            X = -300.0 ;
	            // cout << endl ;
	        }
	    }

      else {

	        z = -200.0 ;
	        X = -200.0 ;
	    }
  } // if( z_geom > 0.0 )

  vec_cte_param.push_back( cteps_param ) ;
  vec_z_te_param.push_back( z ) ;
  vec_X_te_param.push_back( X ) ;

  //cout << "DEBUG: SD param  cteps_param " << cteps_param << "  z " << z << "  X " << X  << endl ;
}


void MPD::MPDCalc_Old(double ct_rec,double r_SP,double Delta,double Ecut,double Ekin,int opt)
{
  double z     = -500.0 ;
  double X     = -500.0 ;
  double cteps = -500.0 ;

  if( Ekin > 0.0 ) {

      z = z_calc( r_SP, ct_rec, Delta ) ;

      // cout << "\n\nDEBUG: INTEGRALS:  ct_rec " << ct_rec << "  z " << z << " r_SP " << r_SP << endl ;
      double l = sqrt( r_SP * r_SP + (z - Delta) * (z - Delta) ) ;

      double mindelay = 0.0 ;   // in ns
      double maxdelay = 300.0 ; // in ns

      TF1 FdNdt_e("FdNdt_e", fdNdt_e, mindelay, maxdelay, 3);
      FdNdt_e.SetNpx(1000);

      //distance parameters
      FdNdt_e.SetParameter(0, l) ;
      FdNdt_e.SetParameter(1, r_SP);
      FdNdt_e.SetParameter(2, Ecut);

      double teps = FdNdt_e.Mean(0,1.0e3) ;
      cteps = c * teps ;

      z = z_calc( r_SP, ct_rec-cteps, Delta ) ;

      // cout << "z " << z << " z -Delta " << z - Delta << " cteps " << cteps << endl ;

      if( z > 0.0 ) {

	        l = sqrt( r_SP * r_SP + (z - Delta) * (z - Delta) ) ;

	        FdNdt_e.SetParameter(0, l) ;

	        teps  = FdNdt_e.Mean(0,1.0e3) ;
	        cteps = c * teps ;

	        z = z_calc( r_SP, ct_rec-cteps, Delta ) ;

	        // cout << "z " << z << " z - Delta " << z - Delta << " cteps " << cteps ;

	        if( z - Delta >= 0.0 && z > 0.0 ) {

	            X = CalculateSlantDepth( (z * cos(fTheta) + fGroundLevel) );

	            // cout << "  ---> X " << X << endl ;

	            if( X < 0.0 ) {

		              z = -400.0 ;
		              X = -400.0 ;
		          }
	        }

	        else {

	            z = -300.0 ;
	            X = -300.0 ;
	            // cout << endl ;
	        }
	    } // if z of first iteration is positive

      else {

	        z = -200.0 ;
	        X = -200.0 ;
	    }
  }  // if( Ekin > 0.0 )

  // SD
  if( opt == 1 ) {

      vec_cte_SD.push_back( cteps ) ;
      vec_z_SD.push_back( z ) ;
      vec_X_SD.push_back( X ) ;
      // cout << "DEBUG: SD  cteps " << cteps << "  z " << z << "  X " << X << endl ;
  }

  // AMIGA @ 1.3m muon-by-muon Eth
  if( opt == 2 ) {

      vec_cte_muEth_AMIGA_1_3.push_back( cteps ) ;
      vec_z_muEth_AMIGA_1_3.push_back( z ) ;
      vec_X_muEth_AMIGA_1_3.push_back( X ) ;
      // cout << "DEBUG: AMIGA @ 1.3m muEth  cteps " << cteps << "  z " << z << "  X " << X << endl ;
  }

  // AMIGA @ 2.3m muon-by-muon Eth
  if( opt == 3 ) {

      vec_cte_muEth_AMIGA_2_3.push_back( cteps ) ;
      vec_z_muEth_AMIGA_2_3.push_back( z ) ;
      vec_X_muEth_AMIGA_2_3.push_back( X ) ;
      // cout << "DEBUG: AMIGA @ 2.3m muEth  cteps " << cteps << "  z " << z << "  X " << X << endl ;
  }

  // AMIGA @ 1.3m Eth / cos(theta)
  if( opt == 4 ) {

      vec_cte_Eth_AMIGA_1_3.push_back( cteps ) ;
      vec_z_Eth_AMIGA_1_3.push_back( z ) ;
      vec_X_Eth_AMIGA_1_3.push_back( X ) ;
      // cout << "DEBUG: AMIGA @ 1.3m Eth/cos(theta)  cteps " << cteps << "  z " << z << "  X " << X << endl ;
  }

  // AMIGA @ 2.3m Eth / cos(theta)
  if( opt == 5 ) {

      vec_cte_Eth_AMIGA_2_3.push_back( cteps ) ;
      vec_z_Eth_AMIGA_2_3.push_back( z ) ;
      vec_X_Eth_AMIGA_2_3.push_back( X ) ;
      // cout << "DEBUG: AMIGA @ 2.3m Eth/cos(theta)  cteps " << cteps << "  z " << z << "  X " << X << endl ;
  }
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



double MPD::CalculateMuonEthAtAMIGA(double E,double px, double py, double pz, double depth)
{
  double cos_alpha = pz / ( sqrt(px*px + py*py + pz*pz) ) ;

  double MinE_AMIGA = Mu_a * AMIGA_SOIL * depth / cos_alpha ;

  return MinE_AMIGA ;
}

double MPD::CalculateMuonEkinAtAMIGA(double E,double px, double py, double pz, double depth)
{
  double MinE_AMIGA = CalculateMuonEthAtAMIGA( E, px, py, pz, depth ) ;
  double MuEkin_AMIGA = E - MUONMASS - MinE_AMIGA - 1.0E-4 ;

  if( MuEkin_AMIGA < 0.0 )
    MuEkin_AMIGA = 0.0 ;

  return MuEkin_AMIGA ;
}

double MPD::ApproxMuonEkinAtAMIGA(double depth)
{
  double MinEkin_AMIGA = Mu_a * AMIGA_SOIL * depth / cos(fTheta) - 1.0E-4 ;

  return MinEkin_AMIGA ;
}


// Auxiliary functions for MPD
double MPD::z_calc(double r_SP,double ct,double Delta)
{
  double z = 0.5 * r_SP * r_SP / ct - 0.5 * ct + Delta ; // may cause negative values of z
  // double z = 0.5 * r_pp * r_pp / ct + Delta ; // approximate solution

  return z ;
}

// Kinematic delay darametrization described in astro-ph/0311223

double MPD::flogp0(double logz)
{
  if( logz < 3.2 )
    logz = 3.2 ;

  if( logz > 6.0 )
    logz = 6.0 ;

  double ret = -0.6085
    + 1.955 * logz
    - 0.3299 * logz * logz
    + 0.0186 * logz * logz * logz ;

  return ret ;
}


double MPD::epsilon_rz(double r,double z)
{
  double logz = log10(z) ;
  double p0 = pow(10,flogp0(logz)) ;
  p0 = p0 / pow(r,1.1758) ;

  return p0 ;
}

// Functions useful for z/X from MC_params
void MPD::CalculateMC_timedelays()
{
  const int N = vec_Ei.size() ;

  for( int i = 0; i < N; i++ ) {

      double Ei      = vec_Ei.at(i) ;
      double Ef      = vec_Ef.at(i) ;
      double Delta   = vec_Delta_f.at(i) ;
      double x_i_SP  = vec_x_i_SP.at(i) ;
      double x_f_SP  = vec_x_f_SP.at(i) ;
      double y_i_SP  = vec_y_i_SP.at(i) ;
      double y_f_SP  = vec_y_f_SP.at(i) ;
      double r_f     = vec_r_f_SP.at(i) ;
      double zMUADDI = vec_zMUADDI.at(i) ;
      double ctrec   = vec_ct_rec.at(i) ;

      double l = sqrt( (r_f * r_f) + ((zMUADDI - Delta) * (zMUADDI - Delta)) ) ;
      double l_true = sqrt( ((x_f_SP - x_i_SP) * (x_f_SP - x_i_SP)) + ((y_f_SP - y_i_SP) * (y_f_SP - y_i_SP)) + ((zMUADDI - Delta) * (zMUADDI - Delta)) ) ;

      // Original

      double cteps = MC_cteps( Ei, Ef, l ) ;
      double ctg   = MC_ctg( ctrec, cteps ) ;

      double ctgeom = l - (zMUADDI - Delta) ;
      double ctE    = ctrec - ctgeom ;

      // From l_true

      double cteps_l_true = MC_cteps( Ei, Ef, l_true ) ;
      double ctg_l_true   = MC_ctg( ctrec, cteps_l_true ) ;

      double ctgeom_l_true = l_true - (zMUADDI - Delta) ;
      double ctE_l_true    = ctrec - ctgeom_l_true ;


      vec_MCcteps.push_back( cteps ) ;
      vec_MCctg.push_back( ctg ) ;
      vec_MCctgII.push_back( ctgeom ) ;
      vec_MCctE.push_back( ctE ) ;

      vec_MCcteps_l_true.push_back( cteps_l_true ) ;
      vec_MCctg_l_true.push_back( ctg_l_true ) ;
      vec_MCctgII_l_true.push_back( ctgeom_l_true ) ;
      vec_MCctE_l_true.push_back( ctE_l_true ) ;
  }

  MPD_fromMCparams(N,"ctg") ;
  MPD_fromMCparams(N,"ctgII") ;
  MPD_fromMCparams(N,"ctg_l_true") ;
  MPD_fromMCparams(N,"ctgII_l_true") ;
}

double MPD::MC_cteps(double Ei,double Ef,double l)
{
  double rho_k = ( Ei - Ef ) / l ;
  double cteps = ( ( sqrt(Ei * Ei - MUONMASS * MUONMASS) - sqrt(Ef * Ef - MUONMASS * MUONMASS) ) / rho_k) - l ;

  return cteps ;
}

double MPD::MC_ctg(double ctrec,double cteps)
{
  double ctg = ctrec - cteps ;

  return ctg ;
}