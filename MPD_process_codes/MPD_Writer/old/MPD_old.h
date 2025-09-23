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
#include "TF1.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TMath.h"
#include "TRandom3.h"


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

// Physical constants
#define c                   0.299792458          // In m / ns
#define Coulomb             1.60217733E-19
#define GeV_c_to_SI         5.34428595E-19


#define pk 0.0002   //GeV/m, pk = rho*k = ionization energy loss (by continous dE/dX) 2 MeV cm2/g and rho = 1x10-3 g/cm3 = 0.0002 GeV/m
//Model constants (see astro-ph/0311223 by Cazon et. al 2003, and Ave et al. in ICRC 2001 #1175)
#define  lambda 1    //for transverse momentum (pt) distribution (power law index)
#define  ptc 0.17    //GeV/c characteristic momentum associated with hadronic interactions which gives the sharp cutoff for high pt (factor Q*c in paper)
#define  gam 2.6    //simple energy spectrum at production (value obtained by fitting simulations)
#define  kappa 0.8  //kappa = m*c2/(c*tau rho*k) = 0.8 for rho = 1x10−3 g cm−3 (comes from evolving production power las spectrum with continous energy losses and decay)

// Constants for AMIGA calculations
#define AMIGA_SOIL          2.4       // In g cm-3
#define Mu_a                0.0018    // In GeV cm2 g-1


using namespace std;

typedef struct
{
 double f_wi ;
 double f_wf ;
 double f_hadGen_i ;
 double f_hadGen_f ;
 double f_x_i ;
 double f_y_i ;
 double f_x_f ;
 double f_y_f ;
 double f_x_i_SP ;
 double f_y_i_SP ;
 double f_x_f_SP ;
 double f_y_f_SP ;
 double f_r_i_SP ;
 double f_r_f_SP ;
 double f_Delta_i ;
 double f_Delta_f ;
 double f_csi_i ;
 double f_csi_f ;
 double f_x_extrap_geom ;
 double f_y_extrap_geom ;
 double f_x_extrap_geom_SP ;
 double f_y_extrap_geom_SP ;
 double f_alpha_geomag_x ;
 double f_alpha_geomag_y ;
 double f_x_extrap_geom_geomag ;
 double f_y_extrap_geom_geomag ;
 double f_x_extrap_geom_geomag_SP ;
 double f_y_extrap_geom_geomag_SP ;
 double f_px_i ;
 double f_py_i ;
 double f_pz_i ;
 double f_px_f ;
 double f_py_f ;
 double f_pz_f ;
 double f_alpha_i ;
 double f_alpha_f ; 
 double f_Ei ;
 double f_Ef ;
 double f_Ekinmu_AMIGA_1_3 ;
 double f_Ekinmu_AMIGA_2_3 ;
 double f_Ekinthmu_AMIGA_1_3 ;
 double f_Ekinthmu_AMIGA_2_3 ;
 double f_ct ;
 double f_ct_corr ;
 double f_ct_rec ;
 double f_ct_rev_eng_correction ;
 double f_ct_rev_eng ;
 double f_cte_param ;
 double f_cte_SD ;
 double f_cte_muEth_AMIGA_1_3 ;
 double f_cte_Eth_AMIGA_1_3 ;
 double f_cte_muEth_AMIGA_2_3 ;
 double f_cte_Eth_AMIGA_2_3 ;
 double f_MCcteps ;
 double f_MCctg ;
 double f_MCctgII ;
 double f_MCctE ;
 double f_MCcteps_l_true ;
 double f_MCctg_l_true ;
 double f_MCctgII_l_true ;
 double f_MCctE_l_true ;
 double f_zMUADDI ;
 double f_zgeom ;
 double f_z_te_param ;
 double f_z_SD ;
 double f_z_muEth_AMIGA_1_3 ;
 double f_z_Eth_AMIGA_1_3 ;
 double f_z_muEth_AMIGA_2_3 ;
 double f_z_Eth_AMIGA_2_3 ;
 double f_z_MC_ctg ;
 double f_z_MC_ctgII ;
 double f_z_MC_ctg_l_true ;
 double f_z_MC_ctgII_l_true ;
 double f_XMUADDI ;
 double f_Xgeom ;
 double f_X_te_param ;
 double f_X_SD ;
 double f_X_muEth_AMIGA_1_3 ;
 double f_X_Eth_AMIGA_1_3 ;
 double f_X_muEth_AMIGA_2_3 ;
 double f_X_Eth_AMIGA_2_3 ;
 double f_X_MC_ctg ;
 double f_X_MC_ctgII ;
 double f_X_MC_ctg_l_true ;
 double f_X_MC_ctgII_l_true ;
 double f_LogPrimE ;
 double f_Zenith ;
 double f_Azimuth ;

}appMPD_t ;

class MPD
{
 public:
  MPD(string , string ) ;  // class constructor
 ~MPD()  ;  // class destructor

  void Initialize() ;
  void ClearVectors() ;
  void InitTTrreVars() ;
  void SetAtmParams(double*,double*,double*,double*) ;
  void SetGeomagneticField(double, double) ;
  void SetPrimaryTheta(double) ;
  void SetPrimaryPhi(double) ;
  void SetGroundLevel(double) ;
  void SetStartingAltitude(double) ;

  double GetEcut_AMIGA_1_3() ;
  double GetEcut_AMIGA_2_3() ;

  double CalculateSlantDepth(double ) ;
  double CalculateMuonEkinAtAMIGA(double ,double , double , double , double ) ;
  double CalculateMuonEthAtAMIGA(double ,double , double , double , double ) ;
  double ApproxMuonEkinAtAMIGA(double) ;
  void ReadPARTTree(string, int) ;
  void FillMPDTree1(int ) ;
  void FillMPDTree2(int ) ;
  void FillMPDTree(int, vector<double>) ;

  void MPDCalc_StdSDparam(double ,double ,double ) ;
  void MPDCalc_Old(double ,double ,double ,double , double, int ) ;
  void MPD_MUADDI(double ) ;
  void MPD_fromMCparams(int ,string ) ;

  void CalculateMC_timedelays() ;
  double MC_cteps(double ,double ,double) ;
  double MC_ctg(double ,double) ;

  double z_calc(double ,double ,double ) ;

  // SD kinematic delay parametrization from astro-ph/0311223
  double flogp0(double ) ;
  double epsilon_rz(double ,double ) ;

 private:
  string OutDir ;
  string InputFileName ;
  string fOutFile ;

  double fHATM[5] ;
  double fAATM[5] ;
  double fBATM[5] ;
  double fCATM[5] ;
  double fB_x ;
  double fB_z ;
  double fTheta ;
  double fPhi ;
  double fGroundLevel ;
  double fStartingAltitude ;

  bool fATMDefined ;
  bool fGeomagneticFieldDefined ;
  bool fThetaDefined ;
  bool fPhiDefined ;
  bool fGroundLevelDefined ;
  bool fStartingAltitudeDefined ;

  double fEcut_AMIGA_1_3 ;
  double fEcut_AMIGA_2_3 ;

  // General vectors
  vector <double> vec_wi ;
  vector <double> vec_wf ;

  vector <double> vec_hadGen_i ;
  vector <double> vec_hadGen_f ;

  // Position vectors
  vector <double> vec_x_i ;
  vector <double> vec_y_i ;
  vector <double> vec_x_f ;
  vector <double> vec_y_f ;

  vector <double> vec_x_i_SP;
  vector <double> vec_y_i_SP;
  vector <double> vec_x_f_SP;
  vector <double> vec_y_f_SP;

  vector <double> vec_r_i_SP ;
  vector <double> vec_r_f_SP ;

  vector <double> vec_Delta_i ;
  vector <double> vec_Delta_f ;

  vector <double> vec_csi_i ;
  vector <double> vec_csi_f ;

  // Position vectors - extrapolate muon trajectory to ground
  vector <double> vec_x_extrap_geom ;
  vector <double> vec_y_extrap_geom ;
  vector <double> vec_x_extrap_geom_SP ;
  vector <double> vec_y_extrap_geom_SP ;

  vector <double> vec_alpha_geomag_x ;
  vector <double> vec_alpha_geomag_y ;

  vector <double> vec_x_extrap_geom_geomag ;
  vector <double> vec_y_extrap_geom_geomag ;
  vector <double> vec_x_extrap_geom_geomag_SP ;
  vector <double> vec_y_extrap_geom_geomag_SP ;

  // Energy and momentum vectors
  vector <double> vec_px_i ;
  vector <double> vec_py_i ;
  vector <double> vec_pz_i ;

  vector <double> vec_px_f ;
  vector <double> vec_py_f ;
  vector <double> vec_pz_f ;

  vector <double> vec_alpha_i ;
  vector <double> vec_alpha_f ;  

  vector <double> vec_Ei ;
  vector <double> vec_Ef ;

  vector <double> vec_Ekinmu_AMIGA_1_3 ;
  vector <double> vec_Ekinmu_AMIGA_2_3 ;

  vector <double> vec_Ekinthmu_AMIGA_1_3 ;
  vector <double> vec_Ekinthmu_AMIGA_2_3 ;

  // Muons arrival time relative to arrival time fastest particle
  vector <double> vec_ct ;
  vector <double> vec_ct_corr ;
  vector <double> vec_ct_rec ;
  vector <double> vec_ct_rev_eng_correction ;
  vector <double> vec_ct_rev_eng ;

   // Apparent MPD with MUADDI
  vector <double> vec_zMUADDI ;
  vector <double> vec_XMUADDI ;

  // Apparent MPD considering only the geometric delay contribution
  vector <double> vec_zgeom ;
  vector <double> vec_Xgeom ;

  // Apparent MPD reconstructed with MC values
  vector <double> vec_z_MC_ctg ;
  vector <double> vec_X_MC_ctg ;

  vector <double> vec_z_MC_ctgII ;
  vector <double> vec_X_MC_ctgII ;

  vector <double> vec_z_MC_ctg_l_true ;
  vector <double> vec_X_MC_ctg_l_true ;

  vector <double> vec_z_MC_ctgII_l_true ;
  vector <double> vec_X_MC_ctgII_l_true ;

  // For MPDCalc_StdSDparam
  vector <double> vec_cte_param ;
  vector <double> vec_z_te_param ;
  vector <double> vec_X_te_param ;

  // For MPDCalc_Old
  vector <double> vec_cte_SD ;
  vector <double> vec_z_SD ;
  vector <double> vec_X_SD ;

  // AMIGA @ 1.3m muon-by-muon Eth
  vector <double> vec_cte_muEth_AMIGA_1_3 ;
  vector <double> vec_z_muEth_AMIGA_1_3 ;
  vector <double> vec_X_muEth_AMIGA_1_3 ;

  // AMIGA @ 2.3m muon-by-muon Eth
  vector <double> vec_cte_muEth_AMIGA_2_3 ;
  vector <double> vec_z_muEth_AMIGA_2_3 ;
  vector <double> vec_X_muEth_AMIGA_2_3 ;

  // AMIGA @ 1.3m Eth / cos(theta)
  vector <double> vec_cte_Eth_AMIGA_1_3 ;
  vector <double> vec_z_Eth_AMIGA_1_3 ;
  vector <double> vec_X_Eth_AMIGA_1_3 ;

  // AMIGA @ 2.3m Eth / cos(theta)
  vector <double> vec_cte_Eth_AMIGA_2_3 ;
  vector <double> vec_z_Eth_AMIGA_2_3 ;
  vector <double> vec_X_Eth_AMIGA_2_3 ;

  // MC Time delays
  vector <double> vec_MCcteps ;
  vector <double> vec_MCctg ;
  vector <double> vec_MCctgII ;
  vector <double> vec_MCctE ;

  // MC Time delays from l_true
  vector <double> vec_MCcteps_l_true ;
  vector <double> vec_MCctg_l_true ;
  vector <double> vec_MCctgII_l_true ;
  vector <double> vec_MCctE_l_true ;

  vector <double> vec_LogPrimE ;
  vector <double> vec_Zenith ;
  vector <double> vec_Azimuth ;


  string fOutFileSuffix ;
  TFile* f_out_MPD ;


  TTree* tMPD ;

  appMPD_t appMPD ;

  TRandom* smear ;
};

// #endif
