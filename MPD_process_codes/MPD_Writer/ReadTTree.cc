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
#include <errno.h>

// create a directory
#include <sys/stat.h>
#include <unistd.h>

// ROOT classes 
#include "TROOT.h"
#include "TSystem.h"
#include "TStyle.h"
#include "TFile.h"
#include "TF1.h"
#include "TCanvas.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TProfile.h"
#include "TAxis.h"
#include "TMath.h"
#include "TFile.h"
#include "TLegend.h"
#include "TGraph.h"
#include "TGaxis.h"
#include "TTree.h"
#include "TAttLine.h"
#include "TAttMarker.h"
#include "TAttFill.h"
#include "TPaveStats.h"
#include "TMVA/Types.h"
#include "TRandom.h"
#include "TRandom3.h"
#include "TProfile2D.h"
#include "TColor.h"

#include "LONGProfiles.h"
#include "ParticleHistograms.h"
#include "ReadRUNInfo.h"
#include "ReadEVTInfo.h"
#include "ReadLONGInfo.h"
#include "MPD.h"

using namespace std ;

// ********************************************** //

string TOP_DIR = "/data/user/akravka/MPD/CORSIKA/Data" ;

// ********************************************** //


void PrintHelp() ;
void PrintIO(string, string, string, string ) ; 
void ReadRUN(string) ;
vector<double> ReadEVT(string) ;
void ReadLONG(string) ;
void ClearVectors() ;
string GetOutDirName(string) ;
string GetInDirName(string) ;
void ProcessFile(string, string, string ) ;

//  *********** Global variables ***********  //
//    RUN BLOCK
int NShowers ;
int NProcessedShowers ;
double CORSIKA_version ;
long int SimDate ;
int RUNN ;
int NObsLevels ;
double* ObsLevels ;
double* HATM ; 
double* AATM ;
double* BATM ;
double* CATM ;
double KinEcutHad ;
double KinEcutMu ;
double KinEcutEl ;
double KinEcutGa ;
//    EVT BLOCK  
vector <int> PrimPart ;
vector <double> PrimE ;
vector <double> StartAltitude ;
vector <double> HeightFirstInt ;
vector <double> StartHeight ;
vector <double> B_x ;
vector <double> B_z ;
vector <double> Theta ;
vector <double> Phi ;
vector <double> px ;
vector <double> py ;
vector <double> pz ;
//  ****************************************  //


int main(int argc, char *argv[])
{
  if(argc < 2)
    {
      PrintHelp() ;
      return 0;
    }

  string ROOTFileDir = "" ;
  string ROOTFile = "" ;
  string PATH = "" ;

  if( argc == 2 )
   {
     ROOTFile = argv[1] ;
     ROOTFileDir = GetInDirName( ROOTFile ) ;
     string dirName = GetOutDirName(ROOTFileDir) ; 
     PATH = Form("%s/MPD_ROOT/%s", TOP_DIR.c_str(), dirName.c_str()) ;
     mkdir( PATH.c_str() ,0777 );

     ProcessFile( ROOTFile, ROOTFileDir, PATH ) ;
   }

  cout << "\n\n***  End of the program :-) ****" << endl ;
  
  return 0 ;
}

          ///////////////////////////////////////////////////////////////////////////////
          ///////////////////////////////////////////////////////////////////////////////

void ReadRUN(string ROOTFile) 
{
  // Reading RUN parameters:
  ReadRUNInfo R_RUN( ROOTFile ) ;

  CORSIKA_version = R_RUN.GetCORSIKAVersion() ;
  SimDate         = R_RUN.GetSimulationDate() ; 

  RUNN              = R_RUN.GetRUNNumber() ;
  NShowers          = R_RUN.GetNShowers() ;
  NProcessedShowers = R_RUN.GetNProcessedShowers() ;

  NObsLevels = R_RUN.GetNObsLevels() ;
  ObsLevels  = R_RUN.GetObsLevels() ;

  HATM = R_RUN.GetATM_H() ;
  AATM = R_RUN.GetATM_A() ;
  BATM = R_RUN.GetATM_B() ;
  CATM = R_RUN.GetATM_C() ;

  bool EGS4flag = R_RUN.GetEGS4flag() ;
  bool NKGflag  = R_RUN.GetNKGflag() ;
 
  double SpectralSlope = R_RUN.GetESpectralSlope() ;

  KinEcutHad = R_RUN.GetKinEcutHad() ;
  KinEcutMu  = R_RUN.GetKinEcutMu() ;
  KinEcutEl  = R_RUN.GetKinEcutEl() ;
  KinEcutGa  = R_RUN.GetKinEcutGa() ;

  double XPINCL = R_RUN.GetXPINCL() ;
  double YPINCL = R_RUN.GetYPINCL() ;
  double ZPINCL = R_RUN.GetZPINCL() ;
  double THINCL = R_RUN.GetTHINCL() ;
  double PHINCL = R_RUN.GetPHINCL() ;

  cout << "\n\nREADING RUN HEADER AND RUN END:" << endl ;
  cout << "CORSIKA version " << CORSIKA_version << ". File created at yymmdd: " << SimDate << endl ;
  cout << "RUN Number is " << RUNN << " -> There are " << NShowers << " / " << NProcessedShowers 
       << " processed showers in the binary" << endl << endl ;
  cout << "Number of observation levels: " << NObsLevels << " -> at height(s) " ;
  for(int i = 0; i < NObsLevels; i++)
   cout << ObsLevels[i] << " m   "  ;

  cout << endl << endl ;

  cout << "Atmospheric parameters:" << endl ;
  for(int i = 0; i < 5; i++)
   cout << std::fixed << "HATM[" << i << "] = " << HATM[i] << " AATM[" << i << "] = " << AATM[i] 
        << " BATM[" << i << "] = " << BATM[i] << " CATM[" << i << "] = " << CATM[i] << endl ;

  cout << "\nSpectralSlope " << SpectralSlope << " EGS4flag " << EGS4flag << " NKGflag " << NKGflag << endl ;
  cout << "KinEcutHad " << KinEcutHad << " KinEcutMu " << KinEcutMu << " KinEcutEl " << KinEcutEl 
       << " KinEcutGa " << KinEcutGa << endl ;
  cout << "XPINCL " << XPINCL << " YPINCL " << YPINCL << " ZPINCL " << ZPINCL << " THINCL " << THINCL 
       << " PHINCL " << PHINCL << endl << endl ;
}

vector<double> ReadEVT(string ROOTFile)
{
  cout << "\n\nREADING EVENT HEADER AND EVENT END:" << endl ;

  for(int iShower = 1; iShower <= NProcessedShowers; iShower++)
   {
     ReadEVTInfo E_EVT( ROOTFile, iShower ) ;

     int EVT_RUNNumber                      = E_EVT.GetEVTRunNumber() ;
     int EVT_Number                         = E_EVT.GetEVTNumber() ;
     long int EVT_SimDate                   = E_EVT.GetEVTRunDate() ;
     double EVT_CORSIKA_version              = E_EVT.GetCORSIKAVersion() ;
     int PrimPart_aux                       = E_EVT.GetPrimPart() ;
     double PrimE_aux                        = E_EVT.GetPrimEnergy() ;
     double StartAltitude_aux                = E_EVT.GetShowerStartAltitude() ;
     double FirstTarget                      = E_EVT.GetNFisrtTarget() ;
     double HeightFirstInt_aux               = E_EVT.GetHeightFirstInteracion() ;
     double StartHeight_aux                  = E_EVT.GetStartingHeight() ;
     double B_x_aux                          = E_EVT.GetMagFieldX() ;
     double B_z_aux                          = E_EVT.GetMagFieldZ() ;
     double Theta_aux                        = E_EVT.GetTheta() ;
     double Phi_aux                          = E_EVT.GetPhiCorr() ;
     double px_aux                           = E_EVT.Getpx() ;
     double py_aux                           = E_EVT.Getpy() ;
     double pz_aux                           = E_EVT.Getpz() ;
     int EVT_NObsLevels                     = E_EVT.GetNObsLevels() ;
     double* EVT_ObsLevels                   = E_EVT.GetiObsLevelHeight() ;
     int RndmSeq                            = E_EVT.GetNRndmSeq() ;
     int* Seeds                             = E_EVT.GetSeeds() ;
     int* RndmCalls1                        = E_EVT.GetRndmCalls1() ;
     int* RndmCalls2                        = E_EVT.GetRndmCalls2() ;
     double EVT_KinEcutHad                   = E_EVT.GetKinEcutHad() ;
     double EVT_KinEcutMu                    = E_EVT.GetKinEcutMu() ;
     double EVT_KinEcutEl                    = E_EVT.GetKinEcutEl() ;
     double EVT_KinEcutGa                    = E_EVT.GetKinEcutGa() ;
     int NFLAIN                             = E_EVT.GetNFLAIN() ;     
     int NFLDIF                             = E_EVT.GetNFLDIF() ;
     int NFLPIO                             = E_EVT.GetNFLPIO() ;   
     int NFLPIF                             = E_EVT.GetNFLPIF() ;
     int NFLCHE                             = E_EVT.GetNFLCHE() ;
     int NFRAGM                             = E_EVT.GetNFRAGM() ;
     double MagFieldX                        = E_EVT.GetMagFieldX() ;
     double MagFieldZ                        = E_EVT.GetMagFieldZ() ;
     double AngleArrayXdirMagNorth           = E_EVT.GetAngleArrayXdirMagNorth() ;
     bool EVT_EGS4flag                      = E_EVT.GetEGS4flag() ;
     bool EVT_NKGflag                       = E_EVT.GetNKGflag() ;
     bool CherFlag                          = E_EVT.GetCherFlag() ;
     bool NuFlag                            = E_EVT.GetNuFlag() ;
     bool MUADDIFlag                        = E_EVT.GetMUADDIFlag() ;
     bool MuMSFlag                          = E_EVT.GetMuMSFlag() ;
     bool CharmGenerationFlag               = E_EVT.GetCharmGenerationFlag() ;
     bool HadronOriginFromEm                = E_EVT.GetHadronOriginFromEm() ;
     bool CurvedAtmFlag                     = E_EVT.GetCurvedAtmFlag() ;
     bool ObsLevelCurvatureFlag             = E_EVT.GetObsLevelCurvatureFlag() ;
     bool ComputerFlag                      = E_EVT.GetComputerFlag() ;
     double LowThetaRange                    = E_EVT.GetLowThetaRange() ;
     double HighThetaRange                   = E_EVT.GetHighThetaRange() ;
     double LowPhiRange                      = E_EVT.GetLowPhiRange() ;
     double HighPhiRange                     = E_EVT.GetHighPhiRange() ;
     double LowHadModel                      = E_EVT.GetLowHadModel() ;
     double HighHadModel                     = E_EVT.GetHighHadModel() ;
     double ETransitionLowHighHadModels      = E_EVT.GetETransitionLowHighHadModels() ;
     double EFracThinHad                     = E_EVT.GetEFracThinHad() ;
     double EFracThinEm                      = E_EVT.GetEFracThinEm() ;
     double WMaxThinHad                      = E_EVT.GetWMaxThinHad() ;
     double WMaxThinEm                       = E_EVT.GetWMaxThinEm() ;
     double MaxRadiusRadThin                 = E_EVT.GetMaxRadiusRadThin() ;
     bool SIBYLLIntFlag                     = E_EVT.GetSIBYLLIntFlag() ;
     bool SIBYLLXSecFlag                    = E_EVT.GetSIBYLLXSecFlag() ;
     bool QGSJETIntFlag                     = E_EVT.GetQGSJETIntFlag() ;
     bool QGSJETXSecFlag                    = E_EVT.GetQGSJETXSecFlag() ;
     bool DPMJETIntFlag                     = E_EVT.GetDPMJETIntFlag() ;
     bool DPMJETXSecFlag                    = E_EVT.GetDPMJETXSecFlag() ;
     bool EPOSXSecFlag                      = E_EVT.GetEPOSXSecFlag() ;
     double EGS4_MS_StepLength               = E_EVT.GetEGS4_MS_StepLength() ;
     double NKGRadDist                       = E_EVT.GetNKGRadDist() ;          
     double CherBunchSize                    = E_EVT.GetCherBunchSize() ; 
     double NCherDetX                        = E_EVT.GetNCherDetX() ; 
     double NCherDetY                        = E_EVT.GetNCherDetY() ; 
     double CherGridSpacingX                 = E_EVT.GetCherGridSpacingX() ; 
     double CherGridSpacingY                 = E_EVT.GetCherGridSpacingY() ; 
     double CherLengthSpacingX               = E_EVT.GetCherLengthSpacingX() ; 
     double CherLengthSpacingY               = E_EVT.GetCherLengthSpacingY() ; 
     double ChertoOutput                     = E_EVT.GetChertoOutput() ; 
     double CherLowWavelength                = E_EVT.GetCherLowWavelength() ; 
     double CherHighWavelength               = E_EVT.GetCherHighWavelength() ; 
     double InnerAngleViewCone               = E_EVT.GetInnerAngleViewCone() ; 
     double OuterAngleViewCone               = E_EVT.GetOuterAngleViewCone() ;
     double HalfWidthStripesDetRowsAuger     = E_EVT.GetHalfWidthStripesDetRowsAuger() ;
     double DetDistanceNeighbourDetsAuger    = E_EVT.GetDetDistanceNeighbourDetsAuger() ;
     double MinVerticalDepthConexToCorsika   = E_EVT.GetMinVerticalDepthConexToCorsika() ;
     double HighEnergyThHaCascadeEqConex     = E_EVT.GetHighEnergyThHaCascadeEqConex() ;
     double HighEnergyThMuCascadeEqConex     = E_EVT.GetHighEnergyThMuCascadeEqConex() ;
     double HighEnergyThEmCascadeEqConex     = E_EVT.GetHighEnergyThEmCascadeEqConex() ;
     double LowEnergyThHaCascadeEqConex      = E_EVT.GetLowEnergyThHaCascadeEqConex() ;
     double LowEnergyThMuCascadeEqConex      = E_EVT.GetLowEnergyThMuCascadeEqConex() ;
     double LowEnergyThEmCascadeEqConex      = E_EVT.GetLowEnergyThEmCascadeEqConex() ;
     double WeightLimitThinHadConex          = E_EVT.GetWeightLimitThinHadConex() ;
     double WeightLimitThinEmConex           = E_EVT.GetWeightLimitThinEmConex() ;
     double WeightLimitSamplingHadConex      = E_EVT.GetWeightLimitSamplingHadConex() ;
     double WeightLimitSamplingMuConex       = E_EVT.GetWeightLimitSamplingMuConex() ;
     double WeightLimitSamplingEmConex       = E_EVT.GetWeightLimitSamplingEmConex() ;
     int EVT_ENumber                        = E_EVT.GetENumber() ;
     double WeightedNGaObsLevels             = E_EVT.GetWeightedNGaObsLevels() ;
     double WeightedNElObsLevels             = E_EVT.GetWeightedNElObsLevels() ;
     double WeightedNHadObsLevels            = E_EVT.GetWeightedNHadObsLevels() ;
     double WeightedNMuObsLevels             = E_EVT.GetWeightedNMuObsLevels() ;
     double NWeightedParticlesWritten        = E_EVT.GetNWeightedParticlesWritten() ;
     double* NKGLatDistXLevel1               = E_EVT.GetNKGLatDistXLevel1() ;
     double* NKGLatDistYLevel1               = E_EVT.GetNKGLatDistYLevel1() ;
     double* NKGLatDistXYLevel1              = E_EVT.GetNKGLatDistXYLevel1() ;
     double* NKGLatDistYXLevel1              = E_EVT.GetNKGLatDistYXLevel1() ;
     double* NKGLatDistXLevel2               = E_EVT.GetNKGLatDistXLevel2() ;
     double* NKGLatDistYLevel2               = E_EVT.GetNKGLatDistYLevel2() ;
     double* NKGLatDistXYLevel2              = E_EVT.GetNKGLatDistXYLevel2() ;
     double* NKGLatDistYXLevel2              = E_EVT.GetNKGLatDistYXLevel2() ;
     double* ElNumberper100gcm2steps         = E_EVT.GetElNumberper100gcm2steps() ;
     double* PseudoAgeper100gcm2steps        = E_EVT.GetPseudoAgeper100gcm2steps() ;
     double* DistancesElDist                 = E_EVT.GetDistancesElDist() ;
     double* LocalPseudoAgeLevel1            = E_EVT.GetLocalPseudoAgeLevel1() ;
     double* LevelHeightsElectronNumbersgcm2 = E_EVT.GetLevelHeightsElectronNumbersgcm2() ;
     double* LevelHeightsElectronNumberscm   = E_EVT.GetLevelHeightsElectronNumberscm() ;
     double* DistanceBinsLocalPseudoAge      = E_EVT.GetDistanceBinsLocalPseudoAge() ;
     double* LocalPseudoAgeLevel2            = E_EVT.GetLocalPseudoAgeLevel2() ;
     double* ChargedParticlesLongDist        = E_EVT.GetChargedParticlesLongDist() ;
     double Chi2NdfFitLongDist               = E_EVT.GetChi2NdfFitLongDist() ;
     double WeightedNGaPartOutput            = E_EVT.GetWeightedNGaPartOutput() ;
     double WeightedNElPartOutput            = E_EVT.GetWeightedNElPartOutput() ;
     double WeightedNHadPartOutput           = E_EVT.GetWeightedNHadPartOutput() ;
     double WeightedNMuPartOutput            = E_EVT.GetWeightedNMuPartOutput() ;
     double NEmparticlesFromPreShower        = E_EVT.GetNEmparticlesFromPreShower() ;


     PrimPart.push_back(PrimPart_aux) ;
     PrimE.push_back(PrimE_aux) ;
     StartAltitude.push_back(StartAltitude_aux) ;
     HeightFirstInt.push_back(HeightFirstInt_aux) ;
     StartHeight.push_back(StartHeight_aux) ;
     B_x.push_back(B_x_aux) ;
     B_z.push_back(B_z_aux) ;
     Theta.push_back(Theta_aux) ;
     Phi.push_back(Phi_aux) ;
     px.push_back(px_aux) ;
     py.push_back(py_aux) ;
     pz.push_back(pz_aux) ;


     cout << "\n\n\n      *********************************************************" << endl ;
     cout << "          READING SHOWER " << EVT_Number << " / " << NShowers << " FROM RUN NUMBER " 
          << EVT_RUNNumber << endl << endl ; 
     cout << "Shower simulated in " << EVT_SimDate << " with CORSIKA version " << EVT_CORSIKA_version 
          << endl << endl;
     cout << "**********************" << endl ;
     cout << "Primary particle info:" << endl ;
     cout << "Particle ID " << PrimPart_aux << endl ;
     cout << "Energy " << PrimE_aux << " GeV" << endl ;
     cout << "Zenith " << Theta_aux*TMath::RadToDeg() << " deg  Phi " << Phi_aux*TMath::RadToDeg() 
          << " deg" << endl ;
     cout << "P = ( " << px_aux << " , " << py_aux << " , " << pz_aux << " ) GeV /c" << endl ;
     cout << "Starting altitude " << StartAltitude_aux << " g/cm2" << endl ;
     cout << "First target " << FirstTarget << endl ;
     cout << "Height of the first interaction " << HeightFirstInt_aux << " cm" << endl ;
     cout << "Starting height " << StartHeight_aux << " cm" << endl ; 
     cout << "**********************" << endl ;
     cout << "Number of observation levels " << EVT_NObsLevels << " levels located at " ;
     for(int i = 0; i < EVT_NObsLevels; i++)
      cout << EVT_ObsLevels[i] << " m  " ;
    
     cout << endl ;

     cout << "Number of different random number sequence " << RndmSeq << endl ;
     cout << "Random seeds and Call1 and Call2:" << endl ;

     for(int i = 0; i < 10; i++)  
       cout << Seeds[i] << "   " << RndmCalls1[i] << "   " << RndmCalls2[i] << endl ;

     cout << "Kinetic energy cuts [GeV]: " << EVT_KinEcutHad << " had   " << EVT_KinEcutMu
          << " mu   " << EVT_KinEcutEl << " el   " << EVT_KinEcutGa << " ga" << endl ;
     cout << "NFLAIN " << NFLAIN << " NFLDIF " << NFLDIF << " NFLPIO " << NFLPIO << " NFLPIF " << NFLPIF
          << " NFLCHE " << NFLCHE << " NFRAGM " << NFRAGM << endl ;
     cout << "Magnetic field (x,z) = ( " << MagFieldX << " , 0, " << MagFieldZ << " ) " << endl ;
     cout << "AngleArrayXdirMagNorth " << AngleArrayXdirMagNorth << endl ;

     cout << "\n\n GENERAL FLAGS" << endl ;
     cout << "EVT_EGS4flag " << EVT_EGS4flag << " EVT_NKGflag " << EVT_NKGflag << " CherFlag " << CherFlag
          << " NuFlag " << NuFlag << " MUADDIFlag " << MUADDIFlag << " MuMSFlag " << MuMSFlag
          << " CharmGenerationFlag " << CharmGenerationFlag << " HadronOriginFromEm " << HadronOriginFromEm
          << " CurvedAtmFlag " << CurvedAtmFlag << " ObsLevelCurvatureFlag " << ObsLevelCurvatureFlag
          << " ComputerFlag " << ComputerFlag << endl << endl ;
     cout << "Theta range between " << LowThetaRange << " and " << HighThetaRange << " deg" << endl ;
     cout << "Phi range between " << LowPhiRange << " and " << HighPhiRange << " deg" << endl ;
     cout << "Low/High energy hadronic interactions model " << LowHadModel << " / " << HighHadModel 
          << "   Transition between models at E = " << ETransitionLowHighHadModels << " GeV" << endl ;
     cout << "\n\n THINNING " << endl ;
     cout << "Energy fraction of thinning hadronic / electromagnetic " << EFracThinHad 
          << " / " << EFracThinEm << endl ;
     cout << "Maximum thinning weight hadronic / electromagnetic " << WMaxThinHad << " / " << WMaxThinEm 
          << " Maximum radius thinning " << MaxRadiusRadThin << " cm" ;

     cout << "\n\n HADRONIC INTERACTION MODELS FLAGS" << endl ;
     cout << "SIBYLL: Interaction " << SIBYLLIntFlag << "   cross-section " << SIBYLLXSecFlag << endl ;
     cout << "QGSJET: Interaction " << QGSJETIntFlag << "   cross-section " << QGSJETXSecFlag << endl ;
     cout << "DPMJET: Interaction " << DPMJETIntFlag << "   cross-section " << DPMJETXSecFlag << endl ;
     cout << "EPOS  : cross-section " << EPOSXSecFlag << endl ;

     cout << "\n\n EGS4 MS Step length factor: " << EGS4_MS_StepLength << endl ;
     cout << "NKG radial distribution " << NKGRadDist << " cm" << endl ;

     cout << "\n\n CHERENKOV DETECTOR PARAMETERS" << endl ;
     cout << "Bunch size " << CherBunchSize << endl ;
     cout << "Number of Cherenkov detectors (X,Y) = (" << NCherDetX << "," << NCherDetY << ")  " ;
     cout << "Grid spacing (X,Y) = (" << CherGridSpacingX << "," << CherGridSpacingY << ") cm  " ;
     cout << "Length spacing (X,Y) = (" << CherLengthSpacingX << "," << CherLengthSpacingY << ") cm" << endl ;
     cout << "Cherenkov to output " << ChertoOutput << endl ;
     cout << "Cherenkov low/high wavelength: " << CherLowWavelength << " / " << CherHighWavelength 
          << " nm" << endl ;
     cout << "Angle of view cone: Inner / outer " << InnerAngleViewCone << " / " << OuterAngleViewCone 
          << " deg" << endl ;           

     cout << "\n\n PIERRE AUGER OBSERVATORY" << endl ;
     cout << "Half width of stripe of detector rows " << HalfWidthStripesDetRowsAuger << " cm" << endl ;
     cout << "Detector distance between neighbouring detectors " << DetDistanceNeighbourDetsAuger 
          << " cm" << endl ;

     cout << "\n\n CONEX to CORSIKA" << endl ;
     cout << "Minimum vertical depth for transfer particles from CONEX to CORSIKA " 
          << MinVerticalDepthConexToCorsika << " g/cm2" << endl ;
     cout << "Low/high energy thresholds for cascade equations:" << endl ;
     cout << "Hadrons: " << LowEnergyThHaCascadeEqConex << " / " << HighEnergyThHaCascadeEqConex 
          << " GeV" << endl ;
     cout << "Muons  : " << LowEnergyThMuCascadeEqConex << " / " << HighEnergyThMuCascadeEqConex 
          << " GeV" << endl ;
     cout << "Em     : " << LowEnergyThEmCascadeEqConex << " / " << HighEnergyThEmCascadeEqConex 
          << " GeV" << endl ;
     cout << "Weight maximum limit: Hadronic " << WeightLimitThinHadConex << " Electromagnetic " 
          << WeightLimitThinEmConex << endl ;
     cout << "Weight limit for sampling: Hadronic " << WeightLimitSamplingHadConex 
          << " Muonic " << WeightLimitSamplingMuConex << " Electromagnetic " 
          << WeightLimitSamplingEmConex << endl ;

     cout << "\n\n EVENT END" << endl ;
     cout << "Number of event " << EVT_ENumber << endl ;
     cout << "Weight number of particles at the observation level(s):"<< endl ;
     cout << "Photons " << WeightedNGaObsLevels << "   Electrons " << WeightedNElObsLevels 
          << "   Hadrons " << WeightedNHadObsLevels << "   Muons " << WeightedNMuObsLevels << endl ;
     cout << "Total number of weighted particles written: " << NWeightedParticlesWritten << endl ;

     cout << "\n\n NKG LATERAL DISTRIBUTIONS" << endl ;
     cout << "            X           Y        XY        YX" << endl ;
     for(int i = 0; i < 21; i++)
      {
        cout << "------------------------------------------" << endl ;
        cout << "Level 1: " << NKGLatDistXLevel1[i] << "  " << NKGLatDistYLevel1[i] << "  "
             << NKGLatDistXYLevel1[i] << "  " << NKGLatDistYXLevel1[i] << endl ;
         cout << "Level 2: " << NKGLatDistXLevel2[i] << "  " << NKGLatDistYLevel2[i] << "  "
             << NKGLatDistXYLevel2[i] << "  " << NKGLatDistYXLevel2[i] << endl ;
      }

     cout << "\n\nElectron number per 100 g/cm2 steps:" << endl ;
     for(int i = 0; i < 10; i++)
      cout << "Step " << i << "   " << ElNumberper100gcm2steps[i] << endl ;

     cout << "\n\nPseudo age per 100 g/cm2 steps:" << endl ;
     for(int i = 0; i < 10; i++)
      cout << "Step " << i << "   " << PseudoAgeper100gcm2steps[i] << endl ;

     cout << "\n\nDistances of the electron distribution:" << endl ;
     for(int i = 0; i < 10; i++)
      cout << "Step " << i << "   " << DistancesElDist[i] << endl ;

     cout << "\n\nLevel heights of the electron number in g/cm2 and in cm:" << endl ;
     for(int i = 0; i < 10; i++)
      cout << "Step " << i << "   " << LevelHeightsElectronNumbersgcm2[i] << "   " 
           << LevelHeightsElectronNumberscm[i] << endl ;

     cout << "\n\nDistance of bins in local pseudo age:" << endl ;
     for(int i = 0; i < 10; i++)
      cout << "Step " << i << "   " << DistanceBinsLocalPseudoAge[i] << endl ;

     cout << "\n\nLocal pseudo age:\n          Level 1     Level2" << endl ;
     for(int i = 0; i < 10; i++)
      cout << "Step " << i << "   " << LocalPseudoAgeLevel1[i] << "   " << LocalPseudoAgeLevel2[i] << endl ;

     cout << "\n\nLongitudinal distribution of charged particles:" << endl ;
     for(int i = 0; i < 6; i++)
      cout << "Step " << i << "   " << ChargedParticlesLongDist[i] << endl ;

     cout << "\n\nReduced Chi2 of the longitudinal distribution fit " << Chi2NdfFitLongDist << endl ;
     cout << "Weighted number of output particles:" << endl ;
     cout << "Photons: " << WeightedNGaPartOutput << "   Electrons: " << WeightedNElPartOutput 
          << "   Hadrons: " << WeightedNHadPartOutput << "   Muons: " << WeightedNMuPartOutput << endl ;
     cout << "Number of electromagnetic particles from pre-shower: " << NEmparticlesFromPreShower << endl ;
   }

   vector<double> Shower_Params = {} ;
   
   Shower_Params.push_back( PrimE.at(0) ) ;
   Shower_Params.push_back( Theta.at(0)*TMath::RadToDeg() ) ;
   Shower_Params.push_back( Phi.at(0)*TMath::RadToDeg() ) ;

   return Shower_Params;
}

void ReadLONG(string ROOTFile)
{
  cout << "\n\nREADING LONG BLOCK" << endl ;

  TFile f( ROOTFile.c_str(), "READ" ) ;
  f.cd() ;

  for(int iShower = 1; iShower <= NProcessedShowers; iShower++)
   {
     int LONG_EvtNumber, LONG_PrimPartID ;
     double LONG_PrimPartE ;
     double LONG_FirstIntHeight, LONG_Theta, LONG_Phi ;
     double LONG_KinEcutoffHad, LONG_KinEcutoffMu, LONG_KinEcutoffEl, LONG_KinEcutoffGa ;
     vector <double> VerticalDepth ;
     vector <double> GammaRays ;
     vector <double> Positrons ;
     vector <double> Electrons ;
     vector <double> AntiMuons ;
     vector <double> Muons ;
     vector <double> Hadrons ;
     vector <double> ChargedParts ;
     vector <double> Nuclei ;
     vector <double> NCherPhotons ;
   
     if( f.Get( Form("tLONG_shower%i",iShower) ) ) 
      {
         ReadLONGInfo L_LONG( ROOTFile, iShower ) ;

         LONG_EvtNumber      = L_LONG.GetEVTNumber() ;
         LONG_PrimPartID     = L_LONG.GetPrimPartID() ;
         LONG_PrimPartE      = L_LONG.GetPrimEnergy() ;
         LONG_FirstIntHeight = L_LONG.GetFirstIntHeight() ;
         LONG_Theta          = L_LONG.GetTheta() ;
         LONG_Phi            = L_LONG.GetPhi() ;
         LONG_KinEcutoffHad  = L_LONG.GetKinEcutHad() ;
         LONG_KinEcutoffMu   = L_LONG.GetKinEcutMu() ;
         LONG_KinEcutoffEl   = L_LONG.GetKinEcutEl() ;
         LONG_KinEcutoffGa   = L_LONG.GetKinEcutGa() ;
         VerticalDepth       = L_LONG.GetVerticalDepth() ;
         GammaRays           = L_LONG.GetGammaRays() ;
         Positrons           = L_LONG.GetPositrons() ;
         Electrons           = L_LONG.GetElectrons() ;
         AntiMuons           = L_LONG.GetAntiMuons() ;
         Muons               = L_LONG.GetMuons() ;
         Hadrons             = L_LONG.GetHadrons() ;
         ChargedParts        = L_LONG.GetChargedParts() ;
         NCherPhotons        = L_LONG.GetNCherPhotons() ;

         cout << "\n\n\n      *********************************************************" << endl ;
         cout << "          READING LONG BLOCK FROM SHOWER " << LONG_EvtNumber << " / " << NShowers << endl 
              << endl ;
         cout << "Primary particle ID: " << LONG_PrimPartID << "  Energy " << LONG_PrimPartE << " GeV" << endl ;
         cout << "Primary particle zenith angle " << LONG_Theta*TMath::RadToDeg() 
              << " deg  azimuth angle " << LONG_Phi*TMath::RadToDeg() << " deg" << endl ;
         cout << "Height of the first interaction: " << LONG_FirstIntHeight << " g/cm2" << endl ; 
         cout << "Kinetic energy cuts [GeV]: Hadrons " << LONG_KinEcutoffHad << "   Muons " << LONG_KinEcutoffMu
              << "   Electrons " << LONG_KinEcutoffEl << "   Photons " << LONG_KinEcutoffGa << endl ;  

         // const int N = VerticalDepth.size() ;
         
         // cout << "X      Gammas     Positrons  Electrons  AntiMuons  Muons  Hadrons  ChargedParts  NCherPhotons" << endl ;
         // for( int i = 0; i < N; i++ )
         //  cout << VerticalDepth.at(i) << "  " << GammaRays.at(i) << "  " << Positrons.at(i) << "  " 
         //       << Electrons.at(i) << "  " << AntiMuons.at(i) << "  " << Muons.at(i) << "  "
         //       << Hadrons.at(i) << "  " << ChargedParts.at(i) << "  " << NCherPhotons.at(i) << endl ;
    }

   if( !(f.Get( Form("tLONG_shower%i",iShower) )) ) 
       break ;
   } 
}

void ClearVectors()
{
  PrimPart.clear() ;
  PrimE.clear() ;
  StartAltitude.clear() ;
  HeightFirstInt.clear() ;
  StartHeight.clear() ;
  B_x.clear() ;
  B_z.clear() ;
  Theta.clear() ;
  Phi.clear() ;
  px.clear() ;
  py.clear() ;
  pz.clear() ;
}


void PrintHelp()
{ 
  cout << "\n\nIMPORTANT: Generate output directory MuonStudies_Outputs first!!!!" << endl << endl ;
  cout << endl << "Usage: ./ReadTTree [ROOTFILE]" << endl ;
  cout << "[ROOTFILE]  - Path to ROOT file produced with corsika_reader program -" << endl ;
  cout << "         ****  Reconstruction of the apparent MPDs ****" << endl ;

}

void PrintIO(string ROOTFile, string InpDirName,string PATH)
{
  cout << "\n\n ************************************** " << endl << endl ;
  cout << "          INPUTS " << endl ;
  cout << "Reading input ROOT file  : " << ROOTFile << endl ;
  cout << "\n          OUTPUTS " << endl ;
  cout << "MPD ROOT files will be saved at: " << PATH << endl << endl ;
  cout << " ************************************** " << endl << endl ;
}

string GetOutDirName(string ROOTFileDir)
{
  size_t remove = ROOTFileDir.rfind( "/" ) ;
  cout << remove << endl; 

  string dirName = ROOTFileDir.substr(remove+1) ;
  cout << dirName << endl; 
  return dirName ;
}


string GetInDirName(string ROOTFile)
{
  string str1     = "DAT" ;

  size_t remove = 14 ;

  remove = ROOTFile.find(str1) ;

  string dirName = ROOTFile.substr(0,remove-1) ;
  return dirName ;
}

void ProcessFile(string ROOTFile, string ROOTFileDir, string PATH)
{
  PrintIO( ROOTFile, ROOTFileDir, PATH ) ;
 
  ReadRUN(ROOTFile) ;
  cout << endl << endl ;
  vector<double> PrimE_Zenith = ReadEVT(ROOTFile) ;
 
  TFile f( ROOTFile.c_str(), "READ" ) ;
  f.cd() ;
 
  MPD Calc_aMPD( PATH, ROOTFile ) ;
  Calc_aMPD.SetAtmParams(HATM,AATM,BATM,CATM) ;
 
  for(int iShower = 1; iShower <= NProcessedShowers; iShower++)
   {
     // ******** MPD STUDIES ******** //
     if( f.Get( Form("tPART_shower%i",iShower) ) )
      {
        Calc_aMPD.SetGroundLevel(ObsLevels[0]) ;  // Ground level is in meters
        Calc_aMPD.SetGeomagneticField( B_x.at(iShower-1), B_z.at(iShower-1) ) ; // x and z Geomagnetic field in muT
        Calc_aMPD.SetPrimaryTheta( Theta.at(iShower-1) ) ;
        Calc_aMPD.SetPrimaryPhi( Phi.at(iShower-1) ) ;
        Calc_aMPD.SetStartingAltitude( StartHeight.at(iShower-1) ) ;
 
        Calc_aMPD.ReadPARTTree( ROOTFile, iShower ) ;

        Calc_aMPD.FillMPDTree( iShower, PrimE_Zenith ) ;
      }
   }

  f.Close() ;
 
  ClearVectors() ;
}
