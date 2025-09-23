//-------------------------------------------------------------------------------
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#include "ReadEVTInfo.h"

using namespace std;

ReadEVTInfo::ReadEVTInfo( string ROOTFile, int iShower ) 
{
  TFile f_in( ROOTFile.c_str(), "READ" ) ;
  f_in.cd() ;
  TTree* tEVT = (TTree*)f_in.Get( Form("tEVT_shower%i",iShower) ) ;
  const Int_t N1 = tEVT->GetEntries() ;

  tEVT->SetBranchAddress("RunNumber",&fEVTRunNumber) ;
  tEVT->SetBranchAddress("Number",&fEVTNumber) ;
  tEVT->SetBranchAddress("RunDate",&fEVTRunDate) ;
  tEVT->SetBranchAddress("ProgVersion",&fCORSIKAVersion) ;
  tEVT->SetBranchAddress("NObsLevels",&fNObsLevels) ;
  tEVT->SetBranchAddress("iObsLevelHeight",fiObsLevelHeight) ;
  tEVT->SetBranchAddress("PrimPart",&fPrimPart) ;
  tEVT->SetBranchAddress("PrimEnergy",&fPrimEnergy) ;
  tEVT->SetBranchAddress("StartAltitude",&fShowerStartAltitude) ;
  tEVT->SetBranchAddress("NFirstTarget",&fNFisrtTarget) ;
  tEVT->SetBranchAddress("HeightFirstInt",&fHeightFirstInteracion) ;
  tEVT->SetBranchAddress("StartingHeight",&fStartingHeight) ;
  tEVT->SetBranchAddress("px",&fpx) ;
  tEVT->SetBranchAddress("py",&fpy) ;
  tEVT->SetBranchAddress("pz",&fpz) ;
  tEVT->SetBranchAddress("Theta",&fTheta) ;
  tEVT->SetBranchAddress("Phi",&fPhi) ;
  tEVT->SetBranchAddress("PhiCorr",&fPhiCorr) ;
  tEVT->SetBranchAddress("NRndmSeq",&fRndmSeq) ;
  tEVT->SetBranchAddress("Seed",fSeeds) ;
  tEVT->SetBranchAddress("RndmCalls1",fRndmCalls1) ;
  tEVT->SetBranchAddress("RndmCalls2",fRndmCalls2) ;
  tEVT->SetBranchAddress("KinEcutHad",&fKinEcutHad) ;
  tEVT->SetBranchAddress("KinEcutMu",&fKinEcutMu) ;
  tEVT->SetBranchAddress("KinEcutEl",&fKinEcutEl) ;
  tEVT->SetBranchAddress("KinEcutGa",&fKinEcutGa) ;
  tEVT->SetBranchAddress("NFLAIN",&fNFLAIN) ;
  tEVT->SetBranchAddress("NFLDIF",&fNFLDIF) ;
  tEVT->SetBranchAddress("NFLPIO",&fNFLPIO) ;
  tEVT->SetBranchAddress("NFLPIF",&fNFLPIF) ;
  tEVT->SetBranchAddress("NFLCHE",&fNFLCHE) ;
  tEVT->SetBranchAddress("NFRAGM",&fNFRAGM) ;
  tEVT->SetBranchAddress("MagFieldX",&fMagFieldX) ;
  tEVT->SetBranchAddress("MagFieldZ",&fMagFieldZ) ;
  tEVT->SetBranchAddress("AngleArrayXdirMagNorth",&fAngleArrayXdirMagNorth) ;
  tEVT->SetBranchAddress("EGS4flag",&fEGS4flag) ;
  tEVT->SetBranchAddress("NKGflag",&fNKGflag) ;
  tEVT->SetBranchAddress("CherFlag",&fCherFlag) ;
  tEVT->SetBranchAddress("NuFlag",&fNuFlag) ;
  tEVT->SetBranchAddress("MUADDIFlag",&fMUADDIFlag) ;
  tEVT->SetBranchAddress("MuMSFlag",&fMuMSFlag) ;
  tEVT->SetBranchAddress("CharmGenerationFlag",&fCharmGenerationFlag) ;
  tEVT->SetBranchAddress("HadronOriginFromEm",&fHadronOriginFromEm) ;
  tEVT->SetBranchAddress("CurvedAtmFlag",&fCurvedAtmFlag) ;
  tEVT->SetBranchAddress("ObsLevelCurvatureFlag",&fObsLevelCurvatureFlag) ;
  tEVT->SetBranchAddress("ComputerFlag",&fComputerFlag) ;
  tEVT->SetBranchAddress("LowThetaRange",&fLowThetaRange) ;
  tEVT->SetBranchAddress("HighThetaRange",&fHighThetaRange) ;
  tEVT->SetBranchAddress("LowPhiRange",&fLowPhiRange) ;
  tEVT->SetBranchAddress("HighPhiRange",&fHighPhiRange) ;
  tEVT->SetBranchAddress("LowHadModel",&fLowHadModel) ;
  tEVT->SetBranchAddress("HighHadModel",&fHighHadModel) ;
  tEVT->SetBranchAddress("ETransitionLowHighHadModels",&fETransitionLowHighHadModels) ;
  tEVT->SetBranchAddress("EFracThinHad",&fEFracThinHad) ;
  tEVT->SetBranchAddress("EFracThinEm",&fEFracThinEm) ;
  tEVT->SetBranchAddress("WMaxThinHad",&fWMaxThinHad) ;
  tEVT->SetBranchAddress("WMaxThinEm",&fWMaxThinEm) ;
  tEVT->SetBranchAddress("MaxRadiusRadThin",&fMaxRadiusRadThin) ;

  tEVT->SetBranchAddress("SIBYLLIntFlag",&fSIBYLLIntFlag) ;
  tEVT->SetBranchAddress("SIBYLLXSecFlag",&fSIBYLLXSecFlag) ;
  tEVT->SetBranchAddress("QGSJETIntFlag",&fQGSJETIntFlag) ;
  tEVT->SetBranchAddress("QGSJETXSecFlag",&fQGSJETXSecFlag) ;
  tEVT->SetBranchAddress("DPMJETIntFlag",&fDPMJETIntFlag) ;
  tEVT->SetBranchAddress("DPMJETXSecFlag",&fDPMJETXSecFlag) ;
  tEVT->SetBranchAddress("EPOSXSecFlag",&fEPOSXSecFlag) ;

  tEVT->SetBranchAddress("EGS4_MS_StepLength",&fEGS4_MS_StepLength) ;
  tEVT->SetBranchAddress("NKGRadDist",&fNKGRadDist) ;

  tEVT->SetBranchAddress("CherBunchSize",&fCherBunchSize) ;
  tEVT->SetBranchAddress("NCherDetX",&fNCherDetX) ;
  tEVT->SetBranchAddress("NCherDetY",&fNCherDetY) ;
  tEVT->SetBranchAddress("CherGridSpacingX",&fCherGridSpacingX) ;
  tEVT->SetBranchAddress("CherGridSpacingY",&fCherGridSpacingY) ;
  tEVT->SetBranchAddress("CherLengthSpacingX",&fCherLengthSpacingX) ;
  tEVT->SetBranchAddress("CherLengthSpacingY",&fCherLengthSpacingY) ;
  tEVT->SetBranchAddress("ChertoOutput",&fChertoOutput) ;
  tEVT->SetBranchAddress("CherLowWavelength",&fCherLowWavelength) ;
  tEVT->SetBranchAddress("CherHighWavelength",&fCherHighWavelength) ;

  tEVT->SetBranchAddress("InnerAngleViewCone",&fInnerAngleViewCone) ;
  tEVT->SetBranchAddress("OuterAngleViewCone",&fOuterAngleViewCone) ;

  tEVT->SetBranchAddress("SkimmingIncidenceFlag",&fSkimmingIncidenceFlag) ;
  tEVT->SetBranchAddress("SkimmingAltitudeHorizontalShowerAxis",&fSkimmingAltitudeHorizontalShowerAxis) ;

  tEVT->SetBranchAddress("MinVerticalDepthConexToCorsika",&fMinVerticalDepthConexToCorsika) ;
  tEVT->SetBranchAddress("HighEnergyThHaCascadeEqConex",&fHighEnergyThHaCascadeEqConex) ;
  tEVT->SetBranchAddress("HighEnergyThMuCascadeEqConex",&fHighEnergyThMuCascadeEqConex) ;
  tEVT->SetBranchAddress("HighEnergyThEmCascadeEqConex",&fHighEnergyThEmCascadeEqConex) ;
  tEVT->SetBranchAddress("LowEnergyThHaCascadeEqConex",&fLowEnergyThHaCascadeEqConex) ;
  tEVT->SetBranchAddress("LowEnergyThMuCascadeEqConex",&fLowEnergyThMuCascadeEqConex) ;
  tEVT->SetBranchAddress("LowEnergyThEmCascadeEqConex",&fLowEnergyThEmCascadeEqConex) ;
  tEVT->SetBranchAddress("WeightLimitThinHadConex",&fWeightLimitThinHadConex) ;
  tEVT->SetBranchAddress("WeightLimitThinEmConex",&fWeightLimitThinEmConex) ;
  tEVT->SetBranchAddress("WeightLimitSamplingHadConex",&fWeightLimitSamplingHadConex) ;
  tEVT->SetBranchAddress("WeightLimitSamplingMuConex",&fWeightLimitSamplingMuConex) ;
  tEVT->SetBranchAddress("WeightLimitSamplingEmConex",&fWeightLimitSamplingEmConex) ;

  tEVT->SetBranchAddress("HalfWidthStripesDetRowsAuger",&fHalfWidthStripesDetRowsAuger) ;
  tEVT->SetBranchAddress("DetDistanceNeighbourDetsAuger",&fDetDistanceNeighbourDetsAuger) ;

  for( Int_t i = 0; i < N1; i++ )
   tEVT->GetEntry(i) ;


  TTree* tEVTE = (TTree*)f_in.Get( Form("tEVTE_shower%i",iShower) ) ;
  const Int_t N2 = tEVTE->GetEntries() ;
 
  tEVTE->SetBranchAddress("NumberE",&fENumber) ;
  tEVTE->SetBranchAddress("WeightedNGaObsLevels",&fWeightedNGaObsLevels) ;
  tEVTE->SetBranchAddress("WeightedNElObsLevels",&fWeightedNElObsLevels) ;
  tEVTE->SetBranchAddress("WeightedNHadObsLevels",&fWeightedNHadObsLevels) ;
  tEVTE->SetBranchAddress("WeightedNMuObsLevels",&fWeightedNMuObsLevels) ;
  tEVTE->SetBranchAddress("NWeightedParticlesWritten",&fNWeightedParticlesWritten) ;
  tEVTE->SetBranchAddress("NKGLatDistXLevel1",fNKGLatDistXLevel1) ;
  tEVTE->SetBranchAddress("NKGLatDistYLevel1",fNKGLatDistYLevel1) ;
  tEVTE->SetBranchAddress("NKGLatDistXYLevel1",fNKGLatDistXYLevel1) ;
  tEVTE->SetBranchAddress("NKGLatDistYXLevel1",fNKGLatDistYXLevel1) ;
  tEVTE->SetBranchAddress("NKGLatDistXLevel2",fNKGLatDistXLevel2) ;
  tEVTE->SetBranchAddress("NKGLatDistYLevel2",fNKGLatDistYLevel2) ;
  tEVTE->SetBranchAddress("NKGLatDistXYLevel2",fNKGLatDistXYLevel2) ;
  tEVTE->SetBranchAddress("NKGLatDistYXLevel2",fNKGLatDistYXLevel2) ;
  tEVTE->SetBranchAddress("ElNumberper100gcm2steps",fElNumberper100gcm2steps) ;
  tEVTE->SetBranchAddress("PseudoAgeper100gcm2steps",fPseudoAgeper100gcm2steps) ;
  tEVTE->SetBranchAddress("DistancesElDist",fDistancesElDist) ;
  tEVTE->SetBranchAddress("LocalPseudoAgeLevel1",fLocalPseudoAgeLevel1) ;
  tEVTE->SetBranchAddress("LevelHeightsElectronNumbersgcm2",fLevelHeightsElectronNumbersgcm2) ;
  tEVTE->SetBranchAddress("LevelHeightsElectronNumberscm",fLevelHeightsElectronNumberscm) ;
  tEVTE->SetBranchAddress("DistanceBinsLocalPseudoAge",fDistanceBinsLocalPseudoAge) ;
  tEVTE->SetBranchAddress("LocalPseudoAgeLevel2",fLocalPseudoAgeLevel2) ;
  tEVTE->SetBranchAddress("ChargedParticlesLongDist",fChargedParticlesLongDist) ;
  tEVTE->SetBranchAddress("Chi2NdfFitLongDist",&fChi2NdfFitLongDist) ;
  tEVTE->SetBranchAddress("WeightedNGaPartOutput",&fWeightedNGaPartOutput) ;
  tEVTE->SetBranchAddress("WeightedNElPartOutput",&fWeightedNElPartOutput) ;
  tEVTE->SetBranchAddress("WeightedNHadPartOutput",&fWeightedNHadPartOutput) ;
  tEVTE->SetBranchAddress("WeightedNMuPartOutput",&fWeightedNMuPartOutput) ;
  tEVTE->SetBranchAddress("NEmparticlesFromPreShower",&fNEmparticlesFromPreShower) ;

  for( Int_t i = 0; i < N2; i++ )
   tEVTE->GetEntry(i) ;
}

ReadEVTInfo::~ReadEVTInfo() {;} 


//--------------------------------------------------
//--------------------------------------------------

int ReadEVTInfo::GetEVTRunNumber() { return fEVTRunNumber ; }
int ReadEVTInfo::GetEVTNumber() { return fEVTNumber ; }
long ReadEVTInfo::GetEVTRunDate() { return fEVTRunDate ; }
double ReadEVTInfo::GetCORSIKAVersion() { return fCORSIKAVersion ; }
int ReadEVTInfo::GetNObsLevels() { return fNObsLevels ; }

double* ReadEVTInfo::GetiObsLevelHeight() 
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fiObsLevelHeight[i] ;

  return vec ;
}

int ReadEVTInfo::GetPrimPart() { return fPrimPart ; }
double ReadEVTInfo::GetPrimEnergy() { return fPrimEnergy ; }
double ReadEVTInfo::GetShowerStartAltitude() { return fShowerStartAltitude ; }
double ReadEVTInfo::GetNFisrtTarget() { return fNFisrtTarget ; }
double ReadEVTInfo::GetHeightFirstInteracion() { return fHeightFirstInteracion ; }
double ReadEVTInfo::GetStartingHeight() { return fStartingHeight ; }
double ReadEVTInfo::Getpx() { return fpx ; }
double ReadEVTInfo::Getpy() { return fpy ; }
double ReadEVTInfo::Getpz() { return fpz ; }
double ReadEVTInfo::GetTheta() { return fTheta ; }
double ReadEVTInfo::GetPhi() { return fPhi ; }
double ReadEVTInfo::GetPhiCorr() { return fPhiCorr ; }
int ReadEVTInfo::GetNRndmSeq() { return fRndmSeq ; }

int* ReadEVTInfo::GetSeeds()
{
  static int vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fSeeds[i] ;

  return vec ;
}

int* ReadEVTInfo::GetRndmCalls1()
{
  static int vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fRndmCalls1[i] ;

  return vec ;
}

int* ReadEVTInfo::GetRndmCalls2()
{
  static int vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fRndmCalls2[i] ;

  return vec ;
}

double ReadEVTInfo::GetKinEcutHad() { return fKinEcutHad ; }
double ReadEVTInfo::GetKinEcutMu() { return fKinEcutMu ; }
double ReadEVTInfo::GetKinEcutEl() { return fKinEcutEl ; }
double ReadEVTInfo::GetKinEcutGa() { return fKinEcutGa ; }
int ReadEVTInfo::GetNFLAIN() { return fNFLAIN ; }
int ReadEVTInfo::GetNFLDIF() { return fNFLDIF ; }
int ReadEVTInfo::GetNFLPIO() { return fNFLPIO ; }
int ReadEVTInfo::GetNFLPIF() { return fNFLPIF ; }
int ReadEVTInfo::GetNFLCHE() { return fNFLCHE ; }
int ReadEVTInfo::GetNFRAGM() { return fNFRAGM ; }
double ReadEVTInfo::GetMagFieldX() { return fMagFieldX ; }
double ReadEVTInfo::GetMagFieldZ() { return fMagFieldZ ; }
double ReadEVTInfo::GetAngleArrayXdirMagNorth() { return fAngleArrayXdirMagNorth ; }
bool ReadEVTInfo::GetEGS4flag() { return fEGS4flag ; }
bool ReadEVTInfo::GetNKGflag() { return fNKGflag ; }
bool ReadEVTInfo::GetCherFlag() { return fCherFlag ; }
bool ReadEVTInfo::GetNuFlag() { return fNuFlag ; }
bool ReadEVTInfo::GetMUADDIFlag() { return fMUADDIFlag ; }
bool ReadEVTInfo::GetMuMSFlag() { return fMuMSFlag ; }
bool ReadEVTInfo::GetCharmGenerationFlag() { return fCharmGenerationFlag ; }
bool ReadEVTInfo::GetHadronOriginFromEm() { return fHadronOriginFromEm ; }
bool ReadEVTInfo::GetCurvedAtmFlag() { return fCurvedAtmFlag ; }
bool ReadEVTInfo::GetObsLevelCurvatureFlag() { return fObsLevelCurvatureFlag ; }
bool ReadEVTInfo::GetComputerFlag() { return fComputerFlag ; }
double ReadEVTInfo::GetLowThetaRange() { return fLowThetaRange ; }
double ReadEVTInfo::GetHighThetaRange() { return fHighThetaRange ; }
double ReadEVTInfo::GetLowPhiRange() { return fLowPhiRange ; }
double ReadEVTInfo::GetHighPhiRange() { return fHighPhiRange ; }
double ReadEVTInfo::GetLowHadModel() { return fLowHadModel ; }
double ReadEVTInfo::GetHighHadModel() { return fHighHadModel; }
double ReadEVTInfo::GetETransitionLowHighHadModels() { return fETransitionLowHighHadModels ; }
double ReadEVTInfo::GetEFracThinHad() { return fEFracThinHad ; }
double ReadEVTInfo::GetEFracThinEm() { return fEFracThinEm ; }
double ReadEVTInfo::GetWMaxThinHad() { return fWMaxThinHad ; }
double ReadEVTInfo::GetWMaxThinEm() { return fWMaxThinEm ; }
double ReadEVTInfo::GetMaxRadiusRadThin() { return fMaxRadiusRadThin ; }
bool ReadEVTInfo::GetSIBYLLIntFlag() { return fSIBYLLIntFlag ; }
bool ReadEVTInfo::GetSIBYLLXSecFlag() { return fSIBYLLXSecFlag ; }
bool ReadEVTInfo::GetQGSJETIntFlag() { return fQGSJETIntFlag ; }
bool ReadEVTInfo::GetQGSJETXSecFlag() { return fQGSJETXSecFlag ; }
bool ReadEVTInfo::GetDPMJETIntFlag() { return fDPMJETIntFlag ; }
bool ReadEVTInfo::GetDPMJETXSecFlag() { return fDPMJETXSecFlag ; }
bool ReadEVTInfo::GetEPOSXSecFlag() { return fEPOSXSecFlag ; }

double ReadEVTInfo::GetEGS4_MS_StepLength() { return fEGS4_MS_StepLength ; }
double ReadEVTInfo::GetNKGRadDist() { return fNKGRadDist ; }

double ReadEVTInfo::GetCherBunchSize() { return fCherBunchSize ; }
double ReadEVTInfo::GetNCherDetX() { return fNCherDetX ; }
double ReadEVTInfo::GetNCherDetY() { return fNCherDetY ; }
double ReadEVTInfo::GetCherGridSpacingX() { return fCherGridSpacingX ; }
double ReadEVTInfo::GetCherGridSpacingY() { return fCherGridSpacingY ; }
double ReadEVTInfo::GetCherLengthSpacingX() { return fCherLengthSpacingX ; }
double ReadEVTInfo::GetCherLengthSpacingY() { return fCherLengthSpacingY ; }
double ReadEVTInfo::GetChertoOutput() { return fChertoOutput ; }
double ReadEVTInfo::GetCherLowWavelength() { return fCherLowWavelength ; }
double ReadEVTInfo::GetCherHighWavelength() { return fCherHighWavelength ; }

double ReadEVTInfo::GetInnerAngleViewCone() { return fInnerAngleViewCone ; }
double ReadEVTInfo::GetOuterAngleViewCone() { return fOuterAngleViewCone ; }

bool ReadEVTInfo::GetSkimmingIncidenceFlag() { return fSkimmingIncidenceFlag ; }
double ReadEVTInfo::GetSkimmingAltitudeHorizontalShowerAxis() { return fSkimmingAltitudeHorizontalShowerAxis ; }

// CONEX
double ReadEVTInfo::GetMinVerticalDepthConexToCorsika() { return fMinVerticalDepthConexToCorsika ; }
double ReadEVTInfo::GetHighEnergyThHaCascadeEqConex() { return fHighEnergyThHaCascadeEqConex ; }
double ReadEVTInfo::GetHighEnergyThMuCascadeEqConex() { return fHighEnergyThMuCascadeEqConex ; }
double ReadEVTInfo::GetHighEnergyThEmCascadeEqConex() { return fHighEnergyThEmCascadeEqConex ; }
double ReadEVTInfo::GetLowEnergyThHaCascadeEqConex() { return fLowEnergyThHaCascadeEqConex ; }
double ReadEVTInfo::GetLowEnergyThMuCascadeEqConex() { return fLowEnergyThMuCascadeEqConex ; }
double ReadEVTInfo::GetLowEnergyThEmCascadeEqConex() { return fLowEnergyThEmCascadeEqConex ; }
double ReadEVTInfo::GetWeightLimitThinHadConex() { return fWeightLimitThinHadConex ; }
double ReadEVTInfo::GetWeightLimitThinEmConex() { return fWeightLimitThinEmConex ; }
double ReadEVTInfo::GetWeightLimitSamplingHadConex() { return fWeightLimitSamplingHadConex ; }
double ReadEVTInfo::GetWeightLimitSamplingMuConex() { return fWeightLimitSamplingMuConex ; }
double ReadEVTInfo::GetWeightLimitSamplingEmConex() { return fWeightLimitSamplingEmConex ; }

// Auger
double ReadEVTInfo::GetHalfWidthStripesDetRowsAuger() { return fHalfWidthStripesDetRowsAuger ; }
double ReadEVTInfo::GetDetDistanceNeighbourDetsAuger() { return fDetDistanceNeighbourDetsAuger ; }

// EVT END  
int ReadEVTInfo::GetENumber() { return fENumber ; }
double ReadEVTInfo::GetWeightedNGaObsLevels() { return fWeightedNGaObsLevels ; }
double ReadEVTInfo::GetWeightedNElObsLevels() { return fWeightedNElObsLevels ; }
double ReadEVTInfo::GetWeightedNHadObsLevels() { return fWeightedNHadObsLevels ; }
double ReadEVTInfo::GetWeightedNMuObsLevels() { return fWeightedNMuObsLevels ; }
double ReadEVTInfo::GetNWeightedParticlesWritten() { return fNWeightedParticlesWritten ; }

double* ReadEVTInfo::GetNKGLatDistXLevel1()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistXLevel1[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistYLevel1()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistYLevel1[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistXYLevel1()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistXYLevel1[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistYXLevel1()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistYXLevel1[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistXLevel2()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistXLevel2[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistYLevel2()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistYLevel2[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistXYLevel2()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistXYLevel2[i] ;

  return vec ;
}

double* ReadEVTInfo::GetNKGLatDistYXLevel2()
{
  static double vec[21] ;

  for(int i = 0; i < 21; i++)
   vec[i] = fNKGLatDistYXLevel2[i] ;

  return vec ;
}

double* ReadEVTInfo::GetElNumberper100gcm2steps()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fElNumberper100gcm2steps[i] ;

  return vec ;
}

double* ReadEVTInfo::GetPseudoAgeper100gcm2steps()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fPseudoAgeper100gcm2steps[i] ;

  return vec ;
}

double* ReadEVTInfo::GetDistancesElDist()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fDistancesElDist[i] ;

  return vec ;
}

double* ReadEVTInfo::GetLocalPseudoAgeLevel1()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fLocalPseudoAgeLevel1[i] ;

  return vec ;
}

double* ReadEVTInfo::GetLevelHeightsElectronNumbersgcm2()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fLevelHeightsElectronNumbersgcm2[i] ;

  return vec ;
}

double* ReadEVTInfo::GetLevelHeightsElectronNumberscm()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fLevelHeightsElectronNumberscm[i] ;

  return vec ;
}

double* ReadEVTInfo::GetDistanceBinsLocalPseudoAge()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fDistanceBinsLocalPseudoAge[i] ;

  return vec ;
}

double* ReadEVTInfo::GetLocalPseudoAgeLevel2()
{
  static double vec[10] ;

  for(int i = 0; i < 10; i++)
   vec[i] = fLocalPseudoAgeLevel2[i] ;

  return vec ;
}

double* ReadEVTInfo::GetChargedParticlesLongDist()
{
  static double vec[6] ;

  for(int i = 0; i < 6; i++)
   vec[i] = fChargedParticlesLongDist[i] ;

  return vec ;
}

double ReadEVTInfo::GetChi2NdfFitLongDist() { return fChi2NdfFitLongDist ; }
double ReadEVTInfo::GetWeightedNGaPartOutput() { return fWeightedNGaPartOutput ; }
double ReadEVTInfo::GetWeightedNElPartOutput() { return fWeightedNElPartOutput ; }
double ReadEVTInfo::GetWeightedNHadPartOutput() { return fWeightedNHadPartOutput ; }
double ReadEVTInfo::GetWeightedNMuPartOutput() { return fWeightedNMuPartOutput ; }
double ReadEVTInfo::GetNEmparticlesFromPreShower() { return fNEmparticlesFromPreShower ; }
 
