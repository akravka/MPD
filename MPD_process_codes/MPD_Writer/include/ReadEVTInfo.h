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


class ReadEVTInfo 
{
 public:
  ReadEVTInfo(string ROOTFile, int iShower) ;  // class constructor
  ~ReadEVTInfo()                            ;  // class destructor

  int GetEVTRunNumber()                           ;
  int GetEVTNumber()                              ;
  long GetEVTRunDate()                            ;
  double GetCORSIKAVersion()                      ;
  int GetNObsLevels()                             ;
  double* GetiObsLevelHeight()                    ;
  int GetPrimPart()                               ;
  double GetPrimEnergy()                           ;
  double GetShowerStartAltitude()                  ;
  double GetNFisrtTarget()                         ;
  double GetHeightFirstInteracion()                ;
  double GetStartingHeight()                       ;
  double Getpx()                                   ;
  double Getpy()                                   ;
  double Getpz()                                   ;
  double GetTheta()                                ;
  double GetPhi()                                  ;
  double GetPhiCorr()                              ;
  int GetNRndmSeq()                               ;
  int* GetSeeds()                                 ;
  int* GetRndmCalls1()                            ;
  int* GetRndmCalls2()                            ;
  double GetKinEcutHad()                           ;
  double GetKinEcutMu()                            ;
  double GetKinEcutEl()                            ;
  double GetKinEcutGa()                            ;
  int GetNFLAIN()                                 ;
  int GetNFLDIF()                                 ;
  int GetNFLPIO()                                 ;
  int GetNFLPIF()                                 ;
  int GetNFLCHE()                                 ;
  int GetNFRAGM()                                 ;
  double GetMagFieldX()                            ;
  double GetMagFieldZ()                            ;
  double GetAngleArrayXdirMagNorth()               ;
  bool GetEGS4flag()                              ;
  bool GetNKGflag()                               ;
  bool GetCherFlag()                              ;
  bool GetNuFlag()                                ;
  bool GetMUADDIFlag()                            ;
  bool GetMuMSFlag()                              ;
  bool GetCharmGenerationFlag()                   ;
  bool GetHadronOriginFromEm()                    ;
  bool GetCurvedAtmFlag()                         ;
  bool GetObsLevelCurvatureFlag()                 ;
  bool GetComputerFlag()                          ;
  double GetLowThetaRange()                        ;
  double GetHighThetaRange()                       ;
  double GetLowPhiRange()                          ;
  double GetHighPhiRange()                         ;
  double GetLowHadModel()                          ;
  double GetHighHadModel()                         ;
  double GetETransitionLowHighHadModels()          ;
  double GetEFracThinHad()                         ;
  double GetEFracThinEm()                          ;
  double GetWMaxThinHad()                          ;
  double GetWMaxThinEm()                           ;
  double GetMaxRadiusRadThin()                     ;
  bool GetSIBYLLIntFlag()                         ;
  bool GetSIBYLLXSecFlag()                        ;
  bool GetQGSJETIntFlag()                         ;
  bool GetQGSJETXSecFlag()                        ;
  bool GetDPMJETIntFlag()                         ;
  bool GetDPMJETXSecFlag()                        ;
  bool GetEPOSXSecFlag()                          ;

  double GetEGS4_MS_StepLength()                   ;
  double GetNKGRadDist()                           ;

  double GetCherBunchSize()                        ;
  double GetNCherDetX()                            ;
  double GetNCherDetY()                            ;
  double GetCherGridSpacingX()                     ;
  double GetCherGridSpacingY()                     ;
  double GetCherLengthSpacingX()                   ;
  double GetCherLengthSpacingY()                   ;
  double GetChertoOutput()                         ;
  double GetCherLowWavelength()                    ;
  double GetCherHighWavelength()                   ;

  double GetInnerAngleViewCone()                   ;
  double GetOuterAngleViewCone()                   ;

  bool GetSkimmingIncidenceFlag()                 ;
  double GetSkimmingAltitudeHorizontalShowerAxis() ;

  // CONEX
  double GetMinVerticalDepthConexToCorsika() ;
  double GetHighEnergyThHaCascadeEqConex()   ;
  double GetHighEnergyThMuCascadeEqConex()   ;
  double GetHighEnergyThEmCascadeEqConex()   ;
  double GetLowEnergyThHaCascadeEqConex()    ;
  double GetLowEnergyThMuCascadeEqConex()    ;
  double GetLowEnergyThEmCascadeEqConex()    ;
  double GetWeightLimitThinHadConex()        ;
  double GetWeightLimitThinEmConex()         ;
  double GetWeightLimitSamplingHadConex()    ;
  double GetWeightLimitSamplingMuConex()     ;
  double GetWeightLimitSamplingEmConex()     ;

  // Auger
  double GetHalfWidthStripesDetRowsAuger()  ;
  double GetDetDistanceNeighbourDetsAuger() ;

  // EVT END  
  int GetENumber() ;
  double GetWeightedNGaObsLevels() ;
  double GetWeightedNElObsLevels() ;
  double GetWeightedNHadObsLevels() ;
  double GetWeightedNMuObsLevels() ;
  double GetNWeightedParticlesWritten() ;
  double* GetNKGLatDistXLevel1() ;
  double* GetNKGLatDistYLevel1() ;
  double* GetNKGLatDistXYLevel1() ;
  double* GetNKGLatDistYXLevel1() ;
  double* GetNKGLatDistXLevel2() ;
  double* GetNKGLatDistYLevel2() ;
  double* GetNKGLatDistXYLevel2() ;
  double* GetNKGLatDistYXLevel2() ;
  double* GetElNumberper100gcm2steps() ;
  double* GetPseudoAgeper100gcm2steps() ;
  double* GetDistancesElDist() ;
  double* GetLocalPseudoAgeLevel1() ;
  double* GetLevelHeightsElectronNumbersgcm2() ;
  double* GetLevelHeightsElectronNumberscm() ;
  double* GetDistanceBinsLocalPseudoAge() ;
  double* GetLocalPseudoAgeLevel2() ;
  double* GetChargedParticlesLongDist() ;
  double GetChi2NdfFitLongDist() ;
  double GetWeightedNGaPartOutput() ;
  double GetWeightedNElPartOutput() ;
  double GetWeightedNHadPartOutput() ;
  double GetWeightedNMuPartOutput() ;
  double GetNEmparticlesFromPreShower() ;
    
 private: 
  string fROOTFile ;

  Int_t fEVTRunNumber ;
  Int_t fEVTNumber ;
  Long64_t fEVTRunDate ;
  Double_t fCORSIKAVersion ;
  Int_t fNObsLevels ;
  Double_t fiObsLevelHeight[10] ;
  Int_t fPrimPart ;
  Double_t fPrimEnergy ;
  Double_t fShowerStartAltitude ;
  Double_t fNFisrtTarget ;
  Double_t fHeightFirstInteracion ;
  Double_t fStartingHeight ;
  Double_t fpx ;
  Double_t fpy ;
  Double_t fpz ;
  Double_t fTheta ;
  Double_t fPhi ;
  Double_t fPhiCorr ;
  Int_t fRndmSeq ;
  Int_t fSeeds[10] ;
  Int_t fRndmCalls1[10] ;
  Int_t fRndmCalls2[10] ;
  Double_t fKinEcutHad ;
  Double_t fKinEcutMu ;
  Double_t fKinEcutEl ;
  Double_t fKinEcutGa ;
  Int_t fNFLAIN ;
  Int_t fNFLDIF ;
  Int_t fNFLPIO ;
  Int_t fNFLPIF ;
  Int_t fNFLCHE ;
  Int_t fNFRAGM ;
  Double_t fMagFieldX ;
  Double_t fMagFieldZ ;
  Double_t fAngleArrayXdirMagNorth ;
  Int_t fEGS4flag ;
  Int_t fNKGflag ;
  Int_t fCherFlag ;
  Int_t fNuFlag ;
  Int_t fMUADDIFlag ;
  Int_t fMuMSFlag ;
  Int_t fCharmGenerationFlag ;
  Int_t fHadronOriginFromEm ;
  Int_t fCurvedAtmFlag ;
  Int_t fObsLevelCurvatureFlag ;
  Int_t fComputerFlag ;
  Double_t fLowThetaRange ;
  Double_t fHighThetaRange ;
  Double_t fLowPhiRange ;
  Double_t fHighPhiRange ;
  Int_t fLowHadModel ;
  Int_t fHighHadModel;
  Double_t fETransitionLowHighHadModels ;
  Double_t fEFracThinHad ;
  Double_t fEFracThinEm ;
  Double_t fWMaxThinHad ;
  Double_t fWMaxThinEm ;
  Double_t fMaxRadiusRadThin ;
  Double_t fSIBYLLIntFlag ;
  Double_t fSIBYLLXSecFlag ;
  Double_t fQGSJETIntFlag ;
  Double_t fQGSJETXSecFlag ;
  Double_t fDPMJETIntFlag ;
  Double_t fDPMJETXSecFlag ;
  Double_t fEPOSXSecFlag ;

  Double_t fEGS4_MS_StepLength ;
  Double_t fNKGRadDist ;

  Double_t fCherBunchSize ;
  Double_t fNCherDetX ;
  Double_t fNCherDetY ;
  Double_t fCherGridSpacingX ;
  Double_t fCherGridSpacingY ;
  Double_t fCherLengthSpacingX ;
  Double_t fCherLengthSpacingY ;
  Int_t fChertoOutput ;
  Double_t fCherLowWavelength ;
  Double_t fCherHighWavelength ;

  Double_t fInnerAngleViewCone ;
  Double_t fOuterAngleViewCone ;

  Int_t fSkimmingIncidenceFlag ;
  Double_t fSkimmingAltitudeHorizontalShowerAxis ;

  // CONEX
  Double_t fMinVerticalDepthConexToCorsika ;
  Double_t fHighEnergyThHaCascadeEqConex ;
  Double_t fHighEnergyThMuCascadeEqConex ;
  Double_t fHighEnergyThEmCascadeEqConex ;
  Double_t fLowEnergyThHaCascadeEqConex ;
  Double_t fLowEnergyThMuCascadeEqConex ;
  Double_t fLowEnergyThEmCascadeEqConex ;
  Double_t fWeightLimitThinHadConex ;
  Double_t fWeightLimitThinEmConex ;
  Double_t fWeightLimitSamplingHadConex ;
  Double_t fWeightLimitSamplingMuConex ;
  Double_t fWeightLimitSamplingEmConex ;

  // Auger
  Double_t fHalfWidthStripesDetRowsAuger ;
  Double_t fDetDistanceNeighbourDetsAuger ;


  // EVENT END
  Int_t fENumber ;
  Double_t fWeightedNGaObsLevels ;
  Double_t fWeightedNElObsLevels ;
  Double_t fWeightedNHadObsLevels ;
  Double_t fWeightedNMuObsLevels ;
  Double_t fNWeightedParticlesWritten ;
  Double_t fNKGLatDistXLevel1[21] ;
  Double_t fNKGLatDistYLevel1[21] ;
  Double_t fNKGLatDistXYLevel1[21] ;
  Double_t fNKGLatDistYXLevel1[21] ;
  Double_t fNKGLatDistXLevel2[21] ;
  Double_t fNKGLatDistYLevel2[21] ;
  Double_t fNKGLatDistXYLevel2[21] ;
  Double_t fNKGLatDistYXLevel2[21] ;
  Double_t fElNumberper100gcm2steps[10] ;
  Double_t fPseudoAgeper100gcm2steps[10] ;
  Double_t fDistancesElDist[10] ;
  Double_t fLocalPseudoAgeLevel1[10] ;
  Double_t fLevelHeightsElectronNumbersgcm2[10] ;
  Double_t fLevelHeightsElectronNumberscm[10] ;
  Double_t fDistanceBinsLocalPseudoAge[10] ;
  Double_t fLocalPseudoAgeLevel2[10] ;
  Double_t fChargedParticlesLongDist[6] ;
  Double_t fChi2NdfFitLongDist ;
  Double_t fWeightedNGaPartOutput ;
  Double_t fWeightedNElPartOutput ;
  Double_t fWeightedNHadPartOutput ;
  Double_t fWeightedNMuPartOutput ;
  Double_t fNEmparticlesFromPreShower ; 
};

// #endif

