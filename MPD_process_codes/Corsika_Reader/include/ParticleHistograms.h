//-------------------------------------------------------------------------------
//--
//--  Telescopio de Raios Cosmicos
//--
//--  SHOWER STATISTICS PARTICLE HISTOGRAMS CLASS's DECLARATIONS
//--
//--  Pedro Silva (pedros@lip.pt)
//--  L.I.P., Laboratorio de Instrumentacao e Fisica Experimental de Particulas
//--
//-- Eva Santos (esantos@fzu.cz)
//-- FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------

#ifndef BUILDHISTOS_H
#define BUILDHISTOS_H 1

#include <iostream>
#include <fstream>
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <cstring>
#include <cstdio>
#include <sstream> 

#include "TROOT.h"                              //ROOT includes
#include "TCanvas.h"
#include "TFile.h"
#include "TTree.h"
#include "TChain.h"
#include "TList.h"

// #include "RandomGeneration.h"
// #include "ParticleDetection.h"


using namespace std;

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

#define MAXSHOWERS 100


//particle codes (Corsika v.6005)
enum ParticleID {NONE=0, GAMMA=1, Eplus=2, Eminus=3, MUplus=5, MUminus=6,
		 PI0=7, PIplus=8, PIminus=9, K0L=10, Kplus=11,
		 Kminus=12, N=13, P=14, Pbar=15, K0S=16,
		 ETA=17, LAMBDA=18, SIGMAplus=19, SIGMA0=20,
		 SIGMAminus=21, XI0=22, XIminus=23, OMEGAminus=24, 
		 Nbar=25, LABMDAbar=26, SIGMAminusbar=27, 
		 SIGMA0bar=28, SIGMAplusbar=29 ,XI0bar=30,
		 XIplusbar=31, OMEGAplusbar=32};


typedef struct
{
  int      Number ;
  long int Date ;
  double    ProgVersion ;

  int      NObsLevels ;
  double    iObsLevel[10] ;

  double    SlopeESpec ;
  double    LowErange ;
  double    HighErange ;

  double    EGS4flag ;
  double    NKGflag ;

  double    KinEcutHad ;
  double    KinEcutMu ;
  double    KinEcutEl ;
  double    KinEcutGa ;

  double    Cflags[50] ;
  double    XPINCL ;
  double    YPINCL ;
  double    ZPINCL ;
  double    THINCL ;
  double    PHINCL ;

  int      NShowers ;

  double    CKA[40] ;
  double    CETA[5] ;
  double    CSTRBA[11] ;

  double    XSCATT ;
  double    YSCATT ;

  double    HLAY[5] ;
  double    AATM[5] ;
  double    BATM[5] ;
  double    CATM[5] ;

  double    NFLAIN ;
  double    NFLDIF ;
  double    NFLPIO ;
  double    NFLCHE ;

  int      NumberE ;
  int      NEvtProcessed ;
  int      NumberEParallel ;
  int      NUsedCoresParallel ;
} RUN_t ;

typedef struct
{
  int      Number ; 
  int      PrimPart ; 
  double    PrimEnergy ;
  double    StartAltitude ;
  double    NFirstTarget ; 
  double    HeightFirstInt ;
  double    px ;
  double    py ;
  double    pz ; 
  double    Theta ;
  double    Phi ;
  double    PhiCorr ;
  int      NRndmSeq ;
  int      Seed[10] ;
  int      RndmCalls1[10] ;
  int      RndmCalls2[10] ;
  int      RunNumber ;
  long int RunDate ;
  double    ProgVersion ;
  int      NObsLevels ;
  double    iObsLevelHeight ;
  double    SlopeESpec ;
  double    LowErange ;
  double    HighErange ;
  double    KinEcutHad ;
  double    KinEcutMu ;
  double    KinEcutEl ;
  double    KinEcutGa ;
  int      NFLAIN ;
  int      NFLDIF ;
  int      NFLPIO ;
  int      NFLPIF ;
  int      NFLCHE ;
  int      NFRAGM ;
  double    MagFieldX ;
  double    MagFieldZ ;
  int      EGS4flag ;
  int      NKGflag ;
  int      LowHadModel ;
  int      HighHadModel ;
  int      CherFlag ;
  int      NuFlag ;
  int      CurvedAtmFlag ;
  int      ComputerFlag ;
  double    LowThetaRange ;
  double    HighThetaRange ;
  double    LowPhiRange ;
  double    HighPhiRange ;
  double    CherBunchSize ;
  double    NCherDetX ;
  double    NCherDetY ;
  double    CherGridSpacingX ;
  double    CherGridSpacingY ; 
  double    CherLengthSpacingX ;
  double    CherLengthSpacingY ;
  int      ChertoOutput ;
  double    AngleArrayXdirMagNorth ;
  int      MUADDIFlag ;
  double    EGS4_MS_StepLength ;
  double    CherLowWavelength ;
  double    CherHighWavelength ;
  int      NiusesChervsAuger ;
  double    CoreXScatterEvts[10] ;
  double    CoreYScatterEvts[10] ;
  double    SIBYLLIntFlag ;
  double    SIBYLLXSecFlag ;
  double    QGSJETIntFlag ;
  double    QGSJETXSecFlag ;
  double    DPMJETIntFlag ;
  double    DPMJETXSecFlag ;
  double    EPOSXSecFlag ;
  int      MuMSFlag ; 
  double    NKGRadDist ; 
  double    EFracThinHad ;
  double    EFracThinEm ;
  double    WMaxThinHad ;
  double    WMaxThinEm ;
  double    MaxRadiusRadThin ; 
  double    InnerAngleViewCone ;
  double    OuterAngleViewCone ;
  double    ETransitionLowHighHadModels ;
  int      SkimmingIncidenceFlag ;
  double    SkimmingAltitudeHorizontalShowerAxis ;
  double    StartingHeight ;
  int      CharmGenerationFlag ;
  int      HadronOriginFromEm ;
  double    MinVerticalDepthConexToCorsika ;
  double    HighEnergyThHaCascadeEqConex ;
  double    HighEnergyThMuCascadeEqConex ;
  double    HighEnergyThEmCascadeEqConex ;
  double    LowEnergyThHaCascadeEqConex ;
  double    LowEnergyThMuCascadeEqConex ;
  double    LowEnergyThEmCascadeEqConex ;
  int      ObsLevelCurvatureFlag ; 
  double    WeightLimitThinHadConex ;
  double    WeightLimitThinEmConex ;
  double    WeightLimitSamplingHadConex ;
  double    WeightLimitSamplingMuConex ;
  double    WeightLimitSamplingEmConex ; 
  double    HalfWidthStripesDetRowsAuger ;
  double    DetDistanceNeighbourDetsAuger ;
  // double    AugerHit ;
  double    EthParticlesIceCube ; 
  int      gzipCompressedIceCube ;
  int      pipebufferIceCube ;
  int      NumberE ;
  double    WeightedNGaObsLevels ;
  double    WeightedNElObsLevels ;
  double    WeightedNHadObsLevels ;
  double    WeightedNMuObsLevels ;
  double    NWeightedParticlesWritten ;
  double    NKGLatDistXLevel1[21] ;
  double    NKGLatDistYLevel1[21] ;
  double    NKGLatDistXYLevel1[21] ;
  double    NKGLatDistYXLevel1[21] ;
  double    NKGLatDistXLevel2[21] ;
  double    NKGLatDistYLevel2[21] ;
  double    NKGLatDistXYLevel2[21] ;
  double    NKGLatDistYXLevel2[21] ;
  double    ElNumberper100gcm2steps[10] ;
  double    PseudoAgeper100gcm2steps[10] ;
  double    DistancesElDist[10] ;
  double    LocalPseudoAgeLevel1[10] ;
  double    LevelHeightsElectronNumbersgcm2[10] ;
  double    LevelHeightsElectronNumberscm[10] ;
  double    DistanceBinsLocalPseudoAge[10] ;
  double    LocalPseudoAgeLevel2[10] ;
  double    ChargedParticlesLongDist[6] ;
  double    Chi2NdfFitLongDist ;
  double    WeightedNGaPartOutput ;
  double    WeightedNElPartOutput ;
  double    WeightedNHadPartOutput ;
  double    WeightedNMuPartOutput ;
  double    NEmparticlesFromPreShower ;
} EVT_t ;


typedef struct
{
  int   ID ;
  int   hadGen ;
  int   n_obs ;
  int   muFate ;
  double px ;
  double py ;
  double pz ;
  double x ;
  double y ;
  double z ;
  double x_SP ;
  double y_SP ;
  double r_SP ;
  double Delta ;
  double csi ;
  double alpha ;
  double t ;
  double t_rec ;
  double E ;
  double weight ;
} PART_t ;


typedef struct
{
  int   PartNphotonsBunch ;
  double Partx ;
  double Party ;
  double PartuDirectioncostoxaxis ;
  double PartvDirectioncostoyaxis ;
  double Partt ;
  double PartHeightProdBunch ;
} CherPART_t ;


typedef struct
{
  int   ID ;
  int   hadGen ;
  int   n_obs ; 
  double px ;
  double py ;
  double pz ;
  double x ;
  double y ;
  double z ;
  double E ;
  double weight ;
} MotherPART_t ;


typedef struct
{
  int   ID ;
  int   hadGen ;
  int   n_obs ;
  double px ;
  double py ;
  double pz ;
  double GenCtrMother ;
  double PenetrationDepth ;
  double Minusz ;
  double E ;
  double weight ;
} GrdMotherPART_t ;


typedef struct
{
  int   EvtNumber ;
  int   PartID ;
  double TotalE ;
  int   NLongBlocksEvt ;
  int   iLongBlock ;
  double FirstIntHeight ;
  double Theta ;
  double Phi ;
  double KinECutoffHad ;
  double KinECutoffMu ;
  double KinECutoffEm ;
  double EcutoffGa ;
  double VerticalDepthiStep[26] ;
  double GammaRaysiStep[26] ;
  double PositronsiStep[26] ;
  double ElectronsiStep[26] ;
  double AntiMuonsiStep[26] ;
  double MuonsiStep[26] ;
  double HadronsiStep[26] ;
  double ChargedPartiStep[26] ;
  double NucleiiStep[26] ;
  double NCherPhotonsiStep[26] ;
} LONG_t ;



class ParticleHistograms 
{
 public:
  ParticleHistograms(char [2],double ) ;           // class constructor
 ~ParticleHistograms()                 ;           // class destructor

  void Initialize()  ;
  void HasLONG(bool) ;
 
  void DefineRunTree(RUN_t)   ;
  void DefineRunETree(RUN_t)  ;

  void DefineEvtTree(EVT_t,int)  ;
  void DefineEvtETree(EVT_t,int) ;

  void DefineLongTree(LONG_t,int,int) ;

  void DefinePartTree(PART_t,int)               ;
  void DefineCherPartTree(CherPART_t,int)       ;
  void DefineMotherPartTree(MotherPART_t,int)   ;
  void DefineGrdMotherPart(GrdMotherPART_t,int) ;

  void FillRunTree(RUN_t)                 ;   
  void FillRunETree(RUN_t)                ;
  void FillEvtTree(EVT_t)                 ;   
  void FillEvtETree(EVT_t)                ;
  void FillLongTree(LONG_t,int,int)       ;
  void FillPartTree(PART_t)               ;
  void FillCherPartTree(CherPART_t)       ;
  void FillMotherPartTree(MotherPART_t)   ;
  void FillGrdMotherPart(GrdMotherPART_t) ;

  void SavePartTree() ;
  void SaveCherPartTree() ;
  void SaveMotherPartTree() ;
  void SaveGrdMotherPart() ;

  void NewRun(double [10])            ;   // start a new run
  void SetRUNParams(RUN_t)           ;
  void SetNShowers(int)              ;
  void OpenHistosFile(char [])       ;   // open root file
  void SavePARTTree(TTree*, int)          ;
  void SaveMotherPartTree(TTree*, int)    ;
  void SaveGrdMotherPartTree(TTree*, int) ;
  void SaveHistosFile()              ;   // save results
 
  void ResetRUN()           ;
  void ResetRUNE()          ;
  void ResetEVT()           ;
  void ResetEVTE()          ;
  void ResetLONG()          ;
  void ResetPART()          ;
  void ResetCherPART()      ;
  void ResetMotherPART()    ;
  void ResetGrdMotherPART() ; 
 
 private: 
 bool fHasLONG ;
 int NShowers  ;

 RUN_t  RUN ;
 EVT_t  EVT ;

 PART_t          PART ;
 CherPART_t      CherPart ;
 MotherPART_t    MotherPart ;
 GrdMotherPART_t GrdPart ;

 LONG_t LONG ;  

 TFile* RootFile;             //root file

 TTree* tRUN ; 
 TTree* tRUNE ;

 TTree* tEVT  ;
 TTree* tEVTE ;

  
 TTree* tLONG ;
 TTree* tLONGMerged ;

 TTree* tPART ;
 TTree* tCherPART ;
 TTree* tMotherPART ;
 TTree* tGrdMotherPART ;

 TList* l_LONG ;
 TList* l_PART ;
 TList* l_CherPART ;
 TList* l_MotherPART ;
 TList* l_GrdMotherPART ;
};

#endif










