//-------------------------------------------------------------------------------
//--
//--  Telescopio de Raios Cosmicos
//--
//--  SHOWER STATISTICS PARTICLE HISTOGRAMS CLASS's METHODS DEFINITIONS
//--
//--  Pedro Silva (pedros@lip.pt)
//--  L.I.P., Laboratorio de Instrumentacao e Fisica Experimental de Particulas
//--
//--          Eva Santos (esantos@fzu.cz)
//--          FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------

#include "../include/ParticleHistograms.h"

using namespace std;

//--------------------------------------------------
//-- CLASS CONSTRUCTOR
//--------------------------------------------------
ParticleHistograms::ParticleHistograms(char str[2],double f1) {  Initialize() ; }

//--------------------------------------------------
//-- CLASS DESTRUCTOR
//--------------------------------------------------
ParticleHistograms::~ParticleHistograms() 
{
  delete tRUN ;
  delete tRUNE ;
  delete tEVT ;
  delete tEVTE ;
  delete tLONG ;
  delete tLONGMerged ;
  delete tPART ;
  delete tCherPART ;
  delete tMotherPART ;
  delete tGrdMotherPART ;
  delete l_LONG ;
  delete l_PART ;
  delete l_CherPART ;
  delete l_MotherPART ;
  delete l_GrdMotherPART ;
  delete RootFile ;
}

//--------------------------------------------------
//-- INICIALIZE VARIABLES
//--------------------------------------------------
void ParticleHistograms::Initialize() { fHasLONG = 0 ; }

void ParticleHistograms::HasLONG(bool a) {  fHasLONG = a ;  }
//--------------------------------------------------
//-- RUN START PROCEDURES
//--------------------------------------------------

void ParticleHistograms::SetNShowers(int iShow){ NShowers = iShow ; }

//--------------------------------------------------
//-- OPEN A ROOT FILE
//--------------------------------------------------
void ParticleHistograms::OpenHistosFile(char fname[]) 
{
  //open a new root file
  RootFile = new TFile( fname,"RECREATE" );
}

//--------------------------------------------------
////-- DEFINE TTREES
//--------------------------------------------------
void ParticleHistograms::DefineRunTree(RUN_t RUN)
{
  tRUN = new TTree("tRUN","RUN BLOCK") ;

  tRUN->Branch("Number",&RUN.Number,"Number/I") ;
  tRUN->Branch("Date",&RUN.Date,"Date/L") ;
  tRUN->Branch("ProgVersion",&RUN.ProgVersion,"ProgVersion/D") ;
  tRUN->Branch("NObsLevels",&RUN.NObsLevels,"NObsLevels/I") ;
  tRUN->Branch("iObsLevel",RUN.iObsLevel,"iObsLevel[10]/D") ;
  tRUN->Branch("SlopeESpec",&RUN.SlopeESpec,"SlopeESpec/D") ;
  tRUN->Branch("LowErange",&RUN.LowErange,"LowErange/D") ;
  tRUN->Branch("HighErange",&RUN.HighErange,"HighErange/D") ;
  tRUN->Branch("EGS4flag",&RUN.EGS4flag,"EGS4flag/D") ;
  tRUN->Branch("NKGflag",&RUN.NKGflag,"NKGflag/D") ;
  tRUN->Branch("KinEcutHad",&RUN.KinEcutHad,"KinEcutHad/D") ;
  tRUN->Branch("KinEcutMu",&RUN.KinEcutMu,"KinEcutMu/D") ;
  tRUN->Branch("KinEcutEl",&RUN.KinEcutEl,"KinEcutEl/D") ;
  tRUN->Branch("KinEcutGa",&RUN.KinEcutGa,"KinEcutGa/D") ;
  tRUN->Branch("Cflags",&RUN.Cflags,"Cflags[50]/D") ;
  tRUN->Branch("XPINCL",&RUN.XPINCL,"XPINCL/D") ;
  tRUN->Branch("YPINCL",&RUN.YPINCL,"YPINCL/D") ;
  tRUN->Branch("ZPINCL",&RUN.ZPINCL,"ZPINCL/D") ;
  tRUN->Branch("THINCL",&RUN.THINCL,"THINCL/D") ;
  tRUN->Branch("PHINCL",&RUN.PHINCL,"PHINCL/D") ;
  tRUN->Branch("NShowers",&RUN.NShowers,"NShowers/I") ;
  tRUN->Branch("CKA",&RUN.CKA,"CKA[40]/D") ;
  tRUN->Branch("CETA",&RUN.CETA,"CETA[5]/D") ;
  tRUN->Branch("CSTRBA",&RUN.CSTRBA,"CSTRBA[11]/D") ;
  tRUN->Branch("XSCATT",&RUN.XSCATT,"XSCATT/D") ;
  tRUN->Branch("YSCATT",&RUN.YSCATT,"YSCATT/D") ;
  tRUN->Branch("HLAY",RUN.HLAY,"HLAY[5]/D") ;
  tRUN->Branch("AATM",RUN.AATM,"AATM[5]/D") ;
  tRUN->Branch("BATM",RUN.BATM,"BATM[5]/D") ;
  tRUN->Branch("CATM",RUN.CATM,"CATM[5]/D") ;
  tRUN->Branch("NFLAIN",&RUN.NFLAIN,"NFLAIN/D") ;
  tRUN->Branch("NFLDID",&RUN.NFLDIF,"NFLDIF/F") ;
  tRUN->Branch("NFLPIO",&RUN.NFLPIO,"NFLPIO/D") ;
  tRUN->Branch("NFLCHE",&RUN.NFLCHE,"NFLCHE/D") ;
  
  ResetRUN() ;
}

void ParticleHistograms::DefineRunETree(RUN_t RUN)
{
  tRUNE = new TTree("tRUNE","RUN END BLOCK") ;

  tRUNE->Branch("NumberE",&RUN.NumberE,"NumberE/I") ;
  tRUNE->Branch("NEvtProcessed",&RUN.NEvtProcessed,"NEvtProcessed/I") ;
  tRUNE->Branch("NumberEParallel",&RUN.NumberEParallel,"NumberEParallel/I") ;
  tRUNE->Branch("NUsedCoresParallel",&RUN.NUsedCoresParallel,"NUsedCoresParallel/I") ;

  ResetRUNE() ;
}

void ParticleHistograms::DefineEvtTree(EVT_t EVT,int i)
{
  tEVT = new TTree(Form("tEVT_shower%i",i+1),Form("EVT BLOCK - Shower %i",i+1) ) ;

  tEVT->Branch("Number",&EVT.Number,"Number/I") ;
  tEVT->Branch("PrimPart",&EVT.PrimPart,"PrimPart/I") ;
  tEVT->Branch("PrimEnergy",&EVT.PrimEnergy,"PrimEnergy/D") ;
  tEVT->Branch("StartAltitude",&EVT.StartAltitude,"StartAltitude/D") ;
  tEVT->Branch("NFirstTarget",&EVT.NFirstTarget,"NFirstTarget/D") ;
  tEVT->Branch("HeightFirstInt",&EVT.HeightFirstInt,"HeightFirstInt/D") ;
  tEVT->Branch("px",&EVT.px,"px/D") ;
  tEVT->Branch("py",&EVT.py,"py/D") ;
  tEVT->Branch("pz",&EVT.pz,"pz/D") ;
  tEVT->Branch("Theta",&EVT.Theta,"Theta/D") ;
  tEVT->Branch("Phi",&EVT.Phi,"Phi/D") ;
  tEVT->Branch("PhiCorr",&EVT.PhiCorr,"PhiCorr/D") ;
  tEVT->Branch("NRndmSeq",&EVT.NRndmSeq,"NRndmSeq/I") ;
  tEVT->Branch("Seed",EVT.Seed,"Seed[10]/I") ;
  tEVT->Branch("RndmCalls1",EVT.RndmCalls1,"RndmCalls1[10]/I") ;
  tEVT->Branch("RndmCalls2",EVT.RndmCalls2,"RndmCalls2[10]/I") ;
  tEVT->Branch("RunNumber",&EVT.RunNumber,"RunNumber/I") ;
  tEVT->Branch("RunDate",&EVT.RunDate,"RunDate/L") ;
  tEVT->Branch("ProgVersion",&EVT.ProgVersion,"ProgVersion/D") ;
  tEVT->Branch("NObsLevels",&EVT.NObsLevels,"NObsLevels/I") ;
  tEVT->Branch("iObsLevelHeight",&EVT.iObsLevelHeight,"iObsLevelHeight/D") ;
  tEVT->Branch("SlopeESpec",&EVT.SlopeESpec,"SlopeESpec/D") ;
  tEVT->Branch("LowErange",&EVT.LowErange,"LowErange/D") ;
  tEVT->Branch("HighErange",&EVT.HighErange,"HighErange/D") ;
  tEVT->Branch("KinEcutHad",&EVT.KinEcutHad,"KinEcutHad/D") ;
  tEVT->Branch("KinEcutMu",&EVT.KinEcutMu,"KinEcutMu/D") ;
  tEVT->Branch("KinEcutEl",&EVT.KinEcutEl,"KinEcutEl/D") ;
  tEVT->Branch("KinEcutGa",&EVT.KinEcutGa,"KinEcutGa/D") ;
  tEVT->Branch("NFLAIN",&EVT.NFLAIN,"NFLAIN/I") ;
  tEVT->Branch("NFLDIF",&EVT.NFLDIF,"NFLDIF/I") ;
  tEVT->Branch("NFLPIO",&EVT.NFLPIO,"NFLPIO/I") ;
  tEVT->Branch("NFLPIF",&EVT.NFLPIF,"NFLPIF/I") ;
  tEVT->Branch("NFLCHE",&EVT.NFLCHE,"NFLCHE/I") ;
  tEVT->Branch("NFRAGM",&EVT.NFRAGM,"NFRAGM/I") ;
  tEVT->Branch("MagFieldX",&EVT.MagFieldX,"MagFieldX/D") ;
  tEVT->Branch("MagFieldZ",&EVT.MagFieldZ,"MagFieldZ/D") ;
  tEVT->Branch("EGS4flag",&EVT.EGS4flag,"EGS4flag/I") ;
  tEVT->Branch("NKGflag",&EVT.NKGflag,"NKGflag/I") ;
  tEVT->Branch("LowHadModel",&EVT.LowHadModel,"LowHadModel/I") ;
  tEVT->Branch("HighHadModel",&EVT.HighHadModel,"HighHadModel/I") ;
  tEVT->Branch("CherFlag",&EVT.CherFlag,"CherFlag/I") ;
  tEVT->Branch("NuFlag",&EVT.NuFlag,"NuFlag/I") ;
  tEVT->Branch("CurvedAtmFlag",&EVT.CurvedAtmFlag,"CurvedAtmFlag/I") ;
  tEVT->Branch("ComputerFlag",&EVT.ComputerFlag,"ComputerFlag/I") ;
  tEVT->Branch("LowThetaRange",&EVT.LowThetaRange,"LowThetaRange/D") ;
  tEVT->Branch("HighThetaRange",&EVT.HighThetaRange,"HighThetaRange/D") ;
  tEVT->Branch("LowPhiRange",&EVT.LowPhiRange,"LowPhiRange/D") ;
  tEVT->Branch("HighPhiRange",&EVT.HighPhiRange,"HighPhiRange/D") ;
  tEVT->Branch("CherBunchSize",&EVT.CherBunchSize,"CherBunchSize/D") ;
  tEVT->Branch("NCherDetX",&EVT.NCherDetX,"NCherDetX/D") ;
  tEVT->Branch("NCherDetY",&EVT.NCherDetY,"NCherDetY/D") ;
  tEVT->Branch("CherGridSpacingX",&EVT.CherGridSpacingX,"CherGridSpacingX/D") ;
  tEVT->Branch("CherGridSpacingY",&EVT.CherGridSpacingY,"CherGridSpacingY/D") ;
  tEVT->Branch("CherLengthSpacingX",&EVT.CherLengthSpacingX,"CherLengthSpacingX/D") ;
  tEVT->Branch("CherLengthSpacingY",&EVT.CherLengthSpacingY,"CherLengthSpacingY/D") ;
  tEVT->Branch("ChertoOutput",&EVT.ChertoOutput,"ChertoOutput/I") ;
  tEVT->Branch("AngleArrayXdirMagNorth",&EVT.AngleArrayXdirMagNorth,"AngleArrayXdirMagNorth/D") ;
  tEVT->Branch("MUADDIFlag",&EVT.MUADDIFlag,"MUADDIFlag/I") ;
  tEVT->Branch("EGS4_MS_StepLength",&EVT.EGS4_MS_StepLength,"EGS4_MS_StepLength/D") ;
  tEVT->Branch("CherLowWavelength",&EVT.CherLowWavelength,"CherLowWavelength/D") ;
  tEVT->Branch("CherHighWavelength",&EVT.CherHighWavelength,"CherHighWavelength/D") ;
  tEVT->Branch("NiusesChervsAuger",&EVT.NiusesChervsAuger,"NiusesChervsAuger/I") ;
  tEVT->Branch("CoreXScatterEvts",EVT.CoreXScatterEvts,"CoreXScatterEvts[10]/D") ;
  tEVT->Branch("CoreYScatterEvts",EVT.CoreYScatterEvts,"CoreYScatterEvts[10]/D") ;
  tEVT->Branch("SIBYLLIntFlag",&EVT.SIBYLLIntFlag,"SIBYLLIntFlag/D") ;
  tEVT->Branch("SIBYLLXSecFlag",&EVT.SIBYLLXSecFlag,"SIBYLLXSecFlag/D") ;
  tEVT->Branch("QGSJETIntFlag",&EVT.QGSJETIntFlag,"QGSJETIntFlag/D") ;
  tEVT->Branch("QGSJETXSecFlag",&EVT.QGSJETXSecFlag,"QGSJETXSecFlag/D") ;
  tEVT->Branch("DPMJETIntFlag",&EVT.DPMJETIntFlag,"DPMJETIntFlag/D") ;
  tEVT->Branch("DPMJETXSecFlag",&EVT.DPMJETXSecFlag,"DPMJETXSecFlag/D") ;
  tEVT->Branch("EPOSXSecFlag",&EVT.EPOSXSecFlag,"EPOSXSecFlag/D") ;
  tEVT->Branch("MuMSFlag",&EVT.MuMSFlag,"MuMSFlag/I") ;
  tEVT->Branch("NKGRadDist",&EVT.NKGRadDist,"NKGRadDist/D") ;
  tEVT->Branch("EFracThinHad",&EVT.EFracThinHad,"EFracThinHad/D") ;
  tEVT->Branch("EFracThinEm",&EVT.EFracThinEm,"EFracThinEm/D") ;
  tEVT->Branch("WMaxThinHad",&EVT.WMaxThinHad,"WMaxThinHad/D") ;
  tEVT->Branch("WMaxThinEm",&EVT.WMaxThinEm,"WMaxThinEm/D") ;
  tEVT->Branch("MaxRadiusRadThin",&EVT.MaxRadiusRadThin,"MaxRadiusRadThin/D") ;
  tEVT->Branch("InnerAngleViewCone",&EVT.InnerAngleViewCone,"InnerAngleViewCone/D") ;
  tEVT->Branch("OuterAngleViewCone",&EVT.OuterAngleViewCone,"OuterAngleViewCone/D") ;
  tEVT->Branch("ETransitionLowHighHadModels",&EVT.ETransitionLowHighHadModels,"ETransitionLowHighHadModels/D") ;
  tEVT->Branch("SkimmingIncidenceFlag",&EVT.SkimmingIncidenceFlag,"SkimmingIncidenceFlag/I") ;
  tEVT->Branch("SkimmingAltitudeHorizontalShowerAxis",&EVT.SkimmingAltitudeHorizontalShowerAxis,"SkimmingAltitudeHorizontalShowerAxis/D") ;
  tEVT->Branch("StartingHeight",&EVT.StartingHeight,"StartingHeight/D") ;
  tEVT->Branch("CharmGenerationFlag",&EVT.CharmGenerationFlag,"CharmGenerationFlag/I") ;
  tEVT->Branch("HadronOriginFromEm",&EVT.HadronOriginFromEm,"HadronOriginFromEm/I") ;
  tEVT->Branch("MinVerticalDepthConexToCorsika",&EVT.MinVerticalDepthConexToCorsika,"MinVerticalDepthConexToCorsika/D") ;
  tEVT->Branch("HighEnergyThHaCascadeEqConex",&EVT.HighEnergyThHaCascadeEqConex,"HighEnergyThHaCascadeEqConex/D") ;
  tEVT->Branch("HighEnergyThMuCascadeEqConex",&EVT.HighEnergyThMuCascadeEqConex,"HighEnergyThMuCascadeEqConex/D") ;
  tEVT->Branch("HighEnergyThEmCascadeEqConex",&EVT.HighEnergyThEmCascadeEqConex,"HighEnergyThEmCascadeEqConex/D") ;
  tEVT->Branch("LowEnergyThHaCascadeEqConex",&EVT.LowEnergyThHaCascadeEqConex,"LowEnergyThHaCascadeEqConex/D") ;
  tEVT->Branch("LowEnergyThMuCascadeEqConex",&EVT.LowEnergyThMuCascadeEqConex,"LowEnergyThMuCascadeEqConex/D") ;
  tEVT->Branch("LowEnergyThEmCascadeEqConex",&EVT.LowEnergyThEmCascadeEqConex,"LowEnergyThEmCascadeEqConex/D") ;
  tEVT->Branch("ObsLevelCurvatureFlag",&EVT.ObsLevelCurvatureFlag,"ObsLevelCurvatureFlag/I") ;
  tEVT->Branch("WeightLimitThinHadConex",&EVT.WeightLimitThinHadConex,"WeightLimitThinHadConex/D") ;
  tEVT->Branch("WeightLimitThinEmConex",&EVT.WeightLimitThinEmConex,"WeightLimitThinEmConex/D") ;
  tEVT->Branch("WeightLimitSamplingHadConex",&EVT.WeightLimitSamplingHadConex,"WeightLimitSamplingHadConex/D") ;
  tEVT->Branch("WeightLimitSamplingMuConex",&EVT.WeightLimitSamplingMuConex,"WeightLimitSamplingMuConex/D") ;
  tEVT->Branch("WeightLimitSamplingEmConex",&EVT.WeightLimitSamplingEmConex,"WeightLimitSamplingEmConex/D") ;
  tEVT->Branch("HalfWidthStripesDetRowsAuger",&EVT.HalfWidthStripesDetRowsAuger,"HalfWidthStripesDetRowsAuger/D") ;
  tEVT->Branch("DetDistanceNeighbourDetsAuger",&EVT.DetDistanceNeighbourDetsAuger,"DetDistanceNeighbourDetsAuger/D") ;
  //tEVT->Branch("AugerHit",&EVT.AugerHit,"AugerHit/D") ;
  tEVT->Branch("EthParticlesIceCube",&EVT.EthParticlesIceCube,"EthParticlesIceCube/D") ;
  tEVT->Branch("gzipCompressedIceCube",&EVT.gzipCompressedIceCube,"gzipCompressedIceCube/I") ;
  tEVT->Branch("pipebufferIceCube",&EVT.pipebufferIceCube,"pipebufferIceCube/I") ;

  ResetEVT() ; 
}

void ParticleHistograms::DefineEvtETree(EVT_t EVT, int i)
{
  tEVTE = new TTree(Form("tEVTE_shower%i",i+1),Form("EVT END BLOCK - Shower %i",i+1) ) ;

  tEVTE->Branch("NumberE",&EVT.NumberE,"NumberE/I") ;
  tEVTE->Branch("WeightedNGaObsLevels",&EVT.WeightedNGaObsLevels,"WeightedNGaObsLevels/D") ;
  tEVTE->Branch("WeightedNElObsLevels",&EVT.WeightedNElObsLevels,"WeightedNElObsLevels/D") ;
  tEVTE->Branch("WeightedNHadObsLevels",&EVT.WeightedNHadObsLevels,"WeightedNHadObsLevels/D") ;
  tEVTE->Branch("WeightedNMuObsLevels",&EVT.WeightedNMuObsLevels,"WeightedNMuObsLevels/D") ;
  tEVTE->Branch("NWeightedParticlesWritten",&EVT.NWeightedParticlesWritten,"NWeightedParticlesWritten/D") ;
  tEVTE->Branch("NKGLatDistXLevel1",EVT.NKGLatDistXLevel1,"NKGLatDistXLevel1[21]/D") ;
  tEVTE->Branch("NKGLatDistYLevel1",EVT.NKGLatDistYLevel1,"NKGLatDistYLevel1[21]/D") ;
  tEVTE->Branch("NKGLatDistXYLevel1",EVT.NKGLatDistXYLevel1,"NKGLatDistXYLevel1[21]/D") ;
  tEVTE->Branch("NKGLatDistYXLevel1",EVT.NKGLatDistYXLevel1,"NKGLatDistYXLevel1[21]/D") ;
  tEVTE->Branch("NKGLatDistXLevel2",EVT.NKGLatDistXLevel2,"NKGLatDistXLevel2[21]/D") ;
  tEVTE->Branch("NKGLatDistYLevel2",EVT.NKGLatDistYLevel2,"NKGLatDistYLevel2[21]/D") ;
  tEVTE->Branch("NKGLatDistXYLevel2",EVT.NKGLatDistXYLevel2,"NKGLatDistXYLevel2[21]/D") ;
  tEVTE->Branch("NKGLatDistYXLevel2",EVT.NKGLatDistYXLevel2,"NKGLatDistYXLevel2[21]/D") ;
  tEVTE->Branch("ElNumberper100gcm2steps",EVT.ElNumberper100gcm2steps,"ElNumberper100gcm2steps[10]/D") ;
  tEVTE->Branch("PseudoAgeper100gcm2steps",EVT.PseudoAgeper100gcm2steps,"PseudoAgeper100gcm2steps[10]/D") ;
  tEVTE->Branch("DistancesElDist",EVT.DistancesElDist,"DistancesElDist[10]/D") ;
  tEVTE->Branch("LocalPseudoAgeLevel1",EVT.LocalPseudoAgeLevel1,"LocalPseudoAgeLevel1[10]/D") ;
  tEVTE->Branch("LevelHeightsElectronNumbersgcm2",EVT.LevelHeightsElectronNumbersgcm2,"LevelHeightsElectronNumbersgcm2[10]/D") ;
  tEVTE->Branch("LevelHeightsElectronNumberscm",EVT.LevelHeightsElectronNumberscm,"LevelHeightsElectronNumberscm[10]/D") ;
  tEVTE->Branch("DistanceBinsLocalPseudoAge",EVT.DistanceBinsLocalPseudoAge,"DistanceBinsLocalPseudoAge[10]/D") ;
  tEVTE->Branch("LocalPseudoAgeLevel2",EVT.LocalPseudoAgeLevel2,"LocalPseudoAgeLevel2[10]/D") ;
  tEVTE->Branch("ChargedParticlesLongDist",EVT.ChargedParticlesLongDist,"ChargedParticlesLongDist[6]/D") ;
  tEVTE->Branch("Chi2NdfFitLongDist",&EVT.Chi2NdfFitLongDist,"Chi2NdfFitLongDist/D") ;
  tEVTE->Branch("WeightedNGaPartOutput",&EVT.WeightedNGaPartOutput,"WeightedNGaPartOutput/D") ;
  tEVTE->Branch("WeightedNElPartOutput",&EVT.WeightedNElPartOutput,"WeightedNElPartOutput/D") ;
  tEVTE->Branch("WeightedNHadPartOutput",&EVT.WeightedNHadPartOutput,"WeightedNHadPartOutput/D") ;
  tEVTE->Branch("WeightedNMuPartOutput",&EVT.WeightedNMuPartOutput,"WeightedNMuPartOutput/D") ;
  tEVTE->Branch("NEmparticlesFromPreShower",&EVT.NEmparticlesFromPreShower,"NEmparticlesFromPreShower/D") ;

  ResetEVTE() ;
}

void ParticleHistograms::DefineLongTree(LONG_t LONG, int i,int iblock) 
{
  tLONG = new TTree(Form("tLONG_shower%i_block%03i",i+1,iblock),Form("LONG BLOCK - shower %i block %i",i+1,iblock) ) ;

  tLONG->Branch("EvtNumber",&LONG.EvtNumber,"EvtNumber/I") ;
  tLONG->Branch("PartID",&LONG.PartID,"PartID/I") ;
  tLONG->Branch("TotalE",&LONG.TotalE,"TotalE/D") ;
  tLONG->Branch("NLongBlocksEvt",&LONG.NLongBlocksEvt,"NLongBlocksEvt/I") ;
  tLONG->Branch("iLongBlock",&LONG.iLongBlock,"iLongBlock/I") ;
  tLONG->Branch("FirstIntHeight",&LONG.FirstIntHeight,"FirstIntHeight/D") ;
  tLONG->Branch("Theta",&LONG.Theta,"Theta/D") ;
  tLONG->Branch("Phi",&LONG.Phi,"Phi/D") ;
  tLONG->Branch("KinECutoffHad",&LONG.KinECutoffHad,"KinECutoffHad/D") ;
  tLONG->Branch("KinECutoffMu",&LONG.KinECutoffMu,"KinECutoffMu/D") ;
  tLONG->Branch("KinECutoffEm",&LONG.KinECutoffEm,"KinECutoffEm/D") ;
  tLONG->Branch("EcutoffGa",&LONG.EcutoffGa,"EcutoffGa/D") ;
  tLONG->Branch("VerticalDepthiStep",LONG.VerticalDepthiStep,"VerticalDepthiStep[26]/D") ;
  tLONG->Branch("GammaRaysiStep",LONG.GammaRaysiStep,"GammaRaysiStep[26]/D") ;
  tLONG->Branch("PositronsiStep",LONG.PositronsiStep,"PositronsiStep[26]/D") ;
  tLONG->Branch("ElectronsiStep",LONG.ElectronsiStep,"ElectronsiStep[26]/D") ;
  tLONG->Branch("AntiMuonsiStep",LONG.AntiMuonsiStep,"AntiMuonsiStep[26]/D") ;
  tLONG->Branch("MuonsiStep",LONG.MuonsiStep,"MuonsiStep[26]/D") ;
  tLONG->Branch("HadronsiStep",LONG.HadronsiStep,"HadronsiStep[26]/D") ;
  tLONG->Branch("ChargedPartiStep",LONG.ChargedPartiStep,"ChargedPartiStep[26]/D") ;
  tLONG->Branch("NucleiiStep",LONG.NucleiiStep,"NucleiiStep[26]/D") ;
  tLONG->Branch("NCherPhotonsiStep",LONG.NCherPhotonsiStep,"NCherPhotonsiStep[26]/D") ;

  ResetLONG() ;
}

void ParticleHistograms::DefinePartTree(PART_t PART, int iShower)
{
  tPART = new TTree(Form("tPART_shower%i",iShower+1),Form("PART BLOCK - shower %i",iShower+1) ) ;

  tPART->Branch("ID",&PART.ID,"ID/I") ;
  tPART->Branch("hadGen",&PART.hadGen,"hadGen/I") ;
  tPART->Branch("n_obs",&PART.n_obs,"n_obs/I") ;
  tPART->Branch("muFate",&PART.muFate,"muFate/I") ;
  tPART->Branch("px",&PART.px,"px/D") ;
  tPART->Branch("py",&PART.py,"py/D") ;
  tPART->Branch("pz",&PART.pz,"pz/D") ;
  tPART->Branch("x",&PART.x,"x/D") ;
  tPART->Branch("y",&PART.y,"y/D") ;
  tPART->Branch("z",&PART.z,"z/D") ;
  tPART->Branch("t",&PART.t,"t/D") ;
  tPART->Branch("x_SP",&PART.x_SP,"x_SP/D") ;
  tPART->Branch("y_SP",&PART.y_SP,"y_SP/D") ;
  tPART->Branch("r_SP",&PART.r_SP,"r_SP/D") ;
  tPART->Branch("Delta",&PART.Delta,"Delta/D") ;
  tPART->Branch("csi",&PART.csi,"csi/D") ;
  tPART->Branch("alpha",&PART.alpha,"alpha/D") ;
  tPART->Branch("t_rec",&PART.t_rec,"t_rec/D") ;
  tPART->Branch("E",&PART.E,"E/D") ;
  tPART->Branch("w",&PART.weight,"w/D") ;

  ResetPART() ;
}

void ParticleHistograms::DefineCherPartTree(CherPART_t CherPart, int iShower)
{
  tCherPART = new TTree(Form("tCherPART_shower%i",iShower+1),Form("CHERENKOV PHOTONS BLOCK - Shower %i",iShower+1) ) ;

  tCherPART->Branch("PartNphotonsBunch",&CherPart.PartNphotonsBunch,"PartNphotonsBunch/I") ;
  tCherPART->Branch("Partx",&CherPart.Partx,"Partx/D") ;
  tCherPART->Branch("Party",&CherPart.Party,"Party/D") ;
  tCherPART->Branch("PartuDirectioncostoxaxis",&CherPart.PartuDirectioncostoxaxis,"PartuDirectioncostoxaxis/D") ;
  tCherPART->Branch("PartvDirectioncostoyaxis",&CherPart.PartvDirectioncostoyaxis,"PartvDirectioncostoyaxis/D") ;
  tCherPART->Branch("Partt",&CherPart.Partt,"Partt/D") ;
  tCherPART->Branch("PartHeightProdBunch",&CherPart.PartHeightProdBunch,"PartHeightProdBunch/D") ;

  ResetCherPART() ;
}

void ParticleHistograms::DefineMotherPartTree(MotherPART_t MotherPart, int iShower)
{
  tMotherPART = new TTree(Form("tMotherPART_shower%i",iShower+1),Form("MOTHER PARTICLES - Shower %i",iShower+1) ) ;

  tMotherPART->Branch("ID",&MotherPart.ID,"ID/I") ;
  tMotherPART->Branch("hadGen",&MotherPart.hadGen,"hadGen/I") ;  
  tMotherPART->Branch("n_obs",&MotherPart.n_obs,"n_obs/I") ;  
  tMotherPART->Branch("px",&MotherPart.px,"px/D") ;  
  tMotherPART->Branch("py",&MotherPart.py,"py/D") ;  
  tMotherPART->Branch("pz",&MotherPart.pz,"pz/D") ;  
  tMotherPART->Branch("x",&MotherPart.x,"x/D") ;  
  tMotherPART->Branch("y",&MotherPart.y,"y/D") ;  
  tMotherPART->Branch("z",&MotherPart.z,"z/D") ; 
  tMotherPART->Branch("E",&MotherPart.E,"E/D") ; 
  tMotherPART->Branch("w",&MotherPart.weight,"w/D") ;

  ResetMotherPART() ;
}

void ParticleHistograms::DefineGrdMotherPart(GrdMotherPART_t GrdPart, int iShower)
{
  tGrdMotherPART = new TTree(Form("tGrdMotherPART_shower%i",iShower+1),Form("GRANDMOTHER PARTICLES - Shower %i",iShower+1) ) ;

  tGrdMotherPART->Branch("ID",&GrdPart.ID,"ID/I") ;
  tGrdMotherPART->Branch("hadGen",&GrdPart.hadGen,"hadGen/I") ;
  tGrdMotherPART->Branch("n_obs",&GrdPart.n_obs,"n_obs/I") ;
  tGrdMotherPART->Branch("px",&GrdPart.px,"px/D") ;
  tGrdMotherPART->Branch("py",&GrdPart.py,"py/D") ;
  tGrdMotherPART->Branch("pz",&GrdPart.pz,"pz/D") ;
  tGrdMotherPART->Branch("GenCtrMother",&GrdPart.GenCtrMother,"GenCtrMother/D") ;
  tGrdMotherPART->Branch("PenetrationDepth",&GrdPart.PenetrationDepth,"PenetrationDepth/D") ;
  tGrdMotherPART->Branch("Minusz",&GrdPart.Minusz,"Minusz/D") ;
  tGrdMotherPART->Branch("E",&GrdPart.E,"E/D") ;
  tGrdMotherPART->Branch("w",&GrdPart.weight,"w/D") ;

  ResetGrdMotherPART() ;
}

//--------------------------------------------------
////-- FILL TTREES
//--------------------------------------------------

void ParticleHistograms::FillRunTree(RUN_t RUN)
{  
  tRUN->Fill() ; 
  RootFile->cd() ;
  tRUN->Write() ; 
}

void ParticleHistograms::FillRunETree(RUN_t RUN)
{ 
  tRUNE->Fill() ; 
  RootFile->cd() ;  
  tRUNE->Write() ;
}

void ParticleHistograms::FillEvtTree(EVT_t EVT)
{
  tEVT->Fill() ;
  RootFile->cd() ; 
  tEVT->Write() ; 
}

void ParticleHistograms::FillEvtETree(EVT_t EVT)
{ 
  tEVTE->Fill() ; 
  RootFile->cd() ;
  tEVTE->Write() ; 
}

void ParticleHistograms::FillLongTree(LONG_t LONG,int iShower,int NBlocks)
{ 
  tLONG->Fill() ;

  string str1 = "_block001" ;
  string TreeName = tLONG->GetName() ;

  if(TreeName.find(str1) != std::string::npos)
   l_LONG = new TList() ;   

  l_LONG->Add(tLONG) ;

  if(l_LONG->GetEntries() == NBlocks)
   {
     tLONGMerged = TTree::MergeTrees(l_LONG) ; 
     tLONGMerged->SetName( Form("tLONG_shower%i",iShower) ) ;

     RootFile->cd() ;
     tLONGMerged->Write() ;
   }
}
  
void ParticleHistograms::FillPartTree(PART_t PART){  tPART->Fill() ; }

void ParticleHistograms::FillCherPartTree(CherPART_t CherPart){ tCherPART->Fill() ; }

void ParticleHistograms::FillMotherPartTree(MotherPART_t MotherPart){  tMotherPART->Fill() ; }

void ParticleHistograms::FillGrdMotherPart(GrdMotherPART_t GrdPart){  tGrdMotherPART->Fill() ; }


void ParticleHistograms::SavePartTree()
{
  RootFile->cd() ;
  tPART->Write() ;
  cout << "TTree " << tPART->GetName() << " written!" << endl ;
}  

void ParticleHistograms::SaveCherPartTree()
{
  RootFile->cd() ;
  tCherPART->Write() ;
  cout << "TTree " << tCherPART->GetName() << " written!" << endl ;
}

void ParticleHistograms::SaveMotherPartTree()
{ 
  RootFile->cd() ;
  tMotherPART->Write() ;
  cout << "TTree " << tMotherPART->GetName() << " written!" << endl ;
}

void ParticleHistograms::SaveGrdMotherPart()
{
  RootFile->cd() ;
  tGrdMotherPART->Write() ;
  cout << "TTree " << tGrdMotherPART->GetName() << " written!" << endl ;
}

//--------------------------------------------------
//-- SAVE HISTOGRAMS TO A ROOT FILE
//--------------------------------------------------
void ParticleHistograms::SaveHistosFile() 
{
  RootFile->Close();
}

void ParticleHistograms::ResetRUN()
{
  RUN.Number = 0 ;
  RUN.Date   = 0 ;
  RUN.ProgVersion = 0.0 ;
  RUN.NObsLevels  = 0 ;
  
  for(int i = 0; i < 10; i++)
   RUN.iObsLevel[i] = 0.0 ;
  
  RUN.SlopeESpec = 0.0 ; 
  RUN.LowErange  = 0.0 ;
  RUN.HighErange = 0.0 ;
  RUN.EGS4flag   = 0.0 ;
  RUN.NKGflag    = 0.0 ;
  RUN.KinEcutHad = 0.0 ;
  RUN.KinEcutMu  = 0.0 ;
  RUN.KinEcutEl  = 0.0 ;
  RUN.KinEcutGa  = 0.0 ;
  
  for(int i = 0; i < 50; i++)
   RUN.Cflags[i] = 0.0 ;
  
  RUN.XPINCL = 0.0 ;
  RUN.YPINCL = 0.0 ;
  RUN.ZPINCL = 0.0 ;
  RUN.THINCL = 0.0 ;
  RUN.PHINCL = 0.0 ;
  RUN.NShowers = 0 ;
  
  for(int i = 0; i < 40; i++)
   RUN.CKA[i] = 0.0 ;
  
  for(int i = 0; i < 5; i++)
   RUN.CETA[i] = 0.0 ;
  
  for(int i = 0; i < 11; i++)
   RUN.CSTRBA[i] = 0.0 ;
  
  RUN.XSCATT = 0.0 ;
  RUN.YSCATT = 0.0 ;
  
  for(int i = 0; i < 5; i++)
   {
     RUN.HLAY[i] = 0.0 ;
     RUN.AATM[i] = 0.0 ;
     RUN.BATM[i] = 0.0 ;
     RUN.CATM[i] = 0.0 ;
   }
  
  RUN.NFLAIN = 0.0 ;
  RUN.NFLDIF = 0.0 ;
  RUN.NFLPIO = 0.0 ;
  RUN.NFLCHE = 0.0 ;
}

void ParticleHistograms::ResetRUNE()
{
  RUN.NumberE            = 0 ;
  RUN.NEvtProcessed      = 0 ;
  RUN.NumberEParallel    = 0 ;
  RUN.NUsedCoresParallel = 0 ;
}

void ParticleHistograms::ResetEVT()
{
  EVT.Number         = 0 ;
  EVT.PrimPart       = 0 ;
  EVT.PrimEnergy     = 0.0 ;
  EVT.StartAltitude  = 0.0 ;
  EVT.NFirstTarget   = 0.0 ;
  EVT.HeightFirstInt = 0.0 ;
  EVT.px             = 0.0 ;
  EVT.py             = 0.0 ;
  EVT.pz             = 0.0 ;
  EVT.Theta          = 0.0 ;
  EVT.Phi            = 0.0 ;
  EVT.PhiCorr        = 0.0 ;
  EVT.NRndmSeq       = 0 ;

  for(int i = 0; i < 10; i++)
   {
     EVT.Seed[i]       = 0 ;
     EVT.RndmCalls1[i] = 0 ;
     EVT.RndmCalls2[i] = 0 ;
   }
  
  EVT.RunNumber              = 0 ;
  EVT.RunDate                = 0 ;
  EVT.ProgVersion            = 0.0 ;
  EVT.NObsLevels             = 0 ;
  EVT.iObsLevelHeight        = 0.0 ;
  EVT.SlopeESpec             = 0.0 ;
  EVT.LowErange              = 0.0 ;
  EVT.HighErange             = 0.0 ;
  EVT.KinEcutHad             = 0.0 ;
  EVT.KinEcutMu              = 0.0 ;
  EVT.KinEcutEl              = 0.0 ;
  EVT.KinEcutGa              = 0.0 ;
  EVT.NFLAIN                 = 0 ;
  EVT.NFLDIF                 = 0 ;
  EVT.NFLPIO                 = 0 ;
  EVT.NFLPIF                 = 0 ;
  EVT.NFLCHE                 = 0 ;
  EVT.NFRAGM                 = 0 ;
  EVT.MagFieldX              = 0.0 ;
  EVT.MagFieldZ              = 0.0 ;
  EVT.EGS4flag               = 0 ;
  EVT.NKGflag                = 0 ;
  EVT.LowHadModel            = 0 ;
  EVT.HighHadModel           = 0 ;
  EVT.CherFlag               = 0 ;
  EVT.NuFlag                 = 0 ;
  EVT.CurvedAtmFlag          = 0 ;
  EVT.ComputerFlag           = 0 ;
  EVT.LowThetaRange          = 0.0 ;
  EVT.HighThetaRange         = 0.0 ;
  EVT.LowPhiRange            = 0.0 ;
  EVT.HighPhiRange           = 0.0 ;
  EVT.CherBunchSize          = 0.0 ;
  EVT.NCherDetX              = 0.0 ;
  EVT.NCherDetY              = 0.0 ;
  EVT.CherGridSpacingX       = 0.0 ;
  EVT.CherGridSpacingY       = 0.0  ;
  EVT.CherLengthSpacingX     = 0.0  ;
  EVT.CherLengthSpacingY     = 0.0  ;
  EVT.ChertoOutput           = 0 ;
  EVT.AngleArrayXdirMagNorth = 0.0 ;
  EVT.MUADDIFlag             = 0 ;
  EVT.EGS4_MS_StepLength     = 0.0 ;
  EVT.CherLowWavelength      = 0.0 ;
  EVT.CherHighWavelength     = 0.0 ;
  EVT.NiusesChervsAuger      = 0 ;

  for(int i = 0; i < 10; i++)
   {
     EVT.CoreXScatterEvts[i] = 0.0 ;
     EVT.CoreYScatterEvts[i] = 0.0 ; 
   }
  
  EVT.SIBYLLIntFlag                        = 0.0 ;
  EVT.SIBYLLXSecFlag                       = 0.0 ;
  EVT.QGSJETIntFlag                        = 0.0 ;
  EVT.QGSJETXSecFlag                       = 0.0 ;
  EVT.DPMJETIntFlag                        = 0.0 ;
  EVT.DPMJETXSecFlag                       = 0.0 ;
  EVT.EPOSXSecFlag                         = 0.0 ;
  EVT.MuMSFlag                             = 0 ;
  EVT.NKGRadDist                           = 0.0 ;
  EVT.EFracThinHad                         = 0.0 ;
  EVT.EFracThinEm                          = 0.0 ;
  EVT.WMaxThinHad                          = 0.0 ;
  EVT.WMaxThinEm                           = 0.0 ;
  EVT.MaxRadiusRadThin                     = 0.0 ;
  EVT.InnerAngleViewCone                   = 0.0 ;
  EVT.OuterAngleViewCone                   = 0.0 ;
  EVT.ETransitionLowHighHadModels          = 0.0 ;
  EVT.SkimmingIncidenceFlag                = 0 ;
  EVT.SkimmingAltitudeHorizontalShowerAxis = 0.0 ;
  EVT.StartingHeight                       = 0.0 ;
  EVT.CharmGenerationFlag                  = 0 ;
  EVT.HadronOriginFromEm                   = 0 ;
  EVT.MinVerticalDepthConexToCorsika       = 0.0 ;
  EVT.HighEnergyThHaCascadeEqConex         = 0.0 ;
  EVT.HighEnergyThMuCascadeEqConex         = 0.0 ;
  EVT.HighEnergyThEmCascadeEqConex         = 0.0 ;
  EVT.LowEnergyThHaCascadeEqConex          = 0.0 ;
  EVT.LowEnergyThMuCascadeEqConex          = 0.0 ;
  EVT.LowEnergyThEmCascadeEqConex          = 0.0 ;
  EVT.ObsLevelCurvatureFlag                = 0 ;
  EVT.WeightLimitThinHadConex              = 0.0 ;
  EVT.WeightLimitThinEmConex               = 0.0 ;
  EVT.WeightLimitSamplingHadConex          = 0.0 ;
  EVT.WeightLimitSamplingMuConex           = 0.0 ;
  EVT.WeightLimitSamplingEmConex           = 0.0 ;
  EVT.HalfWidthStripesDetRowsAuger         = 0.0 ;
  EVT.DetDistanceNeighbourDetsAuger        = 0.0 ;
  EVT.EthParticlesIceCube                  = 0.0 ;
  EVT.gzipCompressedIceCube                = 0 ;
  EVT.pipebufferIceCube                    = 0 ;
}

void ParticleHistograms::ResetEVTE()
{
  EVT.NumberE                   = 0 ;
  EVT.WeightedNGaObsLevels      = 0.0 ;
  EVT.WeightedNElObsLevels      = 0.0 ;
  EVT.WeightedNHadObsLevels     = 0.0 ;
  EVT.WeightedNMuObsLevels      = 0.0 ;
  EVT.NWeightedParticlesWritten = 0.0 ;
  
  for(int i = 0; i < 21; i++)
  {
    EVT.NKGLatDistXLevel1[i]  = 0.0 ;
    EVT.NKGLatDistYLevel1[i]  = 0.0 ;
    EVT.NKGLatDistXYLevel1[i] = 0.0 ;
    EVT.NKGLatDistYXLevel1[i] = 0.0 ;
    EVT.NKGLatDistXLevel2[i]  = 0.0 ;
    EVT.NKGLatDistYLevel2[i]  = 0.0 ;
    EVT.NKGLatDistXYLevel2[i] = 0.0 ;
    EVT.NKGLatDistYXLevel2[i] = 0.0 ;
  }
  
  for(int i = 0; i < 10; i++)
  {
    EVT.ElNumberper100gcm2steps[i]         = 0.0 ;
    EVT.PseudoAgeper100gcm2steps[i]        = 0.0 ;
    EVT.DistancesElDist[i]                 = 0.0 ;
    EVT.LocalPseudoAgeLevel1[i]            = 0.0 ;
    EVT.LevelHeightsElectronNumbersgcm2[i] = 0.0 ;
    EVT.LevelHeightsElectronNumberscm[i]   = 0.0 ;
    EVT.DistanceBinsLocalPseudoAge[i]      = 0.0 ;
    EVT.LocalPseudoAgeLevel2[i]            = 0.0 ; 
  }
  
  for(int i = 0; i < 6; i++)
   EVT.ChargedParticlesLongDist[i] = 0.0 ;
  
  
  EVT.Chi2NdfFitLongDist        = 0.0 ;
  EVT.WeightedNGaPartOutput     = 0.0 ;
  EVT.WeightedNElPartOutput     = 0.0 ;
  EVT.WeightedNHadPartOutput    = 0.0 ;
  EVT.WeightedNMuPartOutput     = 0.0 ;
  EVT.NEmparticlesFromPreShower = 0.0 ;
}

void ParticleHistograms::ResetLONG()
{
  LONG.EvtNumber      = 0 ;
  LONG.PartID         = 0 ;
  LONG.TotalE         = 0.0 ;
  LONG.NLongBlocksEvt = 0 ;
  LONG.iLongBlock     = 0 ;
  LONG.FirstIntHeight = 0.0 ;
  LONG.Theta          = 0.0 ;
  LONG.Phi            = 0.0 ;
  LONG.KinECutoffHad  = 0.0 ;
  LONG.KinECutoffMu   = 0.0 ;
  LONG.KinECutoffEm   = 0.0 ;
  LONG.EcutoffGa      = 0.0 ;

  for(int i = 0; i < 26; i++)
   {
     LONG.VerticalDepthiStep[i] = 0.0 ;
     LONG.GammaRaysiStep[i] = 0.0 ;
     LONG.PositronsiStep[i] = 0.0 ;
     LONG.ElectronsiStep[i] = 0.0 ;
     LONG.AntiMuonsiStep[i] = 0.0 ;
     LONG.MuonsiStep[i] = 0.0 ;
     LONG.HadronsiStep[i] = 0.0 ;
     LONG.ChargedPartiStep[i] = 0.0 ;
     LONG.NucleiiStep[i] = 0.0 ;
     LONG.NCherPhotonsiStep[i] = 0.0 ;
   }
}

void ParticleHistograms::ResetPART()
{
  PART.ID     = 0 ;
  PART.hadGen = 0 ;
  PART.n_obs  = 0 ;
  PART.muFate = 0 ;
  PART.px     = 0.0 ;
  PART.py     = 0.0 ;
  PART.pz     = 0.0 ;
  PART.x      = 0.0 ;
  PART.y      = 0.0 ;
  PART.z      = 0.0 ;
  PART.t      = 0.0 ;
  PART.x_SP   = 0.0 ;
  PART.y_SP   = 0.0 ;
  PART.r_SP   = 0.0 ;
  PART.Delta  = 0.0 ;
  PART.csi    = 0.0 ;
  PART.alpha  = 0.0 ;
  PART.t_rec  = 0.0 ;
  PART.E      = 0.0 ;
  PART.weight = 0.0 ;
}

void ParticleHistograms::ResetCherPART()
{
  CherPart.PartNphotonsBunch        = 0.0 ;
  CherPart.Partx                    = 0.0 ;
  CherPart.Party                    = 0.0 ;
  CherPart.PartuDirectioncostoxaxis = 0.0 ;
  CherPart.PartvDirectioncostoyaxis = 0.0 ;
  CherPart.Partt                    = 0.0 ;
  CherPart.PartHeightProdBunch      = 0.0 ; 
}

void ParticleHistograms::ResetMotherPART()
{
   MotherPart.ID     = 0 ;
   MotherPart.hadGen = 0 ;
   MotherPart.n_obs  = 0 ;
   MotherPart.px     = 0.0 ;
   MotherPart.py     = 0.0 ;
   MotherPart.pz     = 0.0 ;
   MotherPart.x      = 0.0 ;
   MotherPart.y      = 0.0 ;
   MotherPart.z      = 0.0 ;
   MotherPart.E      = 0.0 ;
   MotherPart.weight = 0.0 ;
}

void ParticleHistograms::ResetGrdMotherPART()
{
  GrdPart.ID               = 0 ;
  GrdPart.hadGen           = 0 ;
  GrdPart.n_obs            = 0 ;
  GrdPart.px               = 0.0 ;
  GrdPart.py               = 0.0 ;
  GrdPart.pz               = 0.0 ;
  GrdPart.GenCtrMother     = 0.0 ;
  GrdPart.PenetrationDepth = 0.0 ;
  GrdPart.Minusz           = 0.0 ;
  GrdPart.E                = 0.0 ;
  GrdPart.weight           = 0.0 ;
}
