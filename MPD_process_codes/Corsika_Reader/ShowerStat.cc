#include <stdio.h>
#include <iostream>
#include <fstream>
#include <string>
#include <cstring>
#include <cstdio>
#include <vector>
#include <math.h>
#include <sstream>
#include <iomanip>

// For the ls command
#include <sys/types.h>
#include <dirent.h>
#include <errno.h>

// std::sort
#include <algorithm>   

// create a directory
#include<sys/stat.h>

#include "src/ReadDAT.cc"
#include "src/ParticleHistograms.cc"


#include "TH1F.h"
#include "TF1.h"
#include "TVectorF.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TFile.h"
#include "TProfile2D.h"

using namespace std ;

#define PI                  3.141592654
#define RadDeg              180.0/PI
#define DegRad              PI/180.0
#define Earth_Radius        637131500            // In cm
#define Light_Speed         0.299792458          // In m / ns
#define Light_Speed_SI      2.99792458E8         // In m / s
#define Light_Speed_cm_ns   29.9792458           // In cm / ns
#define AMIGA_SOIL          2.4                  // In g cm-3
#define Mu_a                0.0018               // In GeV cm2 g-1
#define DepthAMIGA_1_3      130.0                // In cm
#define DepthAMIGA_2_3      230.0                // In cm
#define Coulomb             1.6E-19
#define GeV_c_to_SI         5.36E-19
#define micro               1.0E-6
// ********************************************** //

string TOP_DIR = "/data/user/akravka/MPD/CORSIKA/Data" ;

// general option - fill TOP_DIR environment variable in BASH using
// export TOP_DIR="path_to_your_dir"
// ********************************************** //

int ReadSubBlocksFile(char []);
void ReadRUNH(float *);
void ReadEVTH(float *);
void ReadPART(float *);
void ReadLONG(float *);
void ReadEVTE(float *);
void ReadNOVA(float *);
void ReadNPID(float *);
void ReadNHSI(float *);
void ReadNSLD(float *);
void ReadNPRD(float *);
void ReadRUNE(float *);
void ReadNHMD(float *);
float Energy_Calc(int, float, float, float);
float angle_two_vectors(float, float, float, float, float, float) ;

void MakePARTTTree() ;
void MakeCherTTree() ;
void MakeMotherTTree() ;
void MakeGrdMotherTTree() ;
void CleanVectors() ;

int getdir(string,vector<string> &,string ,string) ;


ParticleHistograms *g;
RUN_t RUN ;
EVT_t EVT ;
PART_t PART ;
CherPART_t CherPart ;
MotherPART_t MotherPart ;
GrdMotherPART_t GrdPart ;
LONG_t LONG ;

bool THIN = false;

float obslevels[10];

double PrimPart = 0.0 ;
double PrimlogE = 0.0 ;
double HadModel = 0.0 ;

double first_interaction  = 0.0 ; // In centimeters above sea level
double ground_level       = 0.0 ; // In centimeters above sea level
double zenith_angle       = 0.0 ; // In radians
double azimuth_angle      = 0.0 ; // In radians
double geomag_field_x     = 0.0 ; // Geomagnetic field - x component in muT
double geomag_field_z     = 0.0 ; // Geomagnetic field - z component in muT

double t_Fastest_particle = 0.0 ;

double px_0 = 0.0 ; // Momentum x-component primary particle
double py_0 = 0.0 ; // Momentum y-component primary particle
double pz_0 = 0.0 ; // Momentum z-component primary particle

float ShowerNb = 0.0 ;

ofstream f_LONG ;
ofstream f_PART ;
ofstream f_MotherP ;
ofstream f_GMotherP ;

static bool HasCherPhotons ;
static bool HasMotherPART ;
static bool HasGMotherPART ;

int nPART      = 0 ;
int nCher      = 0 ;
int nMother    = 0 ;
int nGrdMother = 0 ;

vector<double> v_Cher_ph;
vector<double> v_Cher_x;
vector<double> v_Cher_y;
vector<double> v_Cher_u;
vector<double> v_Cher_v;
vector<double> v_Cher_t;
vector<double> v_Cher_h;
vector<double> v_Cher_w;

vector<double> v_PART_id ;
vector<double> v_PART_hadGen ;
vector<double> v_PART_n_obs ;
vector<double> v_PART_muFate ;
vector<double> v_PART_px ;
vector<double> v_PART_py ;
vector<double> v_PART_pz ;
vector<double> v_PART_x ;
vector<double> v_PART_y ;
vector<double> v_PART_z ;
vector<double> v_PART_t ;
vector<double> v_PART_x_pp ;
vector<double> v_PART_y_pp ;
vector<double> v_PART_r_pp ;
vector<double> v_PART_Delta ;
vector<double> v_PART_csi ;
vector<double> v_PART_alpha ;
vector<double> v_PART_t_rec ;
vector<double> v_PART_E ;
vector<double> v_PART_w ;

vector<double> v_Mother_id ;
vector<double> v_Mother_hadGen ;
vector<double> v_Mother_n_obs;
vector<double> v_Mother_px ;
vector<double> v_Mother_py ;
vector<double> v_Mother_pz ;
vector<double> v_Mother_x ;
vector<double> v_Mother_y ;
vector<double> v_Mother_z ;
vector<double> v_Mother_E ;
vector<double> v_Mother_w ;

vector<double> v_GrdMother_id ;
vector<double> v_GrdMother_hadGen ;
vector<double> v_GrdMother_n_obs ;
vector<double> v_GrdMother_px ;
vector<double> v_GrdMother_py ;
vector<double> v_GrdMother_pz ;
vector<double> v_GrdMother_GenCtrMother ;
vector<double> v_GrdMother_PenetrationDepth ;
vector<double> v_GrdMother_Minusz ;
vector<double> v_GrdMother_E ;
vector<double> v_GrdMother_w ;

//-- MAIN FUNCTION
//--------------------------------------------------
int main(int argc, char *argv[]) 
{
  //print program header
  cout << "\n\nshOWER stATISTICS v1.0" << endl;
  cout << "Corsika's simulation statistical analysis" << endl;
  cout << "L.I.P., Laboratorio de Instrumentacao e Fisica Experimental de Particulas" << endl << endl ;
 
  if(argc < 2) 
    { 
      cout << endl << "Usage: ./showerstat [CORSIKA_BINARIES]" << endl ;
      cout << "[CORSIKA_BINARIES] - path to a CORSIKA binary file" << endl ;

      return 0;
    }

  const char * envTOP_DIR = std::getenv("TOP_DIR");
  if ( envTOP_DIR != nullptr ) {
    TOP_DIR = envTOP_DIR;
  }

  string CORSIKA_shower = argv[1]; 
  string str2     = "/" ; 
  string ROOTFile = ""  ;

  size_t length = 0  ;
  size_t remove = 14 ;

  length = CORSIKA_shower.length() ;
  remove = CORSIKA_shower.rfind( "DAT" ) ;

  string Shower = CORSIKA_shower.substr(remove, length - remove) ;
  string dirName = "" ;
  if(argc == 2)
    {
      dirName = CORSIKA_shower.substr(0, remove - 1) ;
      size_t fdir = dirName.rfind(str2) ;
      dirName = dirName.substr(fdir + 1, remove - (fdir + 1)) ;
    }
  else
    {
      dirName = argv[2] ;
    }
  string str_aux = Shower.substr(3,6) ;
  ShowerNb = atof( str_aux.c_str() ) ;

  cout << "Shower histos will be saved at: " << dirName << endl ;
  string PATH = Form( "%s/CORSIKA_ROOT/%s", TOP_DIR.c_str(), dirName.c_str() ) ;
  mkdir( PATH.c_str() ,0777 );

  cout << "\n\nReading CORSIKA Shower " << Shower << " shower number " << ShowerNb 
       << " dirName " << dirName << endl ;

  g = new ParticleHistograms((char*)"gq",0.0);
  fstream* test_CORSIKA_file = NULL ;

  test_CORSIKA_file = new fstream ;
  test_CORSIKA_file->open(CORSIKA_shower.c_str(),fstream::in|fstream::binary) ;


  if(test_CORSIKA_file->good())
    {
      cout << "Processing file " << CORSIKA_shower.c_str() << endl << endl << endl ;
      ROOTFile = Form("%s/%s.root",PATH.c_str(),Shower.c_str()) ;

      g->OpenHistosFile(const_cast<char*>(ROOTFile.c_str()));

      // Read sub blocks from argument file
      ReadSubBlocksFile((char*)(CORSIKA_shower.c_str()));
           
      // Save histogram classes
      test_CORSIKA_file->close() ;
  
      g->SaveHistosFile() ;
    } // end of  if(test_CORSIKA_file->good())

  cout << "\n\nEnd of the program! :-)" << endl ;

  return 0 ;
}

//--------------------------------------------------
//-- READ SUB BLOCKS FROM FILE
//--------------------------------------------------
int ReadSubBlocksFile(char fname[]) 
{
  int stop=0;
  ReadDAT rd(fname);

  //open data file
  stop=rd.OpenDATFile(fname);
  THIN=rd.IsTHIN();

  while(!stop)
    {
      //read a sub block from memory
      char  *SubBlockHead = rd.ReadNextDataSubBlock(); 
      float *SubBlock     = rd.CopyCurDataSubBlock();

      //identify sub block read
      if(!strcmp(SubBlockHead,"RUNH")) ReadRUNH(SubBlock);
      else if(!strcmp(SubBlockHead,"EVTH")) ReadEVTH(SubBlock);
      else if(!strcmp(SubBlockHead,"PART")) ReadPART(SubBlock);
      else if(!strcmp(SubBlockHead,"LONG")) ReadLONG(SubBlock);
      else if(!strcmp(SubBlockHead,"EVTE")) ReadEVTE(SubBlock);
      else if(!strcmp(SubBlockHead,"RUNE")) 
	{
	  stop=1; 
	  ReadRUNE(SubBlock); 
	}

      delete []SubBlock;    
    };

  return stop;
}

//--------------------------------------------------
//-- READS RUN HEADER SUB BLOCK
//--------------------------------------------------
void ReadRUNH(float *sb) 
{
  cout << "\n\nREADING CORSIKA FILE RUN HEADER" << endl ;
  
  g->DefineRunTree(RUN) ;

  RUN.Number      = sb[1] ;
  RUN.Date        = sb[2] ;
  RUN.ProgVersion = sb[3] ;
  RUN.NObsLevels  = sb[4] ;
  
  cout << "Run number is " << sb[1] << endl ;
  cout << "Date of begin run is " << sb[2] << endl ;
  cout << "CORSIKA version is " << sb[3] << endl ;
  cout << "Number of observation levels is " << sb[4] << endl ;

  //observation levels
  cout << "From Earth's surface particles are detected at: " ;

  for(int i=0; i<(int)(sb[4]); i++) 
    {
      obslevels[i] = sb[5+i]/100; // put observation levels in m
      ground_level = sb[5+i];
      RUN.iObsLevel[i] = sb[5+i]/100 ;
      cout << " obslevels[" << i << "] = " << obslevels[i] << " m" << endl ;
      cout << "ground_level at " << ground_level/100 << "m" << endl ;
    }

  RUN.SlopeESpec = sb[15] ;
  RUN.LowErange  = sb[16] ;
  RUN.HighErange = sb[17] ;

  RUN.EGS4flag   = sb[18] ;
  RUN.NKGflag    = sb[19] ;

  RUN.KinEcutHad = sb[20] ;
  RUN.KinEcutMu  = sb[21] ;
  RUN.KinEcutEl  = sb[22] ;
  RUN.KinEcutGa  = sb[23] ;
      
  cout << "Slope of energy spectrum is " << sb[15] << endl ;
  cout << "Lower energy of the simulated shower(s) range is  " << sb[16] << " GeV" << endl ;
  cout << "Higher energy of the simulated shower(s) range is " << sb[17] << " GeV" << endl ;
  cout << "EGS4 flag for treatment of the electromagnetic component: " << sb[18] << endl ;
  cout << "NKG flag for treatment of the electromagnetic component:  " << sb[19] << endl ;

  //particle energy cuts
  cout << "Energy cuts (GeV) "
       << " h: " << sb[20] << "\tmu: " << sb[21] 
       << "\te: " << sb[22] << "\tg: " << sb[23] 
       << endl ;

  // Physical constants and interaction flags which is which???
  for(int i = 1; i <= 50; i++)
    RUN.Cflags[i-1] = sb[23+i] ;
   
  RUN.XPINCL = sb[74] ;
  RUN.YPINCL = sb[75] ;
  RUN.ZPINCL = sb[76] ;
  RUN.THINCL = sb[77] ;
  RUN.PHINCL = sb[78] ;

  RUN.NShowers = sb[92] ;
  cout << "Number of showers in file " << RUN.NShowers << endl ;

  for(int i = 1; i <= 40; i++)
    RUN.CKA[i] = sb[93+i] ;

  for(int i = 1; i <= 5; i++)
    RUN.CETA[i] = sb[133+i] ; 

  for(int i = 1; i <= 11; i++)
    RUN.CSTRBA[i] = sb[138+i] ;

  RUN.XSCATT = sb[247] ;
  RUN.YSCATT = sb[248] ;

  // Get the atmospheric parameters 
  cout << "Atmospheric parameters:" << endl ;
  for(int i = 0; i < 5; i++)
    {
      cout << std::fixed << "AATM[" << i << "] = " << sb[254+i] ;
      cout << std::fixed << "   BATM[" << i << "] = " << sb[259+i] ;
      cout << std::fixed << "   CATM[" << i << "] = " << sb[264+i];
      cout << std::fixed << "   HLAY[" << i << "] = " << sb[249+i] << endl ;

      RUN.HLAY[i] = sb[249+i] ; 
      RUN.AATM[i] = sb[254+i] ;
      RUN.BATM[i] = sb[259+i] ;
      RUN.CATM[i] = sb[264+i] ;
    }

  RUN.NFLAIN = sb[269] ;
  RUN.NFLDIF = sb[270] ;
  RUN.NFLPIO = sb[271] ;
  RUN.NFLCHE = sb[272] ;

  cout << endl ;

  g->FillRunTree(RUN) ;

  g->SetNShowers(RUN.NShowers) ;
}

//--------------------------------------------------
//-- READS EVENT HEADER SUB BLOCK
//--------------------------------------------------
void ReadEVTH(float *sb) 
{
  cout << "\n\nREADING THE CORSIKA FILE EVENT HEADER" << endl;
 
  g->DefineEvtTree(EVT, sb[1]-1) ;
 
  EVT.Number         = sb[1] ;

  EVT.PrimPart       = sb[2] ;
  EVT.PrimEnergy     = sb[3] ;
  EVT.StartAltitude  = sb[4] ;
  EVT.NFirstTarget   = sb[5] ;

  EVT.HeightFirstInt = sb[6] ;

  EVT.px = sb[7] ;
  EVT.py = sb[8] ;
  EVT.pz = sb[9] ;

  EVT.Theta = sb[10] ;
  EVT.Phi   = sb[11] ;

  //primary data
  cout << "\n[EVENT NUMBER " << EVT.Number << "]" << endl ;
  cout << "Primary particle has ID " << EVT.PrimPart
       << " and energy " << EVT.PrimEnergy << " GeV (log10 [E/eV] = "
       << log10(EVT.PrimEnergy*1.0E+09) << " ) "
       << endl ;
  cout << "Primary interacted at " << EVT.StartAltitude 
       << " g/cm2 with target ID " << EVT.NFirstTarget << endl ; 
  cout << "Height of the first interaction  " 
       << EVT.HeightFirstInt << " cm  (" << EVT.HeightFirstInt * 1.0E-5 
       << ") km" << endl ;

  cout << "Primary (pX,pY,pZ) = (" << EVT.px 
       << " , " << EVT.py << " , " << EVT.pz 
       << ") GeV/c" << endl ;

  cout << "Zenith angle is " << EVT.Theta << " rad (" << EVT.Theta*TMath::RadToDeg()
       << " deg) and azimuth angle is " << EVT.Phi << " rad (" << EVT.Phi*TMath::RadToDeg() << " deg)"
       << endl ;

  EVT.NRndmSeq = sb[12] ;

  for(int i = 1; i <= sb[12]; i++)
    {
      EVT.Seed[i-1]       = sb[10 + 3*i] ;
      EVT.RndmCalls1[i-1] = sb[11 + 3*i] ;
      EVT.RndmCalls2[i-1] = sb[12 + 3*i] ;
    }  

  EVT.RunNumber   = sb[43] ;
  EVT.RunDate     = sb[44] ;
  EVT.ProgVersion = sb[45] ;
  EVT.NObsLevels  = sb[46] ;

  cout << "Event run number " << EVT.RunNumber 
       << " run date " << EVT.RunDate << endl ;
  cout << "Simulated with CORSIKA version " << EVT.ProgVersion << endl ;
  cout << "Number of observation levels is " << EVT.NObsLevels << endl ;
 
  for(int i = 1; i <= EVT.NObsLevels; i++) 
    {
      EVT.iObsLevelHeight = sb[46+i] ;
      cout << "Observation level(s) at " << EVT.iObsLevelHeight << " cm" << endl ;
    }


  EVT.SlopeESpec = sb[57] ;
  EVT.LowErange  = sb[58] ;
  EVT.HighErange = sb[59] ;
  EVT.KinEcutHad = sb[60] ;
  EVT.KinEcutMu  = sb[61] ;
  EVT.KinEcutEl  = sb[62] ;
  EVT.KinEcutGa  = sb[63] ;
  
  cout << "Slope of energy spectrum " << EVT.SlopeESpec << endl ;
  cout << "Shower energy range between " << EVT.LowErange << " and " << EVT.HighErange << " GeV" << endl ;
  cout << "Kinetic energy cuts [GeV]: hadrons " << EVT.KinEcutHad << " muons " << EVT.KinEcutMu 
       << " electrons " << EVT.KinEcutEl << " photons " << EVT.KinEcutGa << endl ; 

  EVT.NFLAIN = sb[64] ;
  EVT.NFLDIF = sb[65] ;
  EVT.NFLPIO = sb[66] ;
  EVT.NFLPIF = sb[67] ;
  EVT.NFLCHE = sb[68] ;
  EVT.NFRAGM = sb[69] ;

  EVT.MagFieldX = sb[70] ;
  EVT.MagFieldZ = sb[71] ;

  cout << "Geomagnetic field components (x,0,z) = (" << EVT.MagFieldX 
       << " , 0 , " << EVT.MagFieldZ << ") muT" << endl ;
 
  EVT.EGS4flag = sb[72] ;
  EVT.NKGflag  = sb[73] ;

  cout << "EGS4 Flag: " << EVT.EGS4flag << " NKG Flag: " << EVT.NKGflag << endl ;

  EVT.LowHadModel  = sb[74] ;
  EVT.HighHadModel = sb[75] ;

  cout << "Low/High Energy Hadronic Models: "<< EVT.LowHadModel << "\t" << EVT.HighHadModel << endl;

  EVT.CherFlag      = sb[76] ;
  EVT.NuFlag        = sb[77] ;
  EVT.CurvedAtmFlag = sb[78] ;
  EVT.ComputerFlag  = sb[79] ;

  cout << "FLAGS: Cherenkov: " << EVT.CherFlag << " Neutrino: " << EVT.NuFlag
       << " Curved atmosphere " << EVT.CurvedAtmFlag << " Computer " << EVT.ComputerFlag
       << endl ;

  EVT.LowThetaRange  = sb[80] ;
  EVT.HighThetaRange = sb[81] ;

  cout << "Zenith angle range between " << EVT.LowThetaRange 
       << " and " << EVT.HighThetaRange << " deg." << endl ;

  EVT.LowPhiRange  = sb[82] ;
  EVT.HighPhiRange = sb[83] ;

  cout << "Azimuth angle range between " << EVT.LowPhiRange 
       << " and " << EVT.HighPhiRange << " deg." << endl ;

  EVT.CherBunchSize      = sb[84] ;
  EVT.NCherDetX          = sb[85] ;
  EVT.NCherDetY          = sb[86] ;
  EVT.CherGridSpacingX   = sb[87] ;
  EVT.CherGridSpacingY   = sb[88] ;
  EVT.CherLengthSpacingX = sb[89] ;
  EVT.CherLengthSpacingY = sb[90] ;
  EVT.ChertoOutput       = sb[91] ;
 
  cout << "\n\nCherenkov parameters: " << endl ;
  cout << "Bunch size " << EVT.CherBunchSize << endl ;
  cout << "Number of Cherenkov detectors in the x direction: " << EVT.NCherDetX << endl ;
  cout << "Number of Cherenkov detectors in the y direction: " << EVT.NCherDetY << endl ;
  cout << "Grid spacing in the x direction: " << EVT.CherGridSpacingX << endl ;
  cout << "Grid spacing in the y direction: " << EVT.CherGridSpacingY << endl ;
  cout << "Length spacing in the x direction: " << EVT.CherLengthSpacingX << endl ;
  cout << "Length spacing in the y direction: " << EVT.CherLengthSpacingY << endl ;
  cout << "Cherenkov output in the particle output file: " << EVT.ChertoOutput << endl ;
   

  EVT.AngleArrayXdirMagNorth = sb[92] ;
  cout << "\nAngle between array x-direction and north pole: " << EVT.AngleArrayXdirMagNorth << " rad" << endl ;

  EVT.MUADDIFlag = sb[93] ;
  cout << "MUADDI Flag: " << EVT.MUADDIFlag << endl ;
 
  EVT.EGS4_MS_StepLength = sb[94] ; 

  cout << "Step length of Multiple Scattering using EGS4: " << EVT.EGS4_MS_StepLength << endl  ;

  EVT.CherLowWavelength  = sb[95] ;
  EVT.CherHighWavelength = sb[96] ;

  EVT.NiusesChervsAuger = sb[97] ;

  for(int i = 1; i <= EVT.NiusesChervsAuger; i++)
    {
      EVT.CoreXScatterEvts[i-1] = sb[97+i] ;
      EVT.CoreYScatterEvts[i-1] = sb[117+i] ;
    }     

  EVT.SIBYLLIntFlag  = sb[138] ;
  EVT.SIBYLLXSecFlag = sb[139] ;

  EVT.QGSJETIntFlag  = sb[140] ;
  EVT.QGSJETXSecFlag = sb[141] ;

  EVT.DPMJETIntFlag  = sb[142] ;
  EVT.DPMJETXSecFlag = sb[143] ;

  EVT.EPOSXSecFlag = sb[144] ;

  EVT.MuMSFlag   = sb[145] ;
  EVT.NKGRadDist = sb[146] ;

  cout << "MuMSFlag " << EVT.MuMSFlag << endl ;
  cout << "NKGRadDist " << EVT.NKGRadDist << endl ;

  EVT.EFracThinHad = sb[147] ;
  EVT.EFracThinEm  = sb[148] ;

  cout << "\n\nEnergy fraction of the thinning level had / em: " 
       << EVT.EFracThinHad << " / " << EVT.EFracThinEm << endl ;

  EVT.WMaxThinHad        = sb[149] ;
  EVT.WMaxThinEm         = sb[150] ;
  EVT.MaxRadiusRadThin   = sb[151] ;
  EVT.InnerAngleViewCone = sb[152] ;
  EVT.OuterAngleViewCone = sb[153] ;

  cout << "Weight limit for thinning had / em " 
       << EVT.WMaxThinHad << " / " << EVT.WMaxThinEm << endl ;
  cout << "Maximum radius for radial thinning: " << EVT.MaxRadiusRadThin 
       << " cm" << endl ;
  cout << "Inner / outer angle of the view cone " 
       << EVT.InnerAngleViewCone << " / " << EVT.OuterAngleViewCone << endl ;
 
  EVT.ETransitionLowHighHadModels = sb[154] ;
  cout << "Energy transition of low/high hadronic interaction models: "
       << EVT.ETransitionLowHighHadModels << " GeV" << endl ;

  EVT.SkimmingIncidenceFlag                = sb[155] ;
  EVT.SkimmingAltitudeHorizontalShowerAxis = sb[156] ;
 
  EVT.StartingHeight      = sb[157] ;

  cout << "Starting height " << EVT.StartingHeight << " cm  (" << EVT.StartingHeight * 1.0e-5 
       << ") km" << endl ;

  EVT.CharmGenerationFlag = sb[158] ;
  EVT.HadronOriginFromEm  = sb[159] ;

  cout << "Flag for Charm generation: " << EVT.CharmGenerationFlag << endl ;
  cout << "Flag for hadron origin of electromagnetic subshower " << EVT.HadronOriginFromEm << endl ;
  
  EVT.MinVerticalDepthConexToCorsika = sb[160] ;
  EVT.HighEnergyThHaCascadeEqConex   = sb[161] ;
  EVT.HighEnergyThMuCascadeEqConex   = sb[162] ;
  EVT.HighEnergyThEmCascadeEqConex   = sb[163] ;
  EVT.LowEnergyThHaCascadeEqConex    = sb[164] ;
  EVT.LowEnergyThMuCascadeEqConex    = sb[165] ;
  EVT.LowEnergyThEmCascadeEqConex    = sb[166] ;
  EVT.ObsLevelCurvatureFlag          = sb[167] ;
  EVT.WeightLimitThinHadConex        = sb[168] ;
  EVT.WeightLimitThinEmConex         = sb[169] ;
  EVT.WeightLimitSamplingHadConex    = sb[170] ;
  EVT.WeightLimitSamplingMuConex     = sb[171] ;
  EVT.WeightLimitSamplingEmConex     = sb[172] ;
  
  cout << "\n\n\nCONEX:" << endl ;
  cout << "Minimal vertical depth for transfer particles from CONEX to CORSIKA: " 
       << EVT.MinVerticalDepthConexToCorsika << " g/cm2" << endl ;
  cout << "Low/High-energy threshold for using equation cascades:" << endl ;
  cout << "Hadrons: " << EVT.LowEnergyThHaCascadeEqConex << " / " 
       << EVT.HighEnergyThHaCascadeEqConex << " GeV" << endl ;
  cout << "Muons  : " << EVT.LowEnergyThMuCascadeEqConex << " / " 
       << EVT.HighEnergyThMuCascadeEqConex << " GeV" << endl ;
  cout << "Em     : " << EVT.LowEnergyThEmCascadeEqConex << " / " 
       << EVT.HighEnergyThEmCascadeEqConex << " GeV" << endl ;
  cout << "Flag for observation level curvature: " << EVT.ObsLevelCurvatureFlag << endl ;
  cout << "Weight limit for thinning:" << endl ;
  cout << "Hadrons: " << EVT.WeightLimitThinHadConex << " em " << EVT.WeightLimitThinEmConex << endl ;
  cout << "Weight limit for sampling particles:" << endl ;
  cout << "Hadrons: " << EVT.WeightLimitSamplingHadConex ;
  cout << " Muons  : " << EVT.WeightLimitSamplingMuConex ;
  cout << " Em     : " << EVT.WeightLimitSamplingEmConex << endl ;

  EVT.HalfWidthStripesDetRowsAuger  = sb[173] ;
  EVT.DetDistanceNeighbourDetsAuger = sb[174] ;
  // EVT.AugerHit                      = sb[175] ;

  cout << "\n\n\nPierre Auger Observatory:" << endl ;
  cout << "Half width of stripes parallel to detector rows: " << EVT.HalfWidthStripesDetRowsAuger 
       << " cm" << endl ;
  cout << "Detector distance between neighboring detectors: " << EVT.DetDistanceNeighbourDetsAuger 
       << " cm" << endl ;
   
  EVT.EthParticlesIceCube   = sb[219] ;
  EVT.gzipCompressedIceCube = sb[220] ;
  EVT.pipebufferIceCube     = sb[221] ; 

  cout << "\n\n\nIce Cube" << endl ;
  cout << "Energy threshold of particles: " << EVT.EthParticlesIceCube << endl ;
  cout << "Output is gzip compressed: " << EVT.gzipCompressedIceCube << endl ;
  cout << "Output is written to pipe buffer: " << EVT.pipebufferIceCube << endl ;  

  EVT.PhiCorr = EVT.Phi ;

  if( EVT.LowPhiRange < 0.0 )
	  EVT.PhiCorr += TMath::Pi() ;
  if( ground_level > 200000 )
	  EVT.PhiCorr -= 1.03498025 ;

  cout << "Modified azimuth angle: " << EVT.PhiCorr << " rad (" << EVT.PhiCorr*TMath::RadToDeg() << " deg)" << endl ;  

  g->FillEvtTree(EVT) ;

  if( EVT.HeightFirstInt > 0.0 ) 
    first_interaction = EVT.HeightFirstInt ;
  else
    first_interaction = EVT.StartingHeight ;

  ground_level   = sb[46+EVT.NObsLevels] ;  
  zenith_angle   = EVT.Theta ; 
  azimuth_angle  = EVT.PhiCorr ;

  geomag_field_x = EVT.MagFieldX ;
  geomag_field_z = EVT.MagFieldZ ;

  px_0 = EVT.px ; 
  py_0 = EVT.py ;
  pz_0 = EVT.pz ;

  double r = Earth_Radius + ground_level ;
  double d = Earth_Radius + first_interaction ;
  double rsinZen = r * sin(zenith_angle) ;
  double rcosZen = r * cos(zenith_angle) ;
  double l = sqrt( (d * d) - (rsinZen * rsinZen) ) - rcosZen ;

  // t_Fastest_particle = ( first_interaction - ground_level ) / ( cos(zenith_angle) * Light_Speed_cm_ns ) ;
  t_Fastest_particle = l/Light_Speed_cm_ns ;

  HasMotherPART  = 0 ;
  HasGMotherPART = 0 ;

  nPART      = 0 ;
  nCher      = 0 ;
  nMother    = 0 ; 
  nGrdMother = 0 ;
}



//--------------------------------------------------
//-- READS PARTICLE DATA SUB BLOCK
//--------------------------------------------------

void ReadPART(float *sb)
{

  int nWords = THIN ? 8 : 7 ;  //tune also PART!!!

  // cout << "\n\n READING CORSIKA FILE PART SUB-BLOCK" << endl ;
  static int i_aux = 0 ;
  static bool is_MUPROD = 0 ;
 
  for(int i = 1 ; i <= 39 ; i++)
    {

      // decide whether to treat Cherenkov bunches
      double ph = (double)(sb[nWords*(i-1)]); // particle ID or N photons

      bool cherparts = (ph < 1000) ? true : false;
      if (EVT.ChertoOutput == 0) {
        cherparts = (ph > 99e5) ? true : false;
        ph = (ph - 99e5 - 1) / 10;
      }

      if (cherparts) {
         
        double x = (double)(sb[nWords*(i-1)+1]) * 0.01 ; // In m - ground coordinate system
        double y = (double)(sb[nWords*(i-1)+2]) * 0.01 ; // In m - ground coordinate system
        double u = (double)(sb[nWords*(i-1)+3]);
        double v = (double)(sb[nWords*(i-1)+4]);
        double t = (double)(sb[nWords*(i-1)+5]); // in nsec
        double h = (double)(sb[nWords*(i-1)+6]) * 0.01 ; // In m - ground coordinate system
        double w = THIN ? (double)(sb[nWords*(i-1)+7]) : 0 ; // THIN ONLY - Particle weight or wavelength (see MCERFI)
        
        if( ph > 0 ) {
          v_Cher_ph.push_back(ph) ;
          v_Cher_x.push_back(x) ;
          v_Cher_y.push_back(y) ;
          v_Cher_u.push_back(u) ;
          v_Cher_v.push_back(v) ;
          v_Cher_t.push_back(t) ;
          v_Cher_h.push_back(h) ;
          v_Cher_w.push_back(w) ;

          nCher++ ;

          HasCherPhotons = 1;
        }
        continue;
      }
      //end of cherenkov bunches treatment

      int muFate = -999 ;
      int obsloc = -999 ;
      int gen    = -999 ;

      double gen_mother = -99999.9 ;
      double Chi_g_cm2  = -99999.9 ;
      double t          = -99999.9 ;
      double z          = -99999.9 ;

      double x_pp  = -99999.9 ;
      double y_pp  = -99999.9 ;
      double r_pp  = -99999.9 ;
      double Delta = -99999.9 ;
      double csi   = -99999.9 ;
      double t_shift = -99999.9 ;
      double t_rec = -99999.9 ;

      double cosZenith = cos(zenith_angle) ;
      // double sinZenith = sin(zenith_angle) ;
      double tanZenith = tan(zenith_angle) ;
      double cosPhi = cos(azimuth_angle) ;
      double sinPhi = sin(azimuth_angle) ;

      int id  = (int)(sb[nWords*(i-1)]/1000) ;  // particle ID

      if( id == 85 || id == 86 || id == 95 || id == 96 )
	        is_MUPROD = 1 ;

      if( i_aux == 4 || id == 75 || id == 76 || id == 85 || id == 86 )
	        i_aux = 0 ;

      if( EVT.MUADDIFlag == 0 ) { 
          gen    = (int)((sb[nWords*(i-1)]-id*1000)/10)     ; // hadron generation
	      obsloc = (int)(sb[nWords*(i-1)]-(id*1000+gen*10)) ; // particle observation level
      }
 
      if( EVT.MUADDIFlag == 1 ) {
        if( !is_MUPROD )
          gen = (int)((sb[nWords*(i-1)]-id*1000)) ; // hadron generation
          
        else {
          gen = (int)((sb[nWords*(i-1)]-id*1000)/10)     ; // hadron generation

	        if( id == 85 || id == 86 || id == 95 || id == 96 )
            muFate = (int)(sb[nWords*(i-1)]-(id*1000+gen*10)) ; // decayed/interacted muon fate index

	        else
            obsloc = (int)(sb[nWords*(i-1)]-(id*1000+gen*10)) ; // particle observation level
	      }
	    }

      double px = (double)(sb[nWords*(i-1)+1]) ; // In Gev / c
      double py = (double)(sb[nWords*(i-1)+2]) ; // In Gev / c
      double pz = (double)(sb[nWords*(i-1)+3]) ; // In Gev / c

      // Angle between the momentum vector of the primary particle and the 
      // momentum vector of the shower particle
      double alpha = angle_two_vectors(px_0, py_0, pz_0, px, py, pz) ;

      double x = (double)(sb[nWords*(i-1)+4]) * 0.01 ; // In m - ground coordinate system
      double y = (double)(sb[nWords*(i-1)+5]) * 0.01 ; // In m - ground coordinate system 

      if( i_aux == 2 && id < 0 ) {
        x = -99999.9 ;
	      y = -99999.9 ;
	      gen_mother = (double)(sb[nWords*(i-1)+4]) ; // generation counter of mother particle 
	      Chi_g_cm2  = (double)(sb[nWords*(i-1)+5]) ; // penetrated matter thickness between production and interaction point of grandmother particle
      }

      if( id == 75 || id == 76 || id == 85 || id == 86 || id == 95 || id == 96 || id < 0 )
        z = (double)(sb[nWords*(i-1)+6]) * 0.01 ; // z coordinate in m

      if( id > 0 && id != 75 && id != 76 && id != 85 && id != 86 && id != 95 && id != 96 )
        t = (double)(sb[nWords*(i-1)+6]) ; // Absolute time in ns

      double w  = THIN ? (double)(sb[nWords*(i-1)+7]) : 1 ; // Particle weight

      float E = Energy_Calc(abs(id),px,py,pz) ;

      //**************************************************************//
      //******************COORDINATE TRANSFORMATION*******************//
      double x_ = 0.0 ;
      double y_ = 0.0 ;

      // Correct the detector coordinates for shower axis to be on (0,0)
      if( id == 75 || id == 76 || id == 85 || id == 86 || id == 95 || id == 96 ) {
          double z_ = z - ground_level * 0.01 ;
          x_ = z_ * tanZenith * cosPhi ;
          y_ = z_ * tanZenith * sinPhi ;
      }

      //Put the coordinates into the perpendicular plane of the shower
      x_pp = (x - x_) * cosZenith * cosPhi + (y - y_) * cosZenith * sinPhi ;
      y_pp = - (x - x_) * sinPhi + (y - y_) * cosPhi ;
    
      r_pp = sqrt( (x_pp * x_pp) + (y_pp * y_pp) ) ;
      csi = atan2( y_pp,x_pp ) ; 

      // Distance from the detector (ground plane) to the shower plane
      Delta = r_pp * tanZenith * cos(csi);

      //****************End of COORDINATE TRANSFORMATION*************//
      //*************************************************************//

      if( id > 0 && id != 75 && id != 76 && 
	        id != 85 && id != 86 && id != 95 && id != 96 )  // information of particles at ground
	    {
	      if(id == 5 || id == 6) {

          t_rec = t - t_Fastest_particle + (Delta / Light_Speed) ;

	        if( t_rec >= -0.1 && t_rec < 0.0 ) 
                t_rec = 0.0 ;
	      }
	    }

      if( (id == 95 || id == 96) && (muFate < 0 || muFate > 3) )
        cout << "&&&&&&&&& CHECK THIS!!! &&&&&&&&&" << endl ;
  
      if( id > 0 ) {
        v_PART_id.push_back(id) ;
	      v_PART_hadGen.push_back(gen) ;
	      v_PART_n_obs.push_back(obsloc) ;
	      v_PART_muFate.push_back(muFate) ;
	      v_PART_px.push_back(px) ;
	      v_PART_py.push_back(py) ;
	      v_PART_pz.push_back(pz) ;
	      v_PART_x.push_back(x) ;
	      v_PART_y.push_back(y) ;
	      v_PART_z.push_back(z) ;
	      v_PART_t.push_back(t) ;
	      v_PART_x_pp.push_back(x_pp) ;
	      v_PART_y_pp.push_back(y_pp) ;
	      v_PART_r_pp.push_back(r_pp) ;
	      v_PART_Delta.push_back(Delta) ;
	      v_PART_csi.push_back(csi) ;
	      v_PART_alpha.push_back(alpha) ;
	      v_PART_t_rec.push_back(t_rec) ;
	      v_PART_E.push_back(E) ;
	      v_PART_w.push_back(w) ;

	      nPART++ ;
	    }

      if( id < 0 && i_aux == 1 ) // Mother particles
	    {
	       v_Mother_id.push_back(abs(id)) ;
	       v_Mother_hadGen.push_back(abs(gen)) ;
	       v_Mother_n_obs.push_back(abs(obsloc)) ;
	       v_Mother_px.push_back(px) ;
	       v_Mother_py.push_back(py) ;
	       v_Mother_pz.push_back(pz) ;
	       v_Mother_x.push_back(x) ;
	       v_Mother_y.push_back(y) ;
	       v_Mother_z.push_back(z) ;
	       v_Mother_E.push_back(E) ;
	       v_Mother_w.push_back(w) ;

	       nMother++ ;

	       HasMotherPART = 1 ;
	    }

      if( id < 0 && i_aux == 2 ) // Grand-mother particles
	    {
	       v_GrdMother_id.push_back(abs(id)) ;
	       v_GrdMother_hadGen.push_back(abs(gen)) ;
	       v_GrdMother_n_obs.push_back(abs(obsloc)) ;
	       v_GrdMother_px.push_back(px) ;
	       v_GrdMother_py.push_back(py) ;
	       v_GrdMother_pz.push_back(pz) ;
	       v_GrdMother_GenCtrMother.push_back(gen_mother) ;
	       v_GrdMother_PenetrationDepth.push_back(Chi_g_cm2) ;
	       v_GrdMother_Minusz.push_back(z) ;
	       v_GrdMother_E.push_back(E) ;
	       v_GrdMother_w.push_back(w) ;

	       nGrdMother++ ;
      
	       HasGMotherPART = 1 ;
	    }

      if( id < 0 || id == 5 || id == 6 || id == 75 || id == 76 || 
	        id == 85 || id == 86 || id == 95 || id == 96 )
        i_aux++ ;
    }
}

//--------------------------------------------------
//-- READS LONGITUDINAL HEADER SUB BLOCK
//--------------------------------------------------
void ReadLONG(float *sb) 
{
  // cout << "\n\nREADING THE CORSIKA LONG BLOCK" << endl ;

  int ntotal_steps = 0;
  int nblocks_per_event = 0;
 
  g->HasLONG(1) ;
  g->DefineLongTree(LONG, EVT.Number-1,sb[5]) ;

  LONG.EvtNumber      = sb[1] ;
  LONG.PartID         = sb[2] ;
  LONG.TotalE         = sb[3] ;
  ntotal_steps = (int)((sb[4])/100);
  nblocks_per_event = (int)(sb[4]-ntotal_steps*100);
  LONG.NLongBlocksEvt = nblocks_per_event ;
  LONG.iLongBlock     = sb[5] ;
  LONG.FirstIntHeight = sb[6] ;
  LONG.Theta          = sb[7] ;
  LONG.Phi            = sb[8] ;
  LONG.KinECutoffHad  = sb[9] ;
  LONG.KinECutoffMu   = sb[10] ;
  LONG.KinECutoffEm   = sb[11] ;
  LONG.EcutoffGa      = sb[12] ;

  
  //  cout << "Event number " << sb[1] << endl ;
  //  cout << "Particle ID " << sb[2] << endl ;
  //  cout << "Total energy " << sb[3] << " GeV" << endl ;
  //  cout << "i Number of longitudinal block/shower " << sb[4] << endl ;
  //  cout << "Number of blocks in the event " << nblocks_per_event << endl ;
  //  cout << "Current number m of longitudinal block " << sb[5] << endl ;
  //  cout << "Altitude of first interaction in g/cm2 " << sb[6] << endl ;
  //  cout << "Zenith angle " << sb[7] << " rad  (" << sb[7]*TMath::RadToDeg() << " deg)" << endl ; 
  //  cout << "Azimuth angle " << sb[8] << " rad  (" << sb[8]*TMath::RadToDeg() << " deg)" << endl ; 
  //  cout << "Cutoff for hadron kinetic energy " << sb[9] << " GeV" << endl ;
  //  cout << "Cutoff for muon kinetic energy " << sb[10] << " GeV" << endl ;
  //  cout << "Cutoff for electron kinetic energy " << sb[11] << " GeV" << endl ;
  //  cout << "Cutoff for photon kinetic energy " << sb[12] << " GeV" << endl ;

  for(int i = 0; i < 26; i++)
    {
      // cout << endl ;
      LONG.VerticalDepthiStep[i] = sb[10 * (i + 1) + 3] ;
      LONG.GammaRaysiStep[i]     = sb[10 * (i + 1) + 4] ;  
      LONG.PositronsiStep[i]     = sb[10 * (i + 1) + 5] ;
      LONG.ElectronsiStep[i]     = sb[10 * (i + 1) + 6] ;
      LONG.AntiMuonsiStep[i]     = sb[10 * (i + 1) + 7] ;
      LONG.MuonsiStep[i]         = sb[10 * (i + 1) + 8] ;
      LONG.HadronsiStep[i]       = sb[10 * (i + 1) + 9] ;
      LONG.ChargedPartiStep[i]   = sb[10 * (i + 1) + 10] ;
      LONG.NucleiiStep[i]        = sb[10 * (i + 1) + 11] ;
      LONG.NCherPhotonsiStep[i]  = sb[10 * (i + 1) + 12] ;

      //     cout << "VerticalDepthiStep[" << i << "] " << LONG.VerticalDepthiStep[i] << endl ;
      //     cout << "GammaRaysiStep[" << i << "] " << LONG.GammaRaysiStep[i] << endl ;
      //     cout << "PositronsiStep[" << i << "] " << LONG.PositronsiStep[i] << endl ;
      //     cout << "ElectronsiStep[" << i << "] " << LONG.ElectronsiStep[i] << endl ;
      //     cout << "AntiMuonsiStep[" << i << "] " << LONG.AntiMuonsiStep[i] << endl ;
      //     cout << "MuonsiStep[" << i << "] " <<  LONG.MuonsiStep[i] << endl ;
      //     cout << "HadronsiStep[" << i << "] " << LONG.HadronsiStep[i] << endl ;
      //     cout << "ChargedPartiStep[" << i << "] " << LONG.ChargedPartiStep[i] << endl ;
      //     cout << "NucleiiStep[" << i << "] " << LONG.NucleiiStep[i] << endl ;
      //     cout << "NCherPhotonsiStep[" << i << "] " << LONG.NCherPhotonsiStep[i] << endl ;
    }

  g->FillLongTree(LONG,EVT.Number,nblocks_per_event) ;
}

//--------------------------------------------------
//-- READS EVENT END SUB BLOCK
//--------------------------------------------------
void ReadEVTE(float *sb) 
{
  cout << "\n\n******** Number of particles in PART " << nPART << " Cherenkov " << nCher 
       << " Mother " << nMother << " Grandmother " << nGrdMother << " ********" << endl ;
  cout << "DEBUG: vector sizes:" << endl ;
  cout << "PART id " << v_PART_id.size() << endl ;
  cout << "Mother PART id " << v_Mother_id.size() << endl ;
  cout << "GrandMother PART id " << v_GrdMother_id.size() << endl ;

  MakePARTTTree() ;
 
  if( HasCherPhotons )
    MakeCherTTree() ;
 
  if( HasMotherPART )
    MakeMotherTTree() ;
 
  if( HasGMotherPART )
    MakeGrdMotherTTree() ;
  
  // Cleaning vectors:
  CleanVectors() ;
  
  cout << "\n\nREADING THE CORSIKA FILE EVENT END" << endl;  
  g->DefineEvtETree(EVT,EVT.Number-1) ;

  //Xmax -  fit of the longitudinal profile
  EVT.NumberE = sb[1] ;

  EVT.WeightedNGaObsLevels      = sb[2] ;
  EVT.WeightedNElObsLevels      = sb[3] ;
  EVT.WeightedNHadObsLevels     = sb[4] ;
  EVT.WeightedNMuObsLevels      = sb[5] ;
  EVT.NWeightedParticlesWritten = sb[6] ;

  cout << "Event number end: " << EVT.NumberE << endl ;
  cout << "Weighted number of gammas: " << EVT.WeightedNGaObsLevels
       << "  electrons " << EVT.WeightedNElObsLevels
       << "  hadrons " << EVT.WeightedNHadObsLevels
       << "  muons " << EVT.WeightedNMuObsLevels 
       << "  particles written " << EVT.NWeightedParticlesWritten << endl << endl ;

  cout << "NKG lateral distribution parameters per observation level: " << endl ;
  for(int i = 1; i <= 21; i++)
    {
      EVT.NKGLatDistXLevel1[i-1]  = sb[6+i] ;
      EVT.NKGLatDistYLevel1[i-1]  = sb[27+i] ;
      EVT.NKGLatDistXYLevel1[i-1] = sb[48+i] ;
      EVT.NKGLatDistYXLevel1[i-1] = sb[69+i] ;
      EVT.NKGLatDistXLevel2[i-1]  = sb[90+i] ;
      EVT.NKGLatDistYLevel2[i-1]  = sb[111+i] ;
      EVT.NKGLatDistXYLevel2[i-1] = sb[132+i] ;
      EVT.NKGLatDistYXLevel2[i-1] = sb[153+i] ;
      //     cout << "X level1[" << i-1 << "] " << EVT.NKGLatDistXLevel1[i-1]
      //          << " Y level1[" << i-1 << "] " << EVT.NKGLatDistYLevel1[i-1]
      //          << " XY level1[" << i-1 << "] " << EVT.NKGLatDistXYLevel1[i-1]
      //          << " YX level1[" << i-1 << "] " << EVT.NKGLatDistYXLevel1[i-1] 
      //          << endl ;
      //     cout << "X level2[" << i-1 << "] " << EVT.NKGLatDistXLevel2[i-1]
      //          << " Y level2[" << i-1 << "] " << EVT.NKGLatDistYLevel2[i-1]
      //          << " XY level2[" << i-1 << "] " << EVT.NKGLatDistXYLevel2[i-1]
      //          << " YX level2[" << i-1 << "] " << EVT.NKGLatDistYXLevel2[i-1] 
      //          << endl << endl ;
    }

  for(int i = 1; i <= 10; i++)
    {
      EVT.ElNumberper100gcm2steps[i-1]         = sb[174+i] ;
      EVT.PseudoAgeper100gcm2steps[i-1]        = sb[184+i] ;
      EVT.DistancesElDist[i-1]                 = sb[194+i] ;
      EVT.LocalPseudoAgeLevel1[i-1]            = sb[204+i] ;

      //     cout << "-------------------------" << endl ;
      //     cout << "STEP " << i << ":" << endl ; 
      //     cout << "El number per 100gcm2 steps " << EVT.ElNumberper100gcm2steps[i-1]
      //          << " pseudo age per 100gcm2 steps " << EVT.PseudoAgeper100gcm2steps[i-1]
      //          << " distribution em distances " << EVT.DistancesElDist[i-1] 
      //          << " local pseudo-age level " << EVT.LocalPseudoAgeLevel1[i-1] << endl ;

      EVT.LevelHeightsElectronNumbersgcm2[i-1] = sb[214+i] ;
      EVT.LevelHeightsElectronNumberscm[i-1]   = sb[224+i] ;
      EVT.DistanceBinsLocalPseudoAge[i-1]      = sb[234+i] ;
      EVT.LocalPseudoAgeLevel2[i-1]            = sb[244+i] ;

      //     cout << "Level height el number per gcm2 " << EVT.LevelHeightsElectronNumbersgcm2[i-1]
      //          << " level heights electron number in cm " << EVT.LevelHeightsElectronNumberscm[i-1]
      //          << " distance bins in local pseudo-age " << EVT.DistanceBinsLocalPseudoAge[i-1] 
      //          << " local pseudo age of level 2 " << EVT.LocalPseudoAgeLevel2[i-1] << endl ;
    }

  cout << "-------------------------" << endl << endl ;

  for(int i = 1; i <= 6; i++)
    EVT.ChargedParticlesLongDist[i-1] = sb[254+i] ;
 

  EVT.Chi2NdfFitLongDist        = sb[261] ;
  EVT.WeightedNGaPartOutput     = sb[262] ;
  EVT.WeightedNElPartOutput     = sb[263] ;
  EVT.WeightedNHadPartOutput    = sb[264] ;
  EVT.WeightedNMuPartOutput     = sb[265] ;
  EVT.NEmparticlesFromPreShower = sb[266] ;

  cout << "\nChi2/Ndf fit to longitudinal distribution: " << EVT.Chi2NdfFitLongDist << endl << endl ;
  cout << "Weighted number of gammas " << EVT.WeightedNGaPartOutput << " electrons "
       << EVT.WeightedNElPartOutput << " hadrons " << EVT.WeightedNHadPartOutput 
       << " muons " << EVT.WeightedNMuPartOutput << " em particles from pre-shower " 
       << EVT.NEmparticlesFromPreShower << endl ;

  g->FillEvtETree(EVT) ;
}

//--------------------------------------------------
//-- READS RUN END SUB BLOCK
//--------------------------------------------------
void ReadRUNE(float *sb) 
{
  g->DefineRunETree(RUN) ;

  RUN.NumberE         = sb[1] ;
  RUN.NEvtProcessed   = sb[2] ;

  g->FillRunETree(RUN) ;

  // Don't know how to see if parallel processing is on or off
  //  RUN.NumberEParallel = sb[2] ;
  //  RUN.NUsedCoresParallel = sb[3] ;
  cout << "\n[RUN END] sb[1] " << sb[1] << " run number" << endl ;
  cout << "[RUN END]  sb[2] " << sb[2] << " number of processed events." << endl ;
}


void MakePARTTTree()
{
  cout << "DEBUG: In MakePARTTTree  nPART " << nPART<< endl ;
  if( nPART > 0 )
    {
      g->DefinePartTree(PART,EVT.Number-1) ;

      for( int iPART = 0; iPART < nPART; iPART++ ) {
        PART.ID     = v_PART_id.at(iPART)     ; 
	      PART.hadGen = v_PART_hadGen.at(iPART) ;
	      PART.n_obs  = v_PART_n_obs.at(iPART)  ;
	      PART.muFate = v_PART_muFate.at(iPART) ;
	      PART.px     = v_PART_px.at(iPART)     ;
	      PART.py     = v_PART_py.at(iPART)     ;
	      PART.pz     = v_PART_pz.at(iPART)     ;
	      PART.x      = v_PART_x.at(iPART)      ;
	      PART.y      = v_PART_y.at(iPART)      ;
	      PART.z      = v_PART_z.at(iPART)      ;
	      PART.t      = v_PART_t.at(iPART)      ;
	      PART.x_SP   = v_PART_x_pp.at(iPART)   ;
	      PART.y_SP   = v_PART_y_pp.at(iPART)   ;
	      PART.r_SP   = v_PART_r_pp.at(iPART)   ;
	      PART.Delta  = v_PART_Delta.at(iPART)  ;
	      PART.csi    = v_PART_csi.at(iPART)    ;
        PART.alpha  = v_PART_alpha.at(iPART)  ;
	      PART.t_rec  = v_PART_t_rec.at(iPART)  ;
	      PART.E      = v_PART_E.at(iPART)      ;
	      PART.weight = v_PART_w.at(iPART)      ;
              
	      g->FillPartTree(PART) ;
	    }
 
      g->SavePartTree() ;
    }
}

void MakeCherTTree()
{
  g->DefineCherPartTree(CherPart,EVT.Number-1) ;

  for( int iChtr = 0; iChtr < nCher; iChtr++ )
    {
      CherPart.PartNphotonsBunch            = v_Cher_ph.at(iChtr) ;
      CherPart.Partx                        = v_Cher_x.at(iChtr) ;
      CherPart.Party                        = v_Cher_y.at(iChtr) ;
      CherPart.PartuDirectioncostoxaxis     = v_Cher_u.at(iChtr) ;
      CherPart.PartvDirectioncostoyaxis     = v_Cher_v.at(iChtr) ;  
      CherPart.Partt                        = v_Cher_t.at(iChtr) ; 
      CherPart.PartHeightProdBunch          = v_Cher_h.at(iChtr) ;
      //weight of wsvelength to be defined!
 
      g->FillCherPartTree(CherPart) ;
    }

  g->SaveCherPartTree() ;
}

void MakeMotherTTree()
{
  cout << "DEBUG: In MakeMotherTTree nMother " << nMother << endl ;

  g->DefineMotherPartTree(MotherPart,EVT.Number-1) ;
 
  for( int iMtr = 0; iMtr < nMother; iMtr++ )
    {
      MotherPart.ID     = v_Mother_id.at(iMtr) ;
      MotherPart.hadGen = v_Mother_hadGen.at(iMtr) ;
      MotherPart.n_obs  = v_Mother_n_obs.at(iMtr) ;
      MotherPart.px     = v_Mother_px.at(iMtr) ;
      MotherPart.py     = v_Mother_py.at(iMtr) ;  
      MotherPart.pz     = v_Mother_pz.at(iMtr) ; 
      MotherPart.x      = v_Mother_x.at(iMtr) ;
      MotherPart.y      = v_Mother_y.at(iMtr) ;
      MotherPart.z      = v_Mother_z.at(iMtr) ;
      MotherPart.E      = v_Mother_E.at(iMtr) ;
      MotherPart.weight = v_Mother_w.at(iMtr) ;
 
      g->FillMotherPartTree(MotherPart) ;
    }
 
  g->SaveMotherPartTree() ;
}

void MakeGrdMotherTTree()
{
  cout << "DEBUG: In MakeGrdMotherTTree  nGrdMother " << nGrdMother << endl ;

  g->DefineGrdMotherPart(GrdPart,EVT.Number-1) ;
 
  for( int iGMtr = 0; iGMtr < nGrdMother; iGMtr++ )
    {
      GrdPart.ID               = v_GrdMother_id.at(iGMtr) ; 
      GrdPart.hadGen           = v_GrdMother_hadGen.at(iGMtr) ;
      GrdPart.n_obs            = v_GrdMother_n_obs.at(iGMtr) ;
      GrdPart.px               = v_GrdMother_px.at(iGMtr) ; 
      GrdPart.py               = v_GrdMother_py.at(iGMtr) ;
      GrdPart.pz               = v_GrdMother_pz.at(iGMtr) ;
      GrdPart.GenCtrMother     = v_GrdMother_GenCtrMother.at(iGMtr) ;
      GrdPart.PenetrationDepth = v_GrdMother_PenetrationDepth.at(iGMtr) ;
      GrdPart.Minusz           = v_GrdMother_Minusz.at(iGMtr) ;
      GrdPart.E                = v_GrdMother_E.at(iGMtr) ;
      GrdPart.weight           = v_GrdMother_w.at(iGMtr) ;
 
      g->FillGrdMotherPart(GrdPart) ;
    }
 
  g->SaveGrdMotherPart() ;
}

void CleanVectors()
{
  v_Cher_ph.clear() ;
  v_Cher_x.clear() ;
  v_Cher_y.clear() ;
  v_Cher_u.clear() ;
  v_Cher_v.clear() ;
  v_Cher_t.clear() ;
  v_Cher_h.clear() ;
  v_Cher_w.clear() ;

  v_PART_id.clear() ;
  v_PART_hadGen.clear() ;
  v_PART_n_obs.clear() ;
  v_PART_muFate.clear() ;
  v_PART_px.clear() ;
  v_PART_py.clear() ;
  v_PART_pz.clear() ;
  v_PART_x.clear() ;
  v_PART_y.clear() ;
  v_PART_z.clear() ;
  v_PART_t.clear() ;
  v_PART_x_pp.clear() ;
  v_PART_y_pp.clear() ;
  v_PART_r_pp.clear() ;
  v_PART_Delta.clear() ;
  v_PART_csi.clear() ;
  v_PART_alpha.clear() ;
  v_PART_t_rec.clear() ;
  v_PART_E.clear() ;
  v_PART_w.clear() ;
 
  v_Mother_id.clear() ;
  v_Mother_hadGen.clear() ;
  v_Mother_n_obs.clear();
  v_Mother_px.clear() ;
  v_Mother_py.clear() ;
  v_Mother_pz.clear() ;
  v_Mother_x.clear() ;
  v_Mother_y.clear() ;
  v_Mother_z.clear() ;
  v_Mother_E.clear() ;
  v_Mother_w.clear();
 
  v_GrdMother_id.clear() ;
  v_GrdMother_hadGen.clear() ;
  v_GrdMother_n_obs.clear() ;
  v_GrdMother_px.clear() ;
  v_GrdMother_py.clear() ;
  v_GrdMother_pz.clear() ;
  v_GrdMother_GenCtrMother.clear() ;
  v_GrdMother_PenetrationDepth.clear() ;
  v_GrdMother_Minusz.clear() ;
  v_GrdMother_E.clear() ;
  v_GrdMother_w.clear() ;
}


float Energy_Calc(int m, float px, float py, float pz)
{
  float mass=0;
  float energy=0;

  //convert integer to enum 
  //(for more particles add the needed correspondence)

  switch(m) {     
    case 1:   mass = PHOTONMASS;          break;        //paticle code - 1
    case 3:   mass = ELECTRONMASS;        break;        //paticle code - 3 
    case 2:   mass = POSITRONMASS;        break;        //paticle code - 2
    case 5:   mass = MUONMASS;            break;        //paticle code - 5/6
    case 6:   mass = MUONMASS;            break;        //paticle code - 5/6
    case 75:  mass = MUONMASS;            break;        //paticle code - 75/76
    case 76:  mass = MUONMASS;            break;        //paticle code - 75/76
    case 14:  mass = PROTONMASS;          break;        //paticle code - 14/15
    case 15:  mass = PROTONMASS;          break;        //paticle code - 14/15
    case 13:  mass = NEUTRONMASS;         break;        //paticle code - 13/25
    case 25:  mass = NEUTRONMASS;         break;        //paticle code - 13/25
    case 8:   mass = PIMASS;              break;        //paticle code - 8/9
    case 9:   mass = PIMASS;              break;        //paticle code - 8/9
    case 7:   mass = PI0MASS;             break;        //paticle code - 7
      //   case 111: mass = KCMASS;              break;        //paticle code - 
      //   case 112: mass = K0MASS;              break;        //paticle code - 
      //   case 72:  mass = ETAMASS;             break;        //paticle code - 72/73
      //   case 73:  mass = ETAMASS;             break;        //paticle code - 72/73
    case 18:  mass = LAMBDAMASS;          break;        //paticle code - 18/26
    case 26:  mass = LAMBDAMASS;          break;        //paticle code - 18/26
    case 19:  mass = SIGMAPLUSMASS;       break;        //paticle code - 19/29
    case 29:  mass = SIGMAPLUSMASS;       break;        //paticle code - 19/29
    case 21:  mass = SIGMAMINUSMASS;      break;        //paticle code - 21/27
    case 27:  mass = SIGMAMINUSMASS;      break;        //paticle code - 21/27
    case 20:  mass = SIGMA0MASS;          break;        //paticle code - 20/28
    case 28:  mass = SIGMA0MASS;          break;        //paticle code - 20/28
      //   case 114: mass = XI0MASS;             break;        //paticle code - 
      //   case 115: mass = XIMINUSMASS;         break;        //paticle code - 
    case 24:  mass = OMEGAMINUSMASS;      break;        //paticle code - 24
    default:  mass = PHOTONMASS;          break;
  }

  double p = sqrt(px*px + py*py + pz*pz) ; // In Gev / c

  energy = sqrt(mass * mass + p * p);

  return energy;
}

// Calculate the angle in radians between two 3-d vectors
float angle_two_vectors(float px1, float py1, float pz1, float px2, float py2, float pz2)
{
   float cos_alpha = (px1 * px2 + py1 * py2 + pz1 * pz2) / (sqrt(px1*px1 + py1*py1 + pz1*pz1)*sqrt(px2*px2 + py2*py2 + pz2*pz2)) ;

   return acos(cos_alpha) ;
}


// Makes the ls and selects the desired files to send to an outputfile
int getdir(string dir,vector<string> &files,string output_filename,string substr)
{
  DIR *dp;

  struct dirent *dirp;

  ofstream outfile ;
  outfile.open(output_filename.c_str()) ;

  if((dp  = opendir(dir.c_str())) == NULL) 
    {
      cout << "Error(" << errno << ") opening " << dir << endl;
      return errno;
    }

  while ((dirp = readdir(dp)) != NULL) 
    files.push_back(string(dirp->d_name));
   
  // sorting the files by aphabetic order
  std::sort (files.begin(), files.end());

  if(outfile.is_open())
    {
      for(uint i = 0; i < files.size(); i++) {
        string str ;

	      if(dir != "./" || dir != "")
          str = dir + "/" + files.at(i) ;

	      if(dir == "./" || dir == "")
          str = files.at(i) ;

	      std::size_t found = str.find(substr) ;
	    
	      if(found < str.size() && str.size() == found+9 )
          outfile << str << endl ;
	    }
    }
  
  outfile.close() ;

  closedir(dp);

  return 0;
}

