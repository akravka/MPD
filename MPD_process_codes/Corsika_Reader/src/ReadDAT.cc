//-------------------------------------------------------------------------------
//-- 
//--  Telescopio de Raios Cosmicos
//--
//--  READ CORSIKA'S SIMULATION FILES CLASS's METHODS DEFINITIONS
//--
//--  Pedro Silva (pedros@lip.pt)
//--  L.I.P., Laboratorio de Instrumentacao e Fisica Experimental de Particulas
//--
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#include "../include/ReadDAT.h"
#include <stdio.h>
#include <iostream>

using namespace std;


//-------------------------------------------------
//-- CLASS DEFAULT CONSTRUCTOR
//-------------------------------------------------
ReadDAT::ReadDAT (char str[])
{
  // Determine if the shower is thinned or not 
  float testbuf[312] ; 

  ifstream* ifstr = new ifstream ;
  ifstr->open(str,ios::in) ;
  ifstr->seekg(sizeof(float));

  ifstr->read( reinterpret_cast<char*>(&testbuf), sizeof testbuf ) ;

  if(testbuf[274] == 0)
   {
     SUBBLOCK_NWORDS = 312 ; // With thinning
     cout << "Thinned Shower detected!" <<  endl;
     THIN=true;
   }

  else
   {
     SUBBLOCK_NWORDS = 273 ; // Without thinning
     cout << "Unthinned Shower detected!" << endl;
     THIN=false;
   }

  FilePath=0;
  DATFile=0;

  //file architecture data
  WORD_SIZE=4;
  DUM_WORDS=1;
  BLOCK_NSUBBLOCKS=21;

  DataSubBlockCounter=0;

  //sub-block headers
  RUNH=211285;
  EVTH=217433;
  LONG=52815;
  EVTE=3397;
  RUNE=3301;
  NOVA=13;
  NPID=805;
  NSLD=817;
  NPRD=841;
  NHMD=821;
  NHSI=865412;

  DataSubBlock = new float[SUBBLOCK_NWORDS];
}


//-------------------------------------------------
//-- OPEN CORSIKA'S SIMULATION FILE
//-------------------------------------------------
int ReadDAT::OpenDATFile(char str[]) 
{
  //assign argument as file path
  FilePath = str ;

  //open input file in binary mode
  DATFile = new fstream;
  DATFile->open(FilePath,fstream::in|fstream::binary);

  //test if file is correctly opened
  if(DATFile->bad())
    return 1 ;

  else
    return 0 ;
}

//-------------------------------------------------
//-- READ A DATA SUB BLOCK FROM FILE
//-------------------------------------------------
char *ReadDAT::ReadNextDataSubBlock()
{
  //controls the beggining of a block
  if(DataSubBlockCounter == 0) JumpDumWords();

  //read new sub-block form file
  //DataSubBlock = new float[SUBBLOCK_NWORDS];
  DATFile->read((char *)(DataSubBlock),WORD_SIZE*SUBBLOCK_NWORDS);
  DataSubBlockCounter++;

  //controls the end of a block
  if(DataSubBlockCounter == BLOCK_NSUBBLOCKS)
    {
      DataSubBlockCounter=0;
      JumpDumWords();
    }
  
  //return sub-block header
  return SubBlockHead(DataSubBlock[0]);
}

//-------------------------------------------------
//-- COPY CURRENT DATA SUBBLOCK'S VALUES
//-------------------------------------------------
float *ReadDAT::CopyCurDataSubBlock()
{
  //if no DataSubBlock in memory return null pointer
  if(DataSubBlock == 0) return 0;
  
  //allocate memory for pointer and copy values hold in memory
  else
    {
      float *ptr = new float[SUBBLOCK_NWORDS];
      for(int i=0; i<SUBBLOCK_NWORDS; i++) ptr[i]=DataSubBlock[i];
      return ptr;
    }
}

//-------------------------------------------------
//-- JUMP DUM WORDS WRITTEN IN FILE
//-------------------------------------------------
void ReadDAT::JumpDumWords()
{
  //read DUM_WORDS from file and discard them
  float *dum = new float[DUM_WORDS];
  DATFile->read((char *)(dum),WORD_SIZE*DUM_WORDS);
  delete []dum;
}

//-------------------------------------------------
//-- RETURN SUBBLOCK HEADER FROM FLOAT VALUE
//-------------------------------------------------
char *ReadDAT::SubBlockHead(float head)
{
  int ihead = (int)(head);
  
  if(ihead == RUNH) return ((char*)"RUNH");
  else if(ihead == EVTH) return ((char*)"EVTH");
  else if(ihead == LONG) return ((char*)"LONG");
  else if(ihead == EVTE) return ((char*)"EVTE");
  else if(ihead == RUNE) return ((char*)"RUNE");
  else if(ihead == NOVA) return ((char*)"NOVA");
  else if(ihead == NPID) return ((char*)"NPID");
  else if(ihead == NHSI) return ((char*)"NHSI");
  else if(ihead == NHMD) return ((char*)"NHMD");
  else if(ihead == NSLD) return ((char*)"NSLD");
  else if(ihead == NPRD) return ((char*)"NPRD");
  else return ((char*)"PART");
}

//-------------------------------------------------
//-- CLOSE CORSIKA's DAT FILE
//-------------------------------------------------
void ReadDAT::CloseDATFile()
{
   DATFile->close();
}

bool ReadDAT::IsTHIN()
{
  return THIN;
}

//-------------------------------------------------
//-- CLASS DESTRUCTOR
//-------------------------------------------------
ReadDAT::~ReadDAT ()
{
  if(DATFile!=0) CloseDATFile();
}
