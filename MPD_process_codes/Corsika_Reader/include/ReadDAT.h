//-------------------------------------------------------------------------------
//-- 
//--  Telescopio de Raios Cosmicos
//--
//--  READ CORSIKA'S SIMULATION FILES CLASS's METHODS DECLARATION
//--
//--  Pedro Silva (pedros@lip.pt)
//--  L.I.P., Laboratorio de Instrumentacao e Fisica Experimental de Particulas
//--
//--  Eva Santos (esantos@fzu.cz)
//--  FZU - Institute of Physics of the Czech Academy of Sciences 
//-------------------------------------------------------------------------------


#ifndef READDAT_H
#define READDAT_H 1

#include <iostream>
#include <fstream>
#include <stdlib.h>

using namespace std;

class ReadDAT 
{
 public:
  ReadDAT(char []);                 //class constructor
  int OpenDATFile(char []);         //open simulation file
  char *ReadNextDataSubBlock();     //read a data sub block
  float *CopyCurDataSubBlock();     //copy data sub-block held private
  void CloseDATFile();              //close simulation file 
  bool IsTHIN();                    //true for THIN option
  ~ReadDAT();                       //class destructor

 private:
  void JumpDumWords();              //jump file's dum words between blocks
  char *SubBlockHead(float );       //return sub-block's header 

 private:
  fstream *DATFile;                 //simulation file
  char *FilePath;                   //path string
  int DataSubBlockCounter;          //sub-block counter
  float *DataSubBlock;              //sub-block data
  int WORD_SIZE;                    //size of a word in bytes
  int DUM_WORDS;                    //number of dum words between blocks
  int BLOCK_NSUBBLOCKS;             //number of sub-blocks in a block
  int SUBBLOCK_NWORDS;              //number of words in a sub-block
  int RUNH,EVTH,LONG,EVTE,RUNE,NOVA,NPID,NHSI,NSLD,NPRD,NHMD;     //sub-block's headers in integer representation
  int NMW ;
  bool THIN;
};

#endif

