#ifndef __SimEvent_h
#define __SimEvent_h

#include "MOLLERDig.h"

class TTree;

class SimEvent {
 public:
  //SimEvent(){};                 // Default constructor, for ROOT I/O
  //Now we want to initialize the ROOT tree the same way 
  //SimEvent(TTree* tree, TString experiment="gmn");//, std::vector<TString> det_list);
  SimEvent(TTree* tree );//, std::vector<TString> det_list);
  
  virtual ~SimEvent(){};
  
  virtual Int_t    GetEntry(Long64_t entry);
  virtual void Clear( const Option_t* opt="" );
  virtual void Print( const Option_t* opt="" ) const;

  ULong64_t RunID;
  ULong64_t EvtID;

  //AJRP: redesign for simplicity/portability/maintainability:

  //We probably don't actually need these getter and setter functions, but it doesn't hurt to have them.
  //void SetExperiment( TString expname ){ fExperiment = expname; }
  //TString GetExperiment() const { return fExperiment; }
  
  
  
  //Auto-generated ROOT Tree classes for each experiment ROOT tree; generated using TTree::MakeClass()
  
  //Later on, any time we want to analyze a g4sbs root file whose format has changed, we can just run TTree::MakeClass on that root file with the appropriate
  //class name, and copy the source and header files into SBS-offline,
  //recompile, and voila: compatibility guaranteed:
  MOLLERDig *Tmol;
  
  ClassDef(SimEvent, 1) // Simulated data for one event
};

#endif
