#include <iostream>
#include "SimEvent.h"
#include "TTree.h"

// ----------------------------------------------- 
// class SimEvent: encapsulation of g4sbs_tree 
//
/*
//_____________________________________________________________________________
SimEvent::SimEvent() : g4sbs_tree()
{
  std::cout << "Initializing SimEvent" << std::endl;
  RunID = EvtID = 0;
  //Weight = 1;
  Clear();
}
*/
//_____________________________________________________________________________
SimEvent::SimEvent(TTree* tree) {
  std::cout << "Initializing SimEvent" << std::endl;
  RunID = EvtID = 0;

  Tmol = new MOLLERDig(tree);
  Clear();
}
//_____________________________________________________________________________
void SimEvent::Clear( const Option_t* opt )
{
  // do nothing...
}

//_____________________________________________________________________________
void SimEvent::Print( const Option_t* opt ) const
{
  //std::cout << RunID << " " << EvtID << " " << ev_sigma*ev_solang << std::endl;
}

//_____________________________________________________________________________
Int_t SimEvent::GetEntry( Long64_t entry )
{
  EvtID = entry;

  //std::cout << "SimEvent::GetEntry(" << entry << "): " << std::endl;
  // Read contents of entry.
  //if (!fChain) return 0;

  //fChain->Print();
  
  //int ret = fChain->GetEntry(entry);

  int ret=-1;
  //switch is not actually capable of taking strings... use a "enum"
  
  ret = Tmol->GetEntry(entry);
  return ret;
}

//-----------------------------------------------------------------------------
ClassImp(SimEvent)

