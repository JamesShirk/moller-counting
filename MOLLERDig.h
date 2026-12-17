//////////////////////////////////////////////////////////
// This class has been automatically generated on
// Wed Apr  8 11:48:32 2026 by ROOT version 6.32.14
// from TTree T/Digitized GEM output
// found on file: test_moller_1_dig.root
//////////////////////////////////////////////////////////

#ifndef MOLLERDig_h
#define MOLLERDig_h

#include <TROOT.h>
#include <TChain.h>
#include <TFile.h>
#include <TString.h>

#include <iostream>

// Header file for the classes stored in the TTree if any.
#include "vector"

class MOLLERDig {
public :
   TTree          *fChain;   //!pointer to the analyzed TTree or TChain
   Int_t           fCurrent; //!current Tree number in a TChain

// Fixed size dimensions of array or collections stored in the TTree if any.

   // Declaration of leaf types
   Int_t           moller_gem_nstrips;
   std::vector<int>     *moller_gem_module;
   std::vector<int>     *moller_gem_strip;
   std::vector<int>     *moller_gem_adc;
   std::vector<int>     *moller_gem_samp;

   // List of branches
   TBranch        *b_moller_gem_nstrips;   //!
   TBranch        *b_moller_gem_module;   //!
   TBranch        *b_moller_gem_strip;   //!
   TBranch        *b_moller_gem_adc;   //!
   TBranch        *b_moller_gem_samp;   //!

   MOLLERDig(TTree *tree=0);
   virtual ~MOLLERDig();
   virtual Int_t    Cut(Long64_t entry);
   virtual Int_t    GetEntry(Long64_t entry);
   virtual Long64_t LoadTree(Long64_t entry);
   virtual void     Init(TTree *tree);
   virtual void     Loop();
   virtual bool     Notify();
   virtual void     Show(Long64_t entry = -1);
};

#endif

#ifdef MOLLERDig_cxx
MOLLERDig::MOLLERDig(TTree *tree) : fChain(0) 
{
// if parameter tree is not specified (or zero), connect the file
// used to generate this class and read the Tree.
   if (tree == 0) {
      TFile *f = (TFile*)gROOT->GetListOfFiles()->FindObject("test_moller_1_dig.root");
      if (!f || !f->IsOpen()) {
         f = new TFile("test_moller_1_dig.root");
      }
      f->GetObject("T",tree);

   }
   Init(tree);
}

MOLLERDig::~MOLLERDig()
{
   if (!fChain) return;
   delete fChain->GetCurrentFile();
}

Int_t MOLLERDig::GetEntry(Long64_t entry)
{
// Read contents of entry.
   if (!fChain) return 0;
   return fChain->GetEntry(entry);
}
Long64_t MOLLERDig::LoadTree(Long64_t entry)
{
// Set the environment to read one entry
   if (!fChain) return -5;
   Long64_t centry = fChain->LoadTree(entry);
   if (centry < 0) return centry;
   if (fChain->GetTreeNumber() != fCurrent) {
      fCurrent = fChain->GetTreeNumber();
      Notify();
   }
   return centry;
}

void MOLLERDig::Init(TTree *tree)
{
   // The Init() function is called when the selector needs to initialize
   // a new tree or chain. Typically here the branch addresses and branch
   // pointers of the tree will be set.
   // It is normally not necessary to make changes to the generated
   // code, but the routine can be extended by the user if needed.
   // Init() will be called many times when running on PROOF
   // (once per file to be processed).

   // Set object pointer
   moller_gem_module = 0;
   moller_gem_strip = 0;
   moller_gem_adc = 0;
   moller_gem_samp = 0;
   b_moller_gem_nstrips = 0;
   b_moller_gem_module = 0;
   b_moller_gem_strip = 0;
   b_moller_gem_adc = 0;
   b_moller_gem_samp = 0;
   fCurrent = -1;
   // Set branch addresses and branch pointers
   fChain = 0;
   if (!tree) return;
   // Digitizer versions use one of these prefixes for the same five branches.
   const TString prefix = tree->GetBranch("moller.gem.nstrips")
      ? "moller.gem." : "moller.";
   const char* suffixes[] = { "nstrips", "module", "strip", "adc", "samp" };
   for (const char* suffix : suffixes) {
      const TString branch = prefix + suffix;
      if (!tree->GetBranch(branch)) {
         std::cerr << "MOLLERDig: required branch " << branch
                   << " is missing from tree " << tree->GetName() << std::endl;
         return;
      }
   }

   fChain = tree;
   fCurrent = -1;
   fChain->SetMakeClass(1);

   const bool branchesBound =
      fChain->SetBranchAddress((prefix + "nstrips").Data(),
                               &moller_gem_nstrips, &b_moller_gem_nstrips) >= 0 &&
      fChain->SetBranchAddress((prefix + "module").Data(),
                               &moller_gem_module, &b_moller_gem_module) >= 0 &&
      fChain->SetBranchAddress((prefix + "strip").Data(),
                               &moller_gem_strip, &b_moller_gem_strip) >= 0 &&
      fChain->SetBranchAddress((prefix + "adc").Data(),
                               &moller_gem_adc, &b_moller_gem_adc) >= 0 &&
      fChain->SetBranchAddress((prefix + "samp").Data(),
                               &moller_gem_samp, &b_moller_gem_samp) >= 0;
   if (!branchesBound) {
      std::cerr << "MOLLERDig: failed to bind required branches in tree "
                << tree->GetName() << std::endl;
      fChain->ResetBranchAddresses();
      fChain = 0;
      return;
   }
   Notify();
}

bool MOLLERDig::Notify()
{
   // The Notify() function is called when a new file is opened. This
   // can be either for a new TTree in a TChain or when when a new TTree
   // is started when using PROOF. It is normally not necessary to make changes
   // to the generated code, but the routine can be extended by the
   // user if needed. The return value is currently not used.

   return true;
}

void MOLLERDig::Show(Long64_t entry)
{
// Print contents of entry.
// If entry is not specified, print current entry
   if (!fChain) return;
   fChain->Show(entry);
}
Int_t MOLLERDig::Cut(Long64_t entry)
{
// This function may be called from Loop.
// returns  1 if entry is accepted.
// returns -1 otherwise.
   return 1;
}
#endif // #ifdef MOLLERDig_cxx
