#include "TChain.h"
#include "TTree.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TMatrixD.h"
#include "TMatrixDSym.h"
#include "TMatrixDSymEigen.h"
#include "TDecompSVD.h"
#include "TVectorD.h"
#include "TVector3.h"
#include "TRotation.h"
#include "TEventList.h"
#include "TCut.h"
#include "TMinuit.h"
#include "TMath.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TTreeFormula.h"
#include "TCanvas.h"

#include <iostream>
#include <fstream>
#include <algorithm>
#include <functional>
#include <map>
#include <vector>

using namespace std;

void NormalizeColumns(TH2D *h) {
  for( int ix = 1; ix <= h->GetNbinsX(); ix++ ) {
    double sum = 0.0;

    for( int iy = 1; iy <= h->GetNbinsY(); iy++ ) {
      sum += h->GetBinContent(ix, iy);
    }

    if( sum <= 0.0 ) continue;

    for( int iy = 1; iy <= h->GetNbinsY(); iy++ ) {
      h->SetBinContent(ix, iy, h->GetBinContent(ix, iy) / sum);
      h->SetBinError(ix, iy, h->GetBinError(ix, iy) / sum);
    }
  }
}

//Helper for variance estimate of fitted parameters
double SafeParErr(const TMatrixD &cov, int ipar)
{
  if( ipar < 0 || ipar >= cov.GetNrows() ) return 0.0;

  double v = cov(ipar, ipar);
  if( !TMath::Finite(v) || v <= 0.0 ) return 0.0;

  return sqrt(v);
}

double SafePull(double dp, double err)
{
  if( err <= 0.0 || !TMath::Finite(err) ) return 0.0;
  return dp / err;
}

//------------------------------------------------------------
// Variable Declarations
//------------------------------------------------------------

double PI = TMath::Pi();

const int MAXTRACKS = 100;
const int MAXHITS = 10000;
const int MAXLAYERS = 100;

//------------- Initialize config parameters -----------------
int nlayers = 4, nmodules = 8;

map<int,int> mod_layer;

map<int,double>
  mod_x0, mod_y0, mod_z0,
  mod_ax, mod_ay, mod_az,
  mod_dx0, mod_dy0, mod_dz0,
  mod_dax, mod_day, mod_daz,
  mod_uangle, mod_vangle,
  mod_Pxu, mod_Pyu, mod_Pxv, mod_Pyv;

map<int,bool> fixmod;

int niter = 1, refmod = 4;
int offsetsonlyflag = 0, rotationsonlyflag = 0;
int fixz = 0, fixax = 0, fixay = 0, fixaz = 0;

long NMAX = 100000;

double sigma_hitpos = 0.15e-3, minchi2change = 2.e-4;
double minposchange = 5.e-6, minanglechange = 5.e-5;
double trackchi2_cut = 1000.0;

TCut globalcut = "";

TString prefix = "bb.uvagem";

//------------ Initialize ROOT tree parameters ----------------
double ntracks;
double besttrack;

double tracknhits[MAXTRACKS];

double xtrack[MAXTRACKS], ytrack[MAXTRACKS], xptrack[MAXTRACKS], yptrack[MAXTRACKS], chi2ndf[MAXTRACKS];

double ngoodhits;

double hit_trackindex[MAXHITS];
double hit_module[MAXHITS];
double hit_ulocal[MAXHITS];
double hit_vlocal[MAXHITS];

double runnum;

// -----------------------------------------------------------
int NTRACKS;

//--------------- For Tout Branches ---------------------------
double Tx, Ty, Txp, Typ;
double Tchi2ndf;

int Tnhits;

double Tuhit[MAXLAYERS], Tvhit[MAXLAYERS], Txhit[MAXLAYERS], Tyhit[MAXLAYERS], Tzhit[MAXLAYERS];

double Turesid[MAXLAYERS], Tvresid[MAXLAYERS];

double Txresid[MAXLAYERS], Tyresid[MAXLAYERS];

int Thitlayer[MAXLAYERS], Thitmodule[MAXLAYERS];

int Trunnum;

//-------------------------------------------------------------

void GEM_align_gCorr( const char *configfilename, const char *outputfilename="newGEMalignment.txt" ){
  
  ifstream configfile(configfilename);
  TChain *C = new TChain("T");

  //======================================================================================
  // CONFIG FILE HANDLING
  //======================================================================================
  
  if( configfile ){
    TString currentline;
    
    while( currentline.ReadLine(configfile) && !currentline.BeginsWith("endlist") ){
      if( !currentline.BeginsWith("#") ){
	C->Add(currentline.Data());
      }
    }

    while( currentline.ReadLine(configfile) && !currentline.BeginsWith("endconfig")){
      if( !currentline.BeginsWith("#") ){
	TObjArray *tokens = currentline.Tokenize(" ");

	int ntokens = tokens->GetEntries();

	if( ntokens >= 2 ){
	  TString skey = ( (TObjString*) (*tokens)[0] )->GetString();
	  
	  if( skey == "prefix" ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    prefix = stemp;
	  }

	  if( skey == "minposchange" ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    minposchange = stemp.Atof();
	  }

	  if( skey == "minanglechange" ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    minanglechange = stemp.Atof();
	  }
	  
	  if( skey == "minchi2change" ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    minchi2change = stemp.Atof();
	  }
	  
	  if( skey == "niter" ){
	    TString sniter =  ( (TObjString*) (*tokens)[1] )->GetString();
	    niter = sniter.Atoi();
	  }
	  
	  if( skey == "nlayers" ){
	    TString snlayers = ( (TObjString*) (*tokens)[1] )->GetString();
	    nlayers = snlayers.Atoi();
	  }


	  if( skey == "offsetsonly" || skey == "positiononly" ){
	    TString sflag = ( (TObjString*) (*tokens)[1] )->GetString();
	    offsetsonlyflag = sflag.Atoi();
	  }

	  if( skey == "rotationsonly" || skey == "angleonly" ){
	    TString sflag = ( (TObjString*) (*tokens)[1] )->GetString();
	    rotationsonlyflag = sflag.Atoi();
	  }
	  
	  if( skey == "nmodules" ){
	    TString snmodules = ( (TObjString*) (*tokens)[1] )->GetString();
	    nmodules = snmodules.Atoi();
	  }


	  if( skey == "refmod" ){
	    TString sflag = ( (TObjString*) (*tokens)[1] )->GetString();
	    refmod = sflag.Atoi();
	  }

	  if( skey == "fixmod" && ntokens >= nmodules + 1 ){
	    for( int i=1; i<ntokens; i++ ){
	      TString stemp = ( (TObjString*) (*tokens)[i] )->GetString();
	      int flagtemp = stemp.Atoi();
	      fixmod[i-1] = (flagtemp != 0 );
	    }
	  }

	  
	   // GEM modules
	  if( skey == "mod_x0" && ntokens >= nmodules + 1 ){
	    for( int i = 1; i <= nmodules; i++ )
	      mod_x0[i-1] = ((TObjString*)(*tokens)[i])->GetString().Atof();
	  }

	  if( skey == "mod_y0" && ntokens >= nmodules + 1 ){
	    for( int i = 1; i <= nmodules; i++ )
	      mod_y0[i-1] = ((TObjString*)(*tokens)[i])->GetString().Atof();
	  }

	  if( skey == "mod_z0" && ntokens >= nmodules + 1 ){
	    for( int i = 1; i <= nmodules; i++ )
	      mod_z0[i-1] = ((TObjString*)(*tokens)[i])->GetString().Atof();
	  }

	  if( skey == "mod_ax" && ntokens >= nmodules + 1 ){
	    for( int i = 1; i <= nmodules; i++ )
	      mod_ax[i-1] = ((TObjString*)(*tokens)[i])->GetString().Atof();
	  }

	  if( skey == "mod_ay" && ntokens >= nmodules + 1 ){
	    for( int i = 1; i <= nmodules; i++ )
	      mod_ay[i-1] = ((TObjString*)(*tokens)[i])->GetString().Atof();
	  }

	  if( skey == "mod_az" && ntokens >= nmodules + 1 ){
	    for( int i = 1; i <= nmodules; i++ )
	      mod_az[i-1] = ((TObjString*)(*tokens)[i])->GetString().Atof();
	  }


	  if( skey == "mod_layer" && ntokens >= nmodules + 1 ){
	    for( int i=1; i<ntokens; i++ ){
	      TString smodlayer = ( (TObjString*) (*tokens)[i] )->GetString();

	      mod_layer[i-1] = smodlayer.Atoi();
	    }  
	  }


	  if( skey == "mod_uangle" && ntokens >= nmodules + 1 ){
	    for( int i=1; i<ntokens; i++ ){
	      TString stemp = ( (TObjString*) (*tokens)[i] )->GetString();
	      mod_uangle[i-1] = stemp.Atof()*PI/180.0;
	      mod_Pxu[i-1] = cos(mod_uangle[i-1]);
	      mod_Pyu[i-1] = sin(mod_uangle[i-1]);
	    }
	  }

	  
	  if( skey == "mod_vangle" && ntokens >= nmodules + 1 ){
	    for( int i=1; i<ntokens; i++ ){
	      TString stemp = ( (TObjString*) (*tokens)[i] )->GetString();
	      mod_vangle[i-1] = stemp.Atof()*PI/180.0;
	      mod_Pxv[i-1] = cos(mod_vangle[i-1]);
	      mod_Pyv[i-1] = sin(mod_vangle[i-1]);
	    }
	  }


	  if( skey == "fixz" && ntokens >= 2 ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    fixz = stemp.Atoi();

	    cout << "setting fixz = " << fixz << endl;
	  }
	      
	  if( skey == "fixax" && ntokens >= 2 ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    fixax = stemp.Atoi();
	  }

	  if( skey == "fixay" && ntokens >= 2 ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    fixay = stemp.Atoi();
	  }

	  if( skey == "fixaz" && ntokens >= 2 ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    fixaz = stemp.Atoi();
	  }

	  if( skey == "sigma" && ntokens >= 2 ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    sigma_hitpos = stemp.Atof();
	  }

	  if( skey == "NMAX" && ntokens >= 2 ){
	    TString stemp = ( (TObjString*) (*tokens)[1] )->GetString();
	    NMAX = stemp.Atoi();
	  }

	  if( skey == "trackchi2cut" && ntokens >= 2 ){
	    TString scut = ( (TObjString*) (*tokens)[1] )->GetString();
	    trackchi2_cut = scut.Atof();
	  }
	  
	}
      }
    }
    while( currentline.ReadLine(configfile) && !currentline.BeginsWith("endcut") ){
      if( !currentline.BeginsWith("#") ){
	globalcut += currentline;
      }
    }
  } else {
    return;
  }

  if( offsetsonlyflag != 0 && rotationsonlyflag != 0 ){
    cout << "nothing to align, quitting..." << endl;
    return;   
  }

  cout << "prefix = " << prefix << endl;
  cout << "nmodules = " << nmodules << endl;
  cout << "alignment mode = "
       << (offsetsonlyflag ? "position only" :
           rotationsonlyflag ? "angle only" : "position and angle")
       << endl;
  
  TTreeFormula *GlobalCut = new TTreeFormula( "GlobalCut", globalcut, C );

  //-------------- Definitions to help setup braches -------------------

  C->SetBranchStatus("*", 0);

  #define ON_BRANCH(name) \
    C->SetBranchStatus(name, 1)

  #define SET_BRANCH(name, address) \
    do { \
      C->SetBranchStatus(name, 1); \
      C->SetBranchAddress(name, address); \
    } while(0)

  #define SET_PREFIX(prefix, leaf, address) \
    do { \
      TString bname; \
      bname.Form("%s.%s", prefix.Data(), leaf); \
      C->SetBranchStatus(bname.Data(), 1); \
      C->SetBranchAddress(bname.Data(), address); \
    } while(0)

  SET_PREFIX(prefix, "track.ntrack", &ntracks);
  SET_PREFIX(prefix, "track.besttrack", &besttrack);
  SET_PREFIX(prefix, "track.nhits", tracknhits);
  SET_PREFIX(prefix, "track.x", xtrack);
  SET_PREFIX(prefix, "track.y", ytrack);
  SET_PREFIX(prefix, "track.xp", xptrack);
  SET_PREFIX(prefix, "track.yp", yptrack);
  SET_PREFIX(prefix, "track.chi2ndf", chi2ndf);
  SET_PREFIX(prefix, "hit.ngoodhits", &ngoodhits);
  SET_PREFIX(prefix, "hit.trackindex", hit_trackindex);
  SET_PREFIX(prefix, "hit.module", hit_module);
  SET_PREFIX(prefix, "hit.u", hit_ulocal);
  SET_PREFIX(prefix, "hit.v", hit_vlocal);


  #undef ON_BRANCH
  #undef SET_BRANCH
  #undef SET_PREFIX

  TString outrootfileprefix = outputfilename;
  outrootfileprefix.ReplaceAll(".txt","");
  
  TString rootprefix = prefix;
  rootprefix.ReplaceAll(".","_");

  TString outrootfilename;
  outrootfilename.Form("%s_%s.root",outrootfileprefix.Data(), rootprefix.Data() );

  TFile *fout = new TFile( outrootfilename.Data(), "RECREATE" );
  TTree *Tout = new TTree("Tout", "GEM alignment results");

  //--------------------------------------------------------------------------------------------
  // Initialize Histograms
  //--------------------------------------------------------------------------------------------
  const int nbins_resid = 200;
  const double resid_min_mm = -2.0;
  const double resid_max_mm =  2.0;

  TH2D *h2_xresid = new TH2D(
    "h2_xresid",
    "GEM x residual vs module;module;x residual [mm]",
    nmodules, -0.5, nmodules - 0.5,
    nbins_resid, resid_min_mm, resid_max_mm
  );

  TH2D *h2_yresid = new TH2D(
    "h2_yresid",
    "GEM y residual vs module;module;y residual [mm]",
    nmodules, -0.5, nmodules - 0.5,
    nbins_resid, resid_min_mm, resid_max_mm
  );


  Tout->Branch( "runnum", &Trunnum, "runnum/I" );

  Tout->Branch( "x", &Tx, "x/D" );
  Tout->Branch( "y", &Ty, "y/D" );
  Tout->Branch( "xp", &Txp, "xp/D" );
  Tout->Branch( "yp", &Typ, "yp/D" );
  Tout->Branch( "chi2ndf", &Tchi2ndf, "chi2ndf/D" );
  Tout->Branch( "nhits", &Tnhits, "nhits/I" );

  Tout->Branch( "uhit", Tuhit, "uhit[nhits]/D" );
  Tout->Branch( "vhit", Tvhit, "vhit[nhits]/D" );
  Tout->Branch( "xhit", Txhit, "xhit[nhits]/D" );
  Tout->Branch( "yhit", Tyhit, "yhit[nhits]/D" );
  Tout->Branch( "zhit", Tzhit, "zhit[nhits]/D" );
  Tout->Branch( "uresid", Turesid, "uresid[nhits]/D" );
  Tout->Branch( "vresid", Tvresid, "vresid[nhits]/D" );
  Tout->Branch( "xresid", Txresid, "xresid[nhits]/D" );
  Tout->Branch( "yresid", Tyresid, "yresid[nhits]/D" );
  Tout->Branch( "hitlayer", Thitlayer, "hitlayer[nhits]/I" );
  Tout->Branch( "hitmodule", Thitmodule, "hitmodule[nhits]/I" );


  Tout->Branch( "chi2ndf", &Tchi2ndf, "chi2ndf/D" );

  cout << "Alignment starting solution: " << endl;
  for( map<int,double>::iterator imod=mod_x0.begin(); imod!=mod_x0.end(); ++imod ){
    int module = imod->first;
    cout << "GEM Module " << module << ": (x0,y0,z0,ax,ay,az)=("
	 << mod_x0[module] << ", " << mod_y0[module] << ", " << mod_z0[module] << ", "
	 << mod_ax[module] << ", " << mod_ay[module] << ", " << mod_az[module] << ")" << endl;
  }

  cout<< " " << endl;


  double oldchi2cut = trackchi2_cut;
  double maxresid = 0.75e-3; 
  double ndf_max = 2.0*nlayers-4;
  double minchi2cut = 1.0;
  double meanchi2 = 10000.0;
  double oldmeanchi2 = meanchi2;
  double maxposchange=1e9, maxanglechange=1e9;
  double oldmaxposchange = maxposchange;
  double oldmaxanglechange = maxanglechange;
  long nevent=0;

  //==============================================================================================
  // ALIGNMENT ITERATIONS
  //==============================================================================================
  for( int iter=0; iter<=niter; iter++ ) {

    cout << "starting iteration " << iter << ", maxpos change = " << maxposchange
	 << ", max angle change = " << maxanglechange << ", meanchi2/old mean chi2 = "
	 << meanchi2/oldmeanchi2 << endl;
 
    if( iter > 0 && fabs( 1. - meanchi2/oldmeanchi2 ) <= minchi2change ) niter = iter;
    if( fabs(maxposchange) < minposchange && fabs(maxanglechange) < minanglechange ) niter = iter;

    if( meanchi2/oldmeanchi2 > 1.0 ) niter = iter;

    nevent = 0;

    vector<int> activePar;
    if( rotationsonlyflag != 0 ){
      activePar = {3, 4, 5};
    } else if( offsetsonlyflag != 0 ){
      activePar = {0, 1, 2};
    } else {
      activePar = {0, 1, 2, 3, 4, 5};
    }
    const int nparPerModule = activePar.size();
    int nparam = 0;
    int nfreemodules = 0;
    vector<int> freemodlist;
    map<int,int> freemodindex;



    for( int imod = 0; imod < nmodules; imod++ ) {
      if( !fixmod[imod] ){
		nparam += nparPerModule;

	freemodlist.push_back( imod );
	freemodindex[imod] = nfreemodules;
	nfreemodules++;

      }
    }


    // Millepede Matrices
    TMatrixD Cg_track(nparam, nparam);  // global-global
    TMatrixD H_track(nparam, 4);        // global-local
    TMatrixD Cl_track(4, 4);            // local-local

    TVectorD bg_track(nparam);          // global RHS
    TVectorD bl_track(4);               // local RHS

    Cg_track.Zero();
    H_track.Zero();
    Cl_track.Zero();
    bg_track.Zero();
    bl_track.Zero();

    const double w = 1.0 / ( sigma_hitpos * sigma_hitpos );

    if( nparam == 0 ) {
      cout << "All modules fixed, nothing to align... quitting" << endl;
      break;
    }

    cout << "nparams= " << nparam << endl;

    TMatrixD M(nparam,nparam);
    TVectorD b(nparam);
    for( int ipar=0; ipar<nparam; ipar++ ){
    for( int jpar=0; jpar<nparam; jpar++ ){
	M(ipar,jpar) = 0.0;
      }
      b(ipar) = 0.0;
    }

    std::vector<double> ngoodhitsmod(nmodules, 0.0);

    std::vector<int> ntracksmod(nmodules, 0);

    //===================================================================================
    // GO THROUGH THE ENTRIES PER EACH ITERATION
    //===================================================================================

    cout << "Starting linearized alignment procedure, iteration = " << iter
	 << ", chi2/dof cut = " << trackchi2_cut
	 << ", mean chi2 = " << meanchi2 << ", old mean chi2 = " << oldmeanchi2 << endl;
    
    if( iter == niter ){ //only fill these arrays on the last iteration:
      NTRACKS = 0;
    }

    double trackchi2_sum = 0.0;
    double ntracks_passed = 0.0;
    double resid_sum = 0.0;
    double nhits_sum = 0.0;

    int treenum = -1;
    int oldtreenum = -1;

    //====================================
    // LETS GO THROUGH THE EVENTS IN TREES
    //====================================
    while( C->GetEntry( nevent++ )) {

      treenum = C->GetTreeNumber();
      if( nevent == 1 || treenum != oldtreenum ){
	GlobalCut->UpdateFormulaLeaves();
	oldtreenum = treenum;
      }
      
      if( nevent % 50000 == 0 ){
       cout << "ITERATION: " << iter << " | TREE NUMBER: " << treenum << " | NEVENT: " << nevent << endl;
      }

      bool passed_global = GlobalCut->EvalInstance(0) != 0;

      int itrack=int(besttrack);
      int nhits_included = 0;

      Trunnum = int(runnum);
      
      if ( passed_global ) {

	//cout << "passed global cut" << endl;

	double trackchi2 = 0.0;

	//double trackchi2 = 0.0;
        //int NHITS = int(ngoodhits);
	int nhitsonbesttrack = int ( tracknhits[itrack] );
	int NHITS = nhitsonbesttrack;
	// cout << "NHITS :" << NHITS << endl;
	// cout << "ngoodhits :" << ngoodhits << endl;
	// cout << "nhitsonbest :" << nhitsonbesttrack << endl;

	double xtrack;
	double ytrack;
	double xptrack;
	double yptrack;
  
        std::vector<int> track_has_module(nmodules, 0);

	if ( iter < 0 ) {

	  double skip = 0.0;

	} else {
	  // ON ALL SUBSEQUENT ITERATIONS, WE RE-FIT THE TRACKS USING UPDATED ALIGNMENT PARAMETERS,
	  // OR INITIAL ONES FROM THE CONFIG FILE
	  double sumX=0.0, sumY = 0.0, sumZ = 0.0, sumXZ = 0.0, sumYZ = 0.0, sumZ2 = 0.0, sumweights=0.0;
	  TMatrixD Alin(4,4);
	  TVectorD blin(4);

	  //------------------------------------------------------------------------------------------
	  // Loop over GEM hits
	  //------------------------------------------------------------------------------------------
	 for( int ihit=0; ihit<NHITS; ihit++ ){
	      int tridx = int( hit_trackindex[ihit] );
	      if( tridx == itrack ){
		
		int module = int( hit_module[ihit] );

		double ulocal = hit_ulocal[ihit]; //"U" local: generalized "X"
		double vlocal = hit_vlocal[ihit]; //"V" local: generalized "Y"

		//cos( alphau) * sin(alphav) - sin(alphau)*cos(alphav) = 1 for alphau = 0, alphav = 90
		//(sin(alphav)*U - sin(alphau)*V)/det = U = X for alphau = 0, alphav = 90
		//(cos(alphau)*V - cos(alphav)*U)/det = V = Y for alphau = 0, alphav = 90
		double det = mod_Pxu[module]*mod_Pyv[module] - mod_Pyu[module]*mod_Pxv[module]; 
		double xlocal = (mod_Pyv[module]*ulocal - mod_Pyu[module]*vlocal)/det; 
		double ylocal = (mod_Pxu[module]*vlocal - mod_Pxv[module]*ulocal)/det; 

		TVector3 hitpos_local(xlocal,ylocal,0);
		TRotation R_FT;
		R_FT.RotateX( mod_ax[module] );
		R_FT.RotateY( mod_ay[module] );
		R_FT.RotateZ( mod_az[module] );

		TVector3 modcenter_global( mod_x0[module], mod_y0[module], mod_z0[module] );
		TVector3 hitpos_global = modcenter_global + R_FT*hitpos_local;

		double weight = pow(sigma_hitpos,-2);

	      	// cout << "GEM hit: module = " << module
                // << " z0 = " << mod_z0[module]
                // << " hit global z = " << hitpos_global.Z()
                // << endl;

		sumweights += weight;
		sumX += hitpos_global.X()*weight;
		sumY += hitpos_global.Y()*weight;
		sumZ += hitpos_global.Z()*weight;
		sumXZ += hitpos_global.X()*hitpos_global.Z()*weight;
		sumYZ += hitpos_global.Y()*hitpos_global.Z()*weight;
		sumZ2 += pow(hitpos_global.Z(),2)*weight;

		//cout << "module: " << module << " x= " << hitpos_global.X() << " y= " << hitpos_global.Y() << " z= " << hitpos_global.Z() << endl; 
		nhits_included++;
	      }
	  }
	  //------------------------------------------------------------------------------------------

	  // cout << "sumweights = " << sumweights << endl;
	  // cout << "sumX       = " << sumX << endl;
	  // cout << "sumY       = " << sumY << endl;
	  // cout << "sumZ       = " << sumZ << endl;
	  // cout << "sumXZ      = " << sumXZ << endl;
	  // cout << "sumYZ      = " << sumYZ << endl;
	  // cout << "sumZ2      = " << sumZ2 << endl;

	  Alin(0,0) = sumweights;
	  Alin(0,1) = Alin(1,0) = sumZ;
	  Alin(1,1) = sumZ2;
	  Alin(0,2) = Alin(2,0) = Alin(0,3) = Alin(3,0) = 0.0;
	  Alin(1,2) = Alin(2,1) = Alin(1,3) = Alin(3,1) = 0.0;

	  Alin(2,2) = sumweights;
	  Alin(2,3) = Alin(3,2) = sumZ;
	  Alin(3,3) = sumZ2;

	  blin(0) = sumX;
	  blin(1) = sumXZ;
	  blin(2) = sumY;
	  blin(3) = sumYZ;

	  //====================================================================================================
	  //CHECK IF THE MATRIX IS GOOD BEFORE INVERTING
	  //====================================================================================================
	  // double detAlin = Alin.Determinant();

	  // if (TMath::Abs(detAlin) < 1e-25 || TMath::IsNaN(detAlin)) {
	  //     std::cout << "\n--- EVENT " << nevent << " DIAGNOSTIC ---" << std::endl;
	  //     std::cout << "nhits_included: " << nhits_included << std::endl;
	  //     std::cout << "Determinant: " << detAlin << std::endl;

	  //     // This prints the 4x4 matrix values to the terminal
	  //     std::cout << "Matrix Alin contents:" << std::endl;
	  //     Alin.Print(); 

	  //     // Also print the RHS vector for completeness
	  //     std::cout << "Vector blin contents:" << std::endl;
	  //     blin.Print();

	  //     std::cout << "----------------------------------\n" << std::endl;

	  //     // Skip this event to prevent the "singular matrix" crash
	  //     continue; 
	  // }

	  // if (TMath::Abs(detAlin) < 1e-25 || TMath::IsNaN(detAlin)) {
	  //     // If Alin is singular, this track cannot be reconstructed.
	  //     // Skipping it here prevents the crash during Alin.Invert().
	  // continue; 
	  // }
	  //=====================================================================================================

	  //Invert	  
	  Alin.Invert();
	  TVectorD LinFit = Alin * blin;
	  double denom = (sumZ2*sumweights - pow(sumZ,2));

	  double xptrack_hitsonly = (sumweights*sumXZ - sumX*sumZ)/denom;
	  double yptrack_hitsonly = (sumweights*sumYZ - sumY*sumZ)/denom;
	  double xtrack_hitsonly = (sumZ2*sumX - sumZ*sumXZ)/denom;
	  double ytrack_hitsonly = (sumZ2*sumY - sumZ*sumYZ)/denom;

		  xtrack = LinFit(0);
		  xptrack = LinFit(1);
		  ytrack = LinFit(2);
		  yptrack = LinFit(3);


	} // NHITS LOOP

	  Tx = xtrack;
	  Ty = ytrack;
	  Txp = xptrack;
	  Typ = yptrack;
	  Tnhits = nhitsonbesttrack;

	 //------------------------------------------------------------------------------------------
         // Loop over GEM hits for residuals
	 //------------------------------------------------------------------------------------------
	 for( int ihit=0; ihit<NHITS; ihit++ ) {
	 int tridx = int( hit_trackindex[ihit] );
	 if( tridx == itrack ) {

	   int module = int( hit_module[ihit] );

     if( module >= 0 && module < nmodules ){
       track_has_module[module] = 1;
     }
	   double ulocal = hit_ulocal[ihit];
	   double vlocal = hit_vlocal[ihit];

	   double det = mod_Pxu[module]*mod_Pyv[module] - mod_Pyu[module]*mod_Pxv[module];
	   double xlocal = (mod_Pyv[module]*ulocal - mod_Pyu[module]*vlocal)/det;
	   double ylocal = (mod_Pxu[module]*vlocal - mod_Pxv[module]*ulocal)/det;

	   TVector3 hitpos_local(xlocal, ylocal, 0);
	   TRotation R_FT;
	   R_FT.RotateX( mod_ax[module] );
	   R_FT.RotateY( mod_ay[module] );
	   R_FT.RotateZ( mod_az[module] );

	   TRotation Rinv_FT = R_FT;
	   Rinv_FT.Invert();

	   TVector3 modcenter_global( mod_x0[module], mod_y0[module], mod_z0[module] );
	   TVector3 hitpos_global = modcenter_global + R_FT*hitpos_local;

	   trackchi2 += ( pow( hitpos_global.X() - (xtrack + xptrack*hitpos_global.Z()), 2 ) +
			  pow( hitpos_global.Y() - (ytrack + yptrack*hitpos_global.Z()), 2 ) )*pow(sigma_hitpos,-2);

	   TVector3 trackpos_global( xtrack + xptrack*hitpos_global.Z(), ytrack + yptrack*hitpos_global.Z(), hitpos_global.Z() );
	   TVector3 trackpos_local = Rinv_FT * ( trackpos_global - modcenter_global );

	   double utrack = trackpos_local.X()*mod_Pxu[module] + trackpos_local.Y()*mod_Pyu[module];
	   double vtrack = trackpos_local.X()*mod_Pxv[module] + trackpos_local.Y()*mod_Pyv[module];

	   Tuhit[ihit] = ulocal;
	   Tvhit[ihit] = vlocal;
	   Txhit[ihit] = hitpos_global.X();
	   Tyhit[ihit] = hitpos_global.Y();
	   Tzhit[ihit] = hitpos_global.Z();
	   Txresid[ihit] = hitpos_global.X() - (xtrack + xptrack*hitpos_global.Z());
	   Tyresid[ihit] = hitpos_global.Y() - (ytrack + yptrack*hitpos_global.Z());
	   Turesid[ihit] = ulocal - utrack;
	   Tvresid[ihit] = vlocal - vtrack;
	   Thitlayer[ihit] = mod_layer[module];
	   Thitmodule[ihit] = module;
     Tchi2ndf = trackchi2;

	   h2_xresid->Fill(module, 1.0e3 * Txresid[ihit]);
  	 h2_yresid->Fill(module, 1.0e3 * Tyresid[ihit]);

	   nhits_included++;

	 }
       }


		      double dof = double( 2*tracknhits[itrack] - 4 );
	      trackchi2 /= dof;
	Tchi2ndf = trackchi2;

	if( trackchi2 > trackchi2_cut ) continue;

	Cg_track.Zero();
	H_track.Zero();
	Cl_track.Zero();
	bg_track.Zero();
	bl_track.Zero();

	if( iter == niter ) {
	  Tout->Fill();
	}

	//Count tracks through modules
	for( int imod = 0; imod < nmodules; imod++ ){
	  ntracksmod[imod] += track_has_module[imod];
	}


	//------------------------------------------------------------------------------------------------------------------------
	// Fill Millipede Matrices per track 
	//-----------------------------------------------------------------------------------------------------------------------

	//GEM loop
		for( int ihit = 0; ihit < NHITS; ihit++ ) {

	  int tridx = int ( hit_trackindex[ihit] );

	  if( tridx != itrack ) continue;

	  int module = int( hit_module[ihit] );

	  double ulocal = hit_ulocal[ihit];
	  double vlocal = hit_vlocal[ihit];

	  double det = mod_Pxu[module]*mod_Pyv[module] - mod_Pyu[module]*mod_Pxv[module];
	  double xlocal = (mod_Pyv[module]*ulocal - mod_Pyu[module]*vlocal)/det;
	  double ylocal = (mod_Pxu[module]*vlocal - mod_Pxv[module]*ulocal)/det;

	  TVector3 hitpos_local(xlocal, ylocal, 0);
	  TRotation R_FT;
	  R_FT.RotateX( mod_ax[module] );
	  R_FT.RotateY( mod_ay[module] );
	  R_FT.RotateZ( mod_az[module] );

	  TVector3 modcenter_global( mod_x0[module], mod_y0[module], mod_z0[module] );
	  TVector3 hitpos_global = modcenter_global + R_FT*hitpos_local;

	  // Residuals in global x and y
	  double resX = hitpos_global.X() - (xtrack + xptrack * hitpos_global.Z());
	  double resY = hitpos_global.Y() - (ytrack + yptrack * hitpos_global.Z());

	  // Local Derivatives
	  TVectorD Lx(4);
	  TVectorD Ly(4);

	  Lx(0) = -1.0; Lx(1) = -hitpos_global.Z(); Lx(2) = 0.0; Lx(3) = 0.0;
	  Ly(0) = 0.0; Ly(1) = 0.0; Ly(2) = -1.0; Ly(3) = -hitpos_global.Z();

	  // Global derivatives vectors
	  // one entry for every alignment parameter of every free module

	  TVectorD Gx(nparam);
	  TVectorD Gy(nparam);

	  Gx.Zero(); Gy.Zero();

	  if( !fixmod[module] ) {

	    int imod_free = freemodindex[module];
	    int iglobal = nparPerModule * imod_free;

            double drx[6] = { 1.0, 0.0, -xptrack, -xptrack * ylocal, xptrack * xlocal, -ylocal };
	    double dry[6] = { 0.0, 1.0, -yptrack, -yptrack * ylocal, yptrack * xlocal, xlocal };

		    for( int ipar = 0; ipar < nparPerModule; ipar++ ){
		      const int physicalPar = activePar[ipar];
	              Gx(iglobal + ipar) = drx[physicalPar];
	              Gy(iglobal + ipar) = dry[physicalPar];
	            }
	  }

	  // Add x-residual row
	  for( int a = 0; a < nparam; a++ ) {

	    bg_track(a) += w * resX * Gx(a);

	    for ( int bpar = 0; bpar < nparam; bpar++ ) {
	      Cg_track( a, bpar ) += w * Gx(a) * Gx(bpar);
	    }

	    for ( int q = 0; q < 4; q++ ) {
	      H_track( a, q ) += w * Gx(a) * Lx(q);
	    }
	  }

	  // Local contribution from X residual:
	  for( int q = 0; q < 4; q++ ){

	    bl_track(q) += w * resX * Lx(q);

	    for( int s = 0; s < 4; s++ ){
	      Cl_track(q,s) += w * Lx(q) * Lx(s);
	    }
	  }

	  // Add y-residual row
	  for( int a = 0; a < nparam; a++ ){

	    bg_track(a) += w * resY * Gy(a);

	    for( int bpar = 0; bpar < nparam; bpar++ ){
	      Cg_track(a,bpar) += w * Gy(a) * Gy(bpar);
	    }

	    for( int q = 0; q < 4; q++ ){
	      H_track(a,q) += w * Gy(a) * Ly(q);
	    }
	  }

	  for( int q = 0; q < 4; q++ ){

	    bl_track(q) += w * resY * Ly(q);

	    for( int s = 0; s < 4; s++ ){
	      Cl_track(q,s) += w * Ly(q) * Ly(s);
	    }
	  }
	}


    	// Now we should have one complete contribution from this GEM track.
      TDecompSVD local_svd(Cl_track);

      Bool_t local_ok = false;
      TMatrixD Vlocal = local_svd.Invert(local_ok);

      if( !local_ok ){ continue; }

      TMatrixD Htranspose(TMatrixD::kTransposed, H_track);

      TMatrixD HV = H_track * Vlocal;

      TMatrixD Mtrack = Cg_track - HV * Htranspose;

      TVectorD btrack = bg_track - HV * bl_track;

      M += Mtrack;
      b += btrack;

      // Chi2 update
      trackchi2_sum += trackchi2;
            ntracks_passed += 1.0;

      } // Loop through tracks
    }

    
    // Solution - Good Luck!
    TDecompSVD global_svd(M);

    TVectorD sing = global_svd.GetSig();

    double smax = sing(0);
    double smin = sing(sing.GetNrows() - 1);

    cout << "Global SVD:"
         << " smax = " << smax
         << " smin = " << smin
         << " condition = " << smax / smin
         << endl;

    Bool_t global_ok = false;

    TVectorD minus_b = b;
    minus_b *= -1;
    
    TVectorD dp = global_svd.Solve(minus_b, global_ok);

    if( !global_ok ){
      cout << "Global Millepede matrix could not be solved." << endl;
      return;
    }

    //Covariance matrix:
    Bool_t cov_ok = false;
    TMatrixD CovGlobal = global_svd.Invert(cov_ok);

    if( !cov_ok ) {
      cout << "Covariance matrix inversion failed." << endl;
      return;
    }

    // Global correlation coefficient for each fitted parameter:
    // rho_j = sqrt(1 - 1 / (CovGlobal_jj * M_jj)).
    TH1D *hGlobalCorr = new TH1D(
      Form("hGlobalCorr_iter%d", iter),
      Form("Global correlation coefficients, iteration %d;Global parameter index j;#rho_{j}", iter),
      nparam, -0.5, nparam - 0.5);

    TH1D *hGlobalCorrDistribution = new TH1D(
      Form("hGlobalCorrDistribution_iter%d", iter),
      Form("Distribution of global correlation coefficients, iteration %d;#rho_{j};Number of parameters", iter),
      100, 0.0, 1.0);

    for( int j = 0; j < nparam; j++ ) {
      const double product = CovGlobal(j,j) * M(j,j);
      double rho = 0.0;

      if( TMath::Finite(product) && product > 0.0 ) {
        const double rho2 = 1.0 - 1.0 / product;
        rho = sqrt(std::max(0.0, std::min(1.0, rho2)));
      }

      hGlobalCorr->SetBinContent(j + 1, rho);
      hGlobalCorrDistribution->Fill(rho);

      cout << "Parameter " << j
           << ": global correlation coefficient = " << rho << endl;
    }

    const char *parNames[6] = {"dx", "dy", "dz", "dax", "day", "daz"};
    int jlabel = 0;

    for( const int module : freemodlist ) {
      for( int ipar = 0; ipar < nparPerModule; ipar++ ) {
        hGlobalCorr->GetXaxis()->SetBinLabel(
          jlabel + 1, Form("GEM%d_%s", module, parNames[activePar[ipar]]));
        jlabel++;
      }
    }


    // Store one six-parameter correlation histogram per free module.
    // Keep hGlobalCorr as the combined machine-readable histogram too.
    vector<TH1D*> hModuleCorr;

    auto DrawModuleCorrelations = [&](const char *detector,
                                      const int module,
                                      const int firstGlobal) {
      TH1D *hModule = new TH1D(
        Form("hGlobalCorr_%s_module%d_iter%d", detector, module, iter),
        Form("%s module %d global correlations, iteration %d;Parameter;#rho_{j}",
             detector, module, iter),
        nparPerModule, 0.5, nparPerModule + 0.5);

      for( int ipar = 0; ipar < nparPerModule; ipar++ ) {
        hModule->SetBinContent(
          ipar + 1, hGlobalCorr->GetBinContent(firstGlobal + ipar + 1));
        hModule->GetXaxis()->SetBinLabel(ipar + 1, parNames[activePar[ipar]]);
      }

      hModule->SetMinimum(0.0);
      hModule->SetMaximum(1.05);
      hModule->SetFillColor(kAzure - 9);
      hModule->SetLineColor(kBlue + 2);
      hModule->GetXaxis()->SetLabelSize(0.045);

      hModuleCorr.push_back(hModule);
    };

    for( const int module : freemodlist ) {
      DrawModuleCorrelations(
        "GEM", module, nparPerModule * freemodindex[module]);
    }


    // Eigenvalue spectrum of the symmetrized global normal matrix.
    TMatrixDSym MSymmetric(nparam);
    for( int i = 0; i < nparam; i++ ) {
      for( int j = 0; j < nparam; j++ ) {
        MSymmetric(i,j) = 0.5 * (M(i,j) + M(j,i));
      }
    }

    TMatrixDSymEigen eigenSolver(MSymmetric);
    TVectorD eigenvalues = eigenSolver.GetEigenValues();
    vector<double> sortedEigenvalues(nparam);

    for( int i = 0; i < nparam; i++ ) {
      sortedEigenvalues[i] = eigenvalues(i);
    }

    sort(sortedEigenvalues.begin(), sortedEigenvalues.end(), greater<double>());

    TH1D *hEigenvalues = new TH1D(
      Form("hEigenvalues_iter%d", iter),
      Form("Global normal-matrix eigenvalue spectrum, iteration %d;Eigenvalue index;Eigenvalue", iter),
      nparam, 0.5, nparam + 0.5);

    for( int i = 0; i < nparam; i++ ) {
      // Keep the signed value so negative eigenvalues remain visible.
      hEigenvalues->SetBinContent(i + 1, sortedEigenvalues[i]);
      cout << "Eigenvalue " << i << " = " << sortedEigenvalues[i] << endl;
    }

    hEigenvalues->SetMarkerStyle(20);
    hEigenvalues->SetLineColor(kBlue + 1);

    TFile diagnosticsFile(
      Form("AlignmentDiagnostics_iter%d.root", iter), "RECREATE");
    hGlobalCorr->Write();
    hGlobalCorrDistribution->Write();
    for( TH1D *hModule : hModuleCorr ) hModule->Write();
    hEigenvalues->Write();
    diagnosticsFile.Close();

    cout << "\n====================================================" << endl;
    cout << " Millepede alignment corrections, iteration " << iter << endl;
    cout << "====================================================" << endl;

    cout << "\nTracks considered per GEM module, iteration " << iter << ":" << endl;
    for( int imod = 0; imod < nmodules; imod++ ){
      cout << "  GEM module " << imod << ": " << ntracksmod[imod] << endl;
    }


    cout << "\n--- GEM module corrections ---" << endl;

    for( int module = 0; module < nmodules; module++ ){

      if( fixmod[module] ) continue;

      int imod_free = freemodindex[module];
      int iglobal = nparPerModule * imod_free;

      double correction[6] = {0, 0, 0, 0, 0, 0};
      double error[6] = {0, 0, 0, 0, 0, 0};
      for( int ipar = 0; ipar < nparPerModule; ipar++ ){
        const int physicalPar = activePar[ipar];
        correction[physicalPar] = dp(iglobal + ipar);
        error[physicalPar] = SafeParErr(CovGlobal, iglobal + ipar);
      }

      double dx = correction[0], dy = correction[1], dz = correction[2];
      double dax = correction[3], day = correction[4], daz = correction[5];
      double edx = error[0], edy = error[1], edz = error[2];
      double edax = error[3], eday = error[4], edaz = error[5];

      double chi2scale = sqrt(std::max(meanchi2, 1.0));

      double sedx  = edx  * chi2scale;
      double sedy  = edy  * chi2scale;
      double sedz  = edz  * chi2scale;
      double sedax = edax * chi2scale;
      double seday = eday * chi2scale;
      double sedaz = edaz * chi2scale;

      cout << "GEM module " << module
           << "  dX = " << dx  * 1.0e3 << " mm"
           << "  dY = " << dy  * 1.0e3 << " mm"
           << "  dZ = " << dz  * 1.0e3 << " mm"
           << "  dAx = " << dax * 180.0/PI << " deg"
           << "  dAy = " << day * 180.0/PI << " deg"
           << "  dAz = " << daz * 180.0/PI << " deg"
           << endl;

      cout << "           scaled errors:"
           << " eX = " << sedx  * 1.0e3 << " mm"
           << " eY = " << sedy  * 1.0e3 << " mm"
           << " eZ = " << sedz  * 1.0e3 << " mm"
           << " eAx = " << sedax * 180.0/PI << " deg"
           << " eAy = " << seday * 180.0/PI << " deg"
           << " eAz = " << sedaz * 180.0/PI << " deg"
           << endl;

      cout << "           scaled pulls:"
           << " X = " << SafePull(dx, sedx)
           << " Y = " << SafePull(dy, sedy)
           << " Z = " << SafePull(dz, sedz)
           << " Ax = " << SafePull(dax, sedax)
           << " Ay = " << SafePull(day, seday)
           << " Az = " << SafePull(daz, sedaz)
           << endl;

    }


    maxposchange = 0.0;
    maxanglechange = 0.0;

    //-----------------------------------------------------------------------------
    // Update Alignment Parameters
    //-----------------------------------------------------------------------------
    map<int,double> prev_x0 = mod_x0;
    map<int,double> prev_y0 = mod_y0;
    map<int,double> prev_z0 = mod_z0;
    map<int,double> prev_ax = mod_ax;
    map<int,double> prev_ay = mod_ay;
    map<int,double> prev_az = mod_az;


    // Update GEM parameters
    for( int module=0; module<nmodules; module++ ){

      if( freemodindex.find(module) != freemodindex.end() ){

	         int modidx = freemodindex[module];
	         int iglobal = nparPerModule * modidx;

	         double correction[6] = {0, 0, 0, 0, 0, 0};
	         for( int ipar = 0; ipar < nparPerModule; ipar++ ){
	           correction[activePar[ipar]] = dp(iglobal + ipar);
	         }
	         double dx = correction[0], dy = correction[1], dz = correction[2];
	         double dax = correction[3], day = correction[4], daz = correction[5];

         mod_x0[module] += dx;
         mod_y0[module] += dy;
         mod_z0[module] += dz;

         mod_ax[module] += dax;
         mod_ay[module] += day;
         mod_az[module] += daz;

         maxposchange = max(maxposchange, fabs(dx));
         maxposchange = max(maxposchange, fabs(dy));
         maxposchange = max(maxposchange, fabs(dz));

         maxanglechange = max(maxanglechange, fabs(dax));
         maxanglechange = max(maxanglechange, fabs(day));
         maxanglechange = max(maxanglechange, fabs(daz));
      }
    }


        cout << "\nITERATION " << iter
         << ": max position correction = "
         << maxposchange * 1.0e3 << " mm"
         << ", max angle correction = "
         << maxanglechange * 180.0 / PI << " deg"
         << endl;

        // ---------------------------------------------------------------
        // Chi2 update
        // ---------------------------------------------------------------

        oldmeanchi2 = meanchi2;
        meanchi2 = trackchi2_sum / ntracks_passed;

        oldchi2cut = trackchi2_cut;
        trackchi2_cut = std::max(minchi2cut,5.0*meanchi2);
        cout << endl << "NUMBER OF TRACKS PASSING CHI2 CUT  = " << ntracks_passed << endl << endl;


  } // ITERATION LOOP

  //-------------------------------------------------------------------------------------------------
  // Write output database files
  //-------------------------------------------------------------------------------------------------
    ofstream outfile(outputfilename);

  TString dbfilename;
  dbfilename.Form("db_align_%s.dat", prefix.Data());
  dbfilename.ReplaceAll(".", "_");


  ofstream outfile_DB(dbfilename.Data());

  TString x0line = "mod_x0 ", y0line = "mod_y0 ", z0line = "mod_z0 ";
  TString axline = "mod_ax ", ayline = "mod_ay ", azline = "mod_az ";

  for( int module = 0; module < nmodules; module++ ){
    TString stemp;

    stemp.Form(" %15.7g", mod_x0[module]); x0line += stemp;
    stemp.Form(" %15.7g", mod_y0[module]); y0line += stemp;
    stemp.Form(" %15.7g", mod_z0[module]); z0line += stemp;
    stemp.Form(" %15.7g", mod_ax[module]); axline += stemp;
    stemp.Form(" %15.7g", mod_ay[module]); ayline += stemp;
    stemp.Form(" %15.7g", mod_az[module]); azline += stemp;

    stemp.Form("%s.m%d.position = %15.7g %15.7g %15.7g",
               prefix.Data(), module,
               mod_x0[module], mod_y0[module], mod_z0[module]);
    outfile_DB << stemp << endl;

    stemp.Form("%s.m%d.angle = %15.7g %15.7g %15.7g",
               prefix.Data(), module,
               mod_ax[module] * 180.0 / PI,
               mod_ay[module] * 180.0 / PI,
               mod_az[module] * 180.0 / PI);
    outfile_DB << stemp << endl;
  }

  outfile << x0line << endl;
  outfile << y0line << endl;
  outfile << z0line << endl;
  outfile << axline << endl;
  outfile << ayline << endl;
  outfile << azline << endl;


  // Normalize 2D histograms 
  NormalizeColumns(h2_xresid);
  NormalizeColumns(h2_yresid);

  fout->cd();
  Tout->Write();
  h2_xresid->Write();
  h2_yresid->Write();

  //-------------------------------------------------------------------------------------------------
  // Print a PDF
  //-------------------------------------------------------------------------------------------------
  TString outpdffilename = outrootfilename;
  outpdffilename.ReplaceAll(".root", ".pdf");

  TCanvas *c = new TCanvas("c_output_summary", "Output summary", 1200, 900);

  c->Print(outpdffilename + "[");

  h2_xresid->Draw("COLZ");
  c->Print(outpdffilename);

  h2_yresid->Draw("COLZ");
  c->Print(outpdffilename);


  c->Print(outpdffilename + "]");

  fout->Close();

}
