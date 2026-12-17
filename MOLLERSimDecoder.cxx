//*-- Author :    Ole Hansen (ole@jlab.org)    9-Dec-2011

/////////////////////////////////////////////////////////////////////
//
//   MOLLERSimDecoder
//
//   Decoder for SoLID simulation data
//
//   Interprets event buffer from input as SimEvent objects
//   (containing digitized simulation data) and unpacks them into
//   crateslot arrays for low-level decoding by detectors.
//
/////////////////////////////////////////////////////////////////////

#include "MOLLERSimDecoder.h"
#include "SimDataDecoder.h"
#include "THaCrateMap.h"
#include "THaBenchmark.h"
#include "VarDef.h"
#include "THaSlotData.h"

#include "TError.h"
#include "TSystem.h"
#include "TMath.h"
#include "TDatabasePDG.h"
#include "TRandom.h"
#include "THaVarList.h"
#include "THaDetMap.h"
#include "THaDetector.h"
#include "THaCrateMap.h"
#include "Textvars.h"
//#include "THaAnalysisObject.h"

//#include <SimFadc250Module.h>// we need not to need this
#include "TList.h"
#include "TObject.h"

#include <cstdlib>
#include <algorithm>
#include <array>
#include <iostream>
#include <string>
#include <fstream>
#include <tuple>
#include <utility>

using namespace std;
using namespace Podd;

class THaAnalysisObject;

ClassImp(MOLLERSimDecoder) // Implements MOLLERSimDecoder

namespace {

constexpr Int_t kAPVChannelCount = 128;
constexpr Int_t kFloatingAPVChannels = 7;
constexpr Int_t kPhysicalStripsPerAPV = 121;
constexpr Int_t kSamplesPerStrip = 6;

// The map is axis-dependent: channel 7 maps to strip 0 for a normal APV,
// while the second axis reverses the physical-strip order.
const std::array<std::array<Int_t, kPhysicalStripsPerAPV>, 2>&
MollerRawChannelMap()
{
  static const std::array<std::array<Int_t, kPhysicalStripsPerAPV>, 2>
    channels = [] {
    std::array<std::array<Int_t, kPhysicalStripsPerAPV>, 2> result;
    for (auto& mapping : result)
      mapping.fill(-1);

    for (Int_t channel = kFloatingAPVChannels;
         channel < kAPVChannelCount; ++channel) {
      const Int_t strip1 =
        32 * (channel % 4) + 8 * (channel / 4) - 31 * (channel / 16);
      const Int_t mappedStrip =
        strip1 + 1 + strip1 % 4 - 5 * ((strip1 / 4) % 2);

      Int_t skipped = 0;
      for (Int_t skipChannel = 0; skipChannel < kFloatingAPVChannels;
           ++skipChannel) {
        const Int_t skipStrip1 =
          32 * (skipChannel % 4) + 8 * (skipChannel / 4) -
          31 * (skipChannel / 16);
        const Int_t skipStrip =
          skipStrip1 + 1 + skipStrip1 % 4 - 5 * ((skipStrip1 / 4) % 2);
        if (mappedStrip > skipStrip)
          ++skipped;
      }

      const Int_t normalStrip = mappedStrip - skipped;
      result[0][normalStrip] = channel;
      result[1][120 - normalStrip] = channel;
    }
    return result;
  }();
  return channels;
}

Int_t MollerRawChannelForStrip(Int_t strip, Int_t invert)
{
  if (strip < 0 || strip >= 121 || invert < 0 || invert > 1)
    return -1;
  return MollerRawChannelMap()[invert][strip];
}

} // namespace

//static const Int_t kPrimaryType = 1, kPrimarySource = 0;
// Projection types must match the definitions in SBS-offline
//enum EProjType { kUPlane = 0, kVPlane =1, kXPlane = 2, kYPlane = 3};
//typedef vector<int>::size_type vsiz_t;

//-----------------------------------------------------------------------------
MOLLERSimDecoder::MOLLERSimDecoder()// : fCheckedForEnabledDetectors(false), fTreeIsSet(false)
{
  // Constructor
  //DefineVariables();//CG::This needs to be updated later Apr 2026
  fDetectors.clear();
  //fTree = 0;
  // Load detectors: rely on gHaApps (please tell me it works!!!)
  //cout << " Calling MOLLERSimDecoder! "<< endl;
  //cout << " Make sure you have already declared your apparatuses and detectors, and added these to gHaApps" << endl;
  //SetDetectors();
  
  // h1_sizeHCal = new TH1D("h1_sizeHCal", "", 500, 0, 5000);
  // h1_sizeGEMs = new TH1D("h1_sizeGEMs", "", 500, 0, 5000);
  
  gSystem->Load("libEG.so");  // for TDatabasePDG
  // Get MPD encoder for GEMs
  // FIXME: a bit of a kludge... 
  // we shouldn't have to do that to initialize all encoders... shall we?
  fDecoderMPD = dynamic_cast<SimMPDEncoder*>
    (SimDataDecoder::GetEncoderByName("mpd"));
  
  fIsInit = false;
  
}

//-----------------------------------------------------------------------------
MOLLERSimDecoder::~MOLLERSimDecoder() {
  // h1_sizeHCal->Write();
  // h1_sizeGEMs->Write();
  //DefineVariables( THaAnalysisObject::kDelete );
  // h1_sizeHCal->Delete();
  // h1_sizeGEMs->Delete();
}

Int_t MOLLERSimDecoder::Init(){ 

  Int_t status = THaEvData::Init();

  fDetectors.clear();

  //status += DefineVariables();
  SetDetectors();

  fIsInit = true;

  return status;

}

//-----------------------------------------------------------------------------
Int_t MOLLERSimDecoder::DefineVariables( THaAnalysisObject::EMode mode )
{
  // Define global variables for the MC quantities. Extends the base
  // class method.
  
  const char* const here = "MOLLERSimDecoder::DefineVariables";
  
  if( mode == THaAnalysisObject::kDefine && fIsSetup )
    return THaAnalysisObject::kOK;
  
  SimDecoder::DefineVariables( mode );
  
  cout << "Read MOLLERSimDecoder variables " << endl;

  RVarDef vars[] = {
    { 0 }
  };

  return THaAnalysisObject::
    DefineVarsFromList( vars, THaAnalysisObject::kRVarDef,
			mode, "", this, Podd::MC_PREFIX, here );
}

//-----------------------------------------------------------------------------
void MOLLERSimDecoder::Clear( Option_t* opt )
{
  // Clear track and plane data

  SimDecoder::Clear(opt);   // clears fMCCherHits, fMCCherClus
  
  //fPMTMap.clear(); 
}

//-----------------------------------------------------------------------------
#if ANALYZER_VERSION_CODE >= ANALYZER_VERSION(1,6,0)
int MOLLERSimDecoder::LoadEvent(const UInt_t* evbuffer )
#else
int MOLLERSimDecoder::LoadEvent(const Int_t* evbuffer )
#endif
{
  // Wrapper around DoLoadEvent so we can conveniently stop the benchmark
  // counter in case of errors

  if( !fIsInit ) Init();
  
  int ret = -1;
  if(sizeof(evbuffer)!=0){
    ret = DoLoadEvent( evbuffer );
  }
  
  if( fDoBench ) fBench->Stop("physics_decode");
  
  return ret;
}

//-----------------------------------------------------------------------------
#if ANALYZER_VERSION_CODE >= ANALYZER_VERSION(1,6,0)
Int_t MOLLERSimDecoder::DoLoadEvent(const UInt_t* evbuffer )
#else
Int_t MOLLERSimDecoder::DoLoadEvent(const Int_t* evbuffer )
#endif
{
  // Uncommenting the three lines below, 
  // SBS-offline processes 5000 simulated GMn events with no background within ~60s
  // instead of the ~85s it takes without.
  // commenting "event type = 1;", those 5000 events take ~3s
  /* 
  event_type = 1;
  event_num++;
  return HED_OK;
  */
  // Fill crateslot structures with Monte Carlo event data in 'evbuffer'
  static const char* const here = "MOLLERSimDecoder::LoadEvent";

#if ANALYZER_VERSION_CODE < ANALYZER_VERSION(1,6,0)
  Bool_t fNeedInit = fgNeedInit;
#endif
  assert( fMap || fNeedInit );
  
  // Local copy of evbuffer pointer, used in GetMCHitInfo
  buffer = evbuffer;
  
  // if(!fTreeIsSet){
  //   std::cerr << "MOLLERSimDecoder Tree not initialized correctly - exiting" << std::endl;
  //   return HED_FATAL;
  // }
  //fTree->GetEntry(GetEvNum());
  // Cast the evbuffer pointer back to exactly the event type that is present
  // in the input file (in SimFile). The pointer-to-unsigned integer is
  // needed compatibility with the standard decoder.
  if(fDebug>2)std::cout << "Processing " << here << std::endl;
  
  const SimEvent* simEvent = reinterpret_cast<const SimEvent*>(buffer);
  // add a check here!!!
  
  Int_t ret = HED_OK;
  if (first_decode || fNeedInit) {
    //fMap->print();
    if( (ret = init_cmap()) != HED_OK )
      return ret;
#if ANALYZER_VERSION_CODE < ANALYZER_VERSION(1,6,0)
    if( (ret = init_slotdata(fMap)) != HED_OK)
#else
    if( (ret = init_slotdata()) != HED_OK)
#endif
      return ret;
    first_decode = false;
  }

  if( fDoBench ) fBench->Begin("clearEvent");
  Clear();
  for(unsigned short i : fSlotClear)
    crateslot[i]->clearEvent();
  if( fDoBench ) fBench->Stop("clearEvent");

  // FIXME: needed?
  evscaler = 0;
  event_length = 0;
  
  //event_type = 1;//not smart to set event_type to 1 automatically...
  event_type = 0;//event_type set to 0 by default 
  // only set it to 1 if there is some signal in at least one detector...
  event_num = simEvent->EvtID;//++;
  //int recent_event = event_num; // no longer used

  // Event weight
  //fWeight = simEvent->Tmol->ev_sigma*simEvent->Tmol->ev_solang;

  //
  if( fDoBench ) fBench->Begin("physics_decode");
  
  //Bool_t newclus;
  //Int_t crate, slot, chan,lchan;
  
  std::vector<std::map<Decoder::THaSlotData*, std::vector<UInt_t> > > detmaps;
  detmaps.resize(fDetectors.size());
  
  for(size_t d = 0; d<fDetectors.size(); d++){
    if(fDebug>2)cout << fDetectors[d] << endl;
    //DigSim::UHitData_t* HitData_Det = simEvent->HitDataDet.at(fDetectors[d]);
    ret = LoadDetector(detmaps[d], fDetectors[d], simEvent);
    if (ret != HED_OK)
      return ret;
  }
  
  // Now call LoadSlot for the different detectors
  for(size_t d = 0; d < fDetectors.size(); d++) {
    //int size_det = 0;
    if(fDebug>2)
      cout << " " << fDetectors[d] << endl;
    for( std::map<Decoder::THaSlotData*, std::vector<UInt_t> >::iterator it =
	   detmaps[d].begin(); it != detmaps[d].end(); ++it) {
      if(it->first->GetModule()==0) {
        if(fDebug>2) {
	  std::cout << "No data available for detector "
		    << fDetectors[d] << std::endl;
        }
      } else {
	event_type = 1;
	//if there is data in at least one detector, event_type set to 1 
	if(fDebug>2){
	  std::cout << "load crate/slot: " << it->first->getCrate() << "/" << it->first->getSlot() << " it->second = {";
	  for(size_t k = 0; k<it->second.size(); k++)std::cout << it->second[k] << " ; ";
	  std::cout << " } " << std::endl;
	}
	it->first->GetModule()->LoadSlot(it->first,
					 it->second.data(),0,it->second.size() );
      }
      //cout << fDetectors[d].c_str() << " " << it->first->getCrate() << " " << it->first->getSlot() << " " << it->second.size() << endl;
      //size_det+=it->second.size();
    }
  }
  
  return HED_OK;
}

Int_t MOLLERSimDecoder::LoadDetector( std::map<Decoder::THaSlotData*,
				   std::vector<UInt_t> > &map,
				   const std::string& detname,
				   const SimEvent* simev)
{
  if(fDebug>1)std::cout << "MOLLERSimDecoder::LoadDectector(" << detname << ")" << std::endl;
  const auto detectorMap = fInvGEMDetMap.find(detname);
  if (detectorMap == fInvGEMDetMap.end())
    return HED_OK;

  const MOLLERDig* dig = simev->Tmol;
  if (!dig || !dig->b_moller_gem_nstrips ||
      !dig->moller_gem_module || !dig->moller_gem_strip ||
      !dig->moller_gem_adc || !dig->moller_gem_samp) {
    Error("LoadDetector", "GEM digitized branches are not initialized");
    return HED_FATAL;
  }

  const Int_t nrows = dig->moller_gem_nstrips;
  // moller_gem_nstrips counts digitized sample rows, not unique fired strips;
  // a single strip normally contributes six rows (one per sample).
  if (nrows < 0 ||
      static_cast<size_t>(nrows) != dig->moller_gem_module->size() ||
      static_cast<size_t>(nrows) != dig->moller_gem_strip->size() ||
      static_cast<size_t>(nrows) != dig->moller_gem_adc->size() ||
      static_cast<size_t>(nrows) != dig->moller_gem_samp->size()) {
    Error("LoadDetector", "GEM row count does not match its branch vectors");
    return HED_FATAL;
  }

  if (!fDecoderMPD) {
    Error("LoadDetector", "MPD data encoder is not registered");
    return HED_FATAL;
  }

  struct RawSample {
    Int_t plane;
    Int_t strip;
    Int_t sample;
    Int_t adc;
    Int_t crate;
    Int_t slot;
    Int_t apv;
    UShort_t channel;
  };
  std::vector<RawSample> samples;
  samples.reserve(nrows);

  for (Int_t row = 0; row < nrows; ++row) {
    const Int_t plane = dig->moller_gem_module->at(row);
    if (plane < 0 || plane >= 56) {
      Error("LoadDetector", "GEM plane ID %d is outside [0, 55]", plane);
      return HED_FATAL;
    }

    const Int_t strip = dig->moller_gem_strip->at(row);
    const Int_t sample = dig->moller_gem_samp->at(row);
    const Int_t adc = dig->moller_gem_adc->at(row);
    if (strip < 0 || strip >= 605 || sample < 0 ||
        sample >= kSamplesPerStrip ||
        adc < 0 || adc > 8191) {
      Error("LoadDetector", "Invalid strip sample at row %d", row);
      return HED_FATAL;
    }

    const size_t apvIndex = static_cast<size_t>(strip / 121);
    if (static_cast<size_t>(plane) >= detectorMap->second.size() ||
        apvIndex >= detectorMap->second[plane].size()) {
      Error("LoadDetector",
            "Decode map lacks a mapping for GEM plane %d, APV %zu",
            plane, apvIndex);
      return HED_FATAL;
    }

    Int_t crate, slot;
    UShort_t channel;
    const Int_t apv = APVnum(detname, plane, strip, crate, slot, channel);
    if (apv < 0) {
      Error("LoadDetector", "Could not map GEM plane %d, strip %d", plane, strip);
      return HED_FATAL;
    }
    samples.push_back({plane, strip, sample, adc, crate, slot, apv, channel});
  }

  std::sort(samples.begin(), samples.end(),
            [](const RawSample& a, const RawSample& b) {
              return std::tie(a.plane, a.crate, a.slot, a.apv, a.strip, a.sample) <
                     std::tie(b.plane, b.crate, b.slot, b.apv, b.strip, b.sample);
            });

  // Each plane/APV group becomes one simulated MPD payload.
  for (size_t begin = 0; begin < samples.size();) {
    size_t end = begin + 1;
    while (end < samples.size() &&
           samples[end].plane == samples[begin].plane &&
           samples[end].crate == samples[begin].crate &&
           samples[end].slot == samples[begin].slot &&
           samples[end].apv == samples[begin].apv)
      ++end;

    if (samples[begin].crate < 0 || samples[begin].slot < 0) {
      Error("LoadDetector", "Invalid crate/slot in GEM decode map");
      return HED_FATAL;
    }
    Decoder::THaSlotData* slotData =
      crateslot[idx(samples[begin].crate, samples[begin].slot)].get();
    if (!slotData) {
      Error("LoadDetector", "No decoder slot for crate %d, slot %d",
            samples[begin].crate, samples[begin].slot);
      return HED_FATAL;
    }

    std::vector<UInt_t>& words = map[slotData];
    words.push_back(SimDataDecoder::EncodeHeader(
      fDecoderMPD->GetId(), samples[begin].apv,
      end - begin + kFloatingAPVChannels * kSamplesPerStrip));
    // Keep the seven unconnected APV channels at the start of the sample list.
    for (Int_t channel = 0; channel < kFloatingAPVChannels; ++channel) {
      for (Int_t sample = 0; sample < kSamplesPerStrip; ++sample)
        words.push_back(static_cast<UInt_t>(channel) << 13);
    }
    for (size_t i = begin; i < end; ++i)
      words.push_back((samples[i].channel << 13) | samples[i].adc);
    begin = end;
  }

  return HED_OK;
}

void MOLLERSimDecoder::CheckForEnabledDetectors()
{
  //fDetectors = fManager->GetAllDetInfo();
  if(fDebug>0) {
    for(size_t i = 0; i < fDetectors.size(); i++) {
      std::cout << "Found detector: " << fDetectors[i].c_str() << endl;
      //<< ", ID: " << fDetectors[i].DetUniqueId() << std::endl;
    }
  }
  fCheckedForEnabledDetectors = true;
}

void MOLLERSimDecoder::SetDetectors()
{
  //std::cout << "[MOLLERSimDecoder::SetDetectors()]: rundate = ";

  //TDatime rundate = gHaRun->GetDate(); //will this work? answer appears to be NO
  
  //If the following works, we should be gold:
  TDatime rundate;
  rundate.Set( GetRunTime() ); //GetRunTime() gives the run time as a UNIX time

  rundate.Print();

  TIter aiter(gHaApps);
  THaApparatus* app = 0;
  while( (app=(THaApparatus*)aiter()) ){
    TList* listdet = app->GetDetectors();
    TIter diter(listdet);
    TObject* det = 0;
    while( (det=(TObject*)diter()) ){
      cout << "Setting det " << app->GetName() << "." << det->GetName() 
	   << " into MOLLERSimDecoder" << endl;
	auto dumyDet = app->GetDetector(det->GetName());
	if(dumyDet !=nullptr && dumyDet->GetName() !=nullptr && strlen(dumyDet->GetName())>0){
	// AddDetector(Form("%s.%s",app->GetName(), det->GetName()), 
	// 	    (app->GetDetector(det->GetName()))->GetInitDate());

	AddDetector(Form("%s.%s",app->GetName(), det->GetName()), 
		    rundate);
      }
    }
  }
}

Int_t MOLLERSimDecoder::AddDetector(std::string detname, TDatime date)
{
  fDetectors.push_back(detname);
  return ReadDetectorDB(detname, date);
}

Int_t MOLLERSimDecoder::ReadDetectorDB(std::string detname, TDatime date)
{
  const char* dbDir = std::getenv("DB_DIR");
  if ((!dbDir || !*dbDir)) {
    Error("ReadDetectorDB", "DB_DIR not set");
    return THaAnalysisObject::kFileError;
  }
  
  const string prefix = detname+".";
  // First, open the common db file and parse info there, later, the
  // digitization specific db can be used to override any values
  //FILE* file  = Podd::OpenDBFile(fileName.c_str(), date);
  
  std::cout << "Calling ReadDetectorDB for detector " << detname << ", Date = ";
  date.Print();

  // FILE *file = Podd::OpenDBFile( detname.c_str(), date, "MOLLERSimDecoder::ReadDetectorDB()", 
  // 				 "r", 2 );

  FILE *file = Podd::OpenDBFile( detname.c_str(), date );
  
  if( !file ) return THaAnalysisObject::kFileError;

  std::vector<int> detmap,chanmap;//, detmap_adc;
  uint nchan, nlogchan = 0, chanmapstart = 0;
  
  //int cps, spc, fs, fc;
  
  bool isgem = (detname.find("gem")!=std::string::npos);
  int apv_num = -1, mpd = -1, mod = 0, axis = -1;
  //int pos = -1;

  DBRequest request[] = {
    {"nchan", &nchan, kInt, 0, false},// 
    {"nlog_chan", &nlogchan, kInt, 0, true},// <- optional
    {"detmap", &detmap, kIntV, 0, false}, //
    {"chanmap", &chanmap, kIntV, 0, true}, // <- optional
    {"chanmap_start", &chanmapstart, kInt, 0, true}, // <- optional
    //{"detmap_adc", &detmap_adc, kIntV, 0, true}, // <- optional
    /*
    {"first_crate", &fc, kInt, 0, true},// <- optional 
    {"first_slot", &fs, kInt, 0, true},//  <- optional
    {"chan_per_slot", &cps, kInt, 0, true},//  <- optional
    {"slot_per_crate", &spc, kInt, 0, true},//  <- optional
    */
    { 0 }
  };
  Int_t err;
  int nparam_mod = 5;
  if(isgem){//gem detectors
    nparam_mod = 9;
  }
  int crate,slot,ch_lo,ch_hi, ch_ref, ch_count = 0, ch_map = 0;
  
  if(isgem){//it's easier if gems are their own thing
    /*
    std::string chambers;
    DBRequest req_chambers[] = {
      {"chambers", &chambers, kString, 0, false}, //
      { 0 }
    };
    err = THaAnalysisObject::LoadDB(file, date, req_chambers, prefix.c_str());
    
    //cout << " prefix " << prefix.c_str() << " err " << err << " chambers " << chambers.c_str() << " size ? " << chambers.size() << endl;
    
    std::vector<std::string> chambers_names;
    if(err==0)chambers_names = vsplit(chambers);
    
    if(!chambers_names.empty()){
      for (std::vector<std::string>::iterator it = chambers_names.begin() ; it != chambers_names.end(); ++it){
    */
    std::string modules;
    //std::string pref_cham = prefix+(*it)+".";
    //std::string pref_cham = prefix;//+".";
    //cout << "prefix chamber "  << pref_cham.c_str() << endl;
    DBRequest req_modules[] = {
      {"modules", &modules, kString, 0, false}, //
      { 0 }
    };
    err = THaAnalysisObject::LoadDB(file, date, req_modules, prefix.c_str());

    if(err)return THaAnalysisObject::kInitError;
    
    //cout << " prefix " << pref_cham.c_str() << " err " << err << " modules " << modules.c_str() << " size ? " << modules.size() << endl;
    
    std::vector<std::string> modules_names;
    if(err==0)modules_names = vsplit(modules);
    if(!modules_names.empty()){
      for (std::vector<std::string>::iterator jt = modules_names.begin() ; jt != modules_names.end(); ++jt){
	std::string pref_mod = prefix+(*jt)+".";
	
	DBRequest request_gem[] = {
	  {"chanmap", &chanmap, kIntV, 0, false}, 
	  { 0 }
	};
	err+= THaAnalysisObject::LoadDB(file, date, request_gem, pref_mod.c_str());

	// Store U and V maps for this module as adjacent flattened indices.
	fInvGEMDetMap[detname].resize(fInvGEMDetMap[detname].size()+2);
	
	if (chanmap.size() % nparam_mod != 0) {
	  Error("ReadDetectorDB", "Invalid channel-map row size for %s",
		pref_mod.c_str());
	  fclose(file);
	  return THaAnalysisObject::kInitError;
	}

	std::vector<size_t> axisCounts(2, 0);
	for (size_t k = 0; k < chanmap.size(); k += nparam_mod) {
	  const int mapAxis = chanmap[k + 8];
	  if (mapAxis < 0 || mapAxis > 1) {
	    Error("ReadDetectorDB", "Invalid axis %d in %s",
		  mapAxis, pref_mod.c_str());
	    fclose(file);
	    return THaAnalysisObject::kInitError;
	  }
	  ++axisCounts[mapAxis];
	}
	std::vector<std::vector<bool>> assignedPositions(2);
	for (int mapAxis = 0; mapAxis < 2; ++mapAxis) {
	  (fInvGEMDetMap[detname])[mod * 2 + mapAxis].resize(axisCounts[mapAxis]);
	  assignedPositions[mapAxis].resize(axisCounts[mapAxis], false);
	}

	// Input strip indices advance by APV position, which is not guaranteed to
	// match the order of channel-map rows.
	for(size_t k = 0; k < chanmap.size(); k+=nparam_mod) {
	  crate  = chanmap[k];
	  slot   = chanmap[k+1];
	  mpd   = chanmap[k+2];
	  apv_num = mpd << 4 | chanmap[k+4];//
	  axis = chanmap[k+8];
	  const int apvPosition = chanmap[k+6];
	  const int invert = chanmap[k+7];
	  if (apvPosition < 0 ||
	      static_cast<size_t>(apvPosition) >= axisCounts[axis] ||
	      invert < 0 || invert > 1 ||
	      assignedPositions[axis][apvPosition]) {
	    Error("ReadDetectorDB", "Invalid or duplicate APV position %d on axis %d in %s",
		  apvPosition, axis, pref_mod.c_str());
	    fclose(file);
	    return THaAnalysisObject::kInitError;
	  }
	  assignedPositions[axis][apvPosition] = true;
	  (fInvGEMDetMap[detname])[mod * 2 + axis][apvPosition] =
	    gemstripinfo(crate, slot, apv_num, invert);
	}
	for (int mapAxis = 0; mapAxis < 2; ++mapAxis) {
	  if (std::find(assignedPositions[mapAxis].begin(),
			assignedPositions[mapAxis].end(), false) !=
	      assignedPositions[mapAxis].end()) {
	    Error("ReadDetectorDB", "Incomplete APV positions on axis %d in %s",
		  mapAxis, pref_mod.c_str());
	    fclose(file);
	    return THaAnalysisObject::kInitError;
	  }
	}
	/*
	std::string planeconfig;
	//cout << "prefix module "  << pref_mod.c_str() << endl;
	DBRequest req_planeconfig[] = {
	  {"planeconfig", &planeconfig, kString, 0, false}, //
	  { 0 }
	};
	err+= THaAnalysisObject::LoadDB(file, date, req_planeconfig, pref_mod.c_str());
	//cout << " prefix " << pref_mod.c_str() << " err " << err << " planeconfig " << planeconfig.c_str() << " size ? " << planeconfig.size() << endl;
	std::vector<std::string> plane_readouts;
	if(err==0)plane_readouts = vsplit(planeconfig);
	if(!plane_readouts.empty()){
	  for (std::vector<std::string>::iterator kt = plane_readouts.begin() ; kt != plane_readouts.end(); ++kt){
	    //mod++;
	    std::string pref_ro = pref_mod+(*kt)+".";
	    ch_count = 0;
	    fInvGEMDetMap[detname].resize(fInvGEMDetMap[detname].size()+1);
	    
	    if(fDebug>=2)cout << fInvGEMDetMap[detname].size() << " module number " << mod << endl;
	    
	    err+= THaAnalysisObject::LoadDB(file, date, request, pref_ro.c_str());
	    //if(nlogchan==0)
	    nlogchan = nchan;
	    if(fDebug>=2)cout << " prefix " << pref_ro.c_str() << " err " << err << endl;
	    
	    if(err==0)fInvGEMDetMap[detname][mod].resize(nchan);
	    
	    //int nparam_mod = 5;
	    for(size_t k = 0; k < detmap.size(); k+=nparam_mod) {
	      crate  = detmap[k];
	      slot   = detmap[k+1];
	      ch_lo  = detmap[k+2];
	      ch_hi  = detmap[k+3];
	      
	      for(int i = ch_lo; i<=ch_hi; i++, ch_count++){
		if(i%128==0){
		  apv_num++;
		  if(fDebug>=3)cout << crate << " " << slot << " " << i << " " << apv_num << endl;
		}
		if(ch_count>nlogchan){
		  std::cout << " <0> number of channels defined in detmap ( >= " << ch_count << ") exceeds logical number of channels = " << nlogchan << std::endl;
		  return THaAnalysisObject::kInitError;
		}
		(fInvGEMDetMap[detname])[mod][ch_count]=gemstripinfo(crate, slot, i, apv_num);
	      }
	      
	    }
	  }//end loop on kt
	}//end if !plane_readouts
	*/
	mod++;
      }//end loop on jt
    }//end if !modules_names
    //  }//end loop on it
    //}//end if !chambers_names
    
  }else{
   err = THaAnalysisObject::LoadDB(file, date, request, prefix.c_str());
   //}
   // Could close the common file already
   fclose(file);
   if(nlogchan==0)nlogchan = nchan;
   
   
   if(err)return THaAnalysisObject::kInitError;
  
   //fNChanDet[detname] = nchan;
   //fChanMapStartDet[detname] = chanmapstart;
   (fInvDetMap[detname]).resize(nlogchan+1);//for ref
   //if(detmap[4]==-1)nparam_mod = 5;
   for(size_t k = 0; k < detmap.size(); k+=nparam_mod) {
     crate  = detmap[k];
     slot   = detmap[k+1];
     ch_lo  = detmap[k+2];
     ch_hi  = detmap[k+3];
     ch_ref = detmap[k+4];
     if(ch_ref==-1){
       (fInvDetMap[detname])[nlogchan]=detchaninfo(crate, slot, ch_lo);
       continue;
     }
     /*
       if(detname.find("hodo")!=std::string::npos)
       cout << " crate " << crate << " slot " << slot 
       << " ch_lo " << ch_lo << " ch_hi " << ch_hi << endl;
     */
     if(chanmap.empty()){
       for(int i = ch_lo; i<=ch_hi; i++, ch_count++){
	 /*
	 if(isgem && i%128==0){
	   apv_num++;
	   cout << crate << " " << slot << " " << i << " " << apv_num << endl;
	 }
	 */
	 if(ch_count>(int)nlogchan){
	   std::cout << " <1> number of channels defined in detmap ( >= " << ch_count << ") exceeds logical number of channels = " << nlogchan << std::endl;
	   return THaAnalysisObject::kInitError;
	 }
	 
	 (fInvDetMap[detname])[ch_count]=detchaninfo(crate, slot, i);
	 //cout << "ch_count " << ch_count << " crate " << crate << " slot " << slot << " i " << i << " &(fInvDetMap[detname]).at(ch_count) " << &(fInvDetMap[detname]).at(ch_count) << endl ;
	 /*
	   if(detname.find("hodo")!=std::string::npos){
	   cout << " crate " << crate << " slot " << slot 
	   << " i " << i << " ch_count " << ch_count << endl;
	   cout << &(fInvDetMap.at(detname)).at(ch_count) << endl;
	   }
	 */
       }
     }else{
       int chan_offset = 1;
       if(detname.find("sh")!=std::string::npos)chan_offset = 0;
       if(detname.find("hodo")!=std::string::npos)chan_offset = 0;
       if(detname.find("grinch")!=std::string::npos)chan_offset = 0;
       if(detname.find("ps")!=std::string::npos)chan_offset = 0;
       if(detname.find("active_ana")!=std::string::npos)chan_offset = 0;
       if(detname.find("prpolscint_farside")!=std::string::npos)chan_offset = 0;
       for(int i = ch_lo; i<=ch_hi; i++, ch_map++){
	 if(ch_count>(int)nlogchan){
	   std::cout << " <2> number of channels defined in detmap ( >= " << ch_count << ") exceeds logical number of channels = " << nlogchan << std::endl;
	   return THaAnalysisObject::kInitError;
	 }
	 if(fDebug>=2)std::cout << " i = " << i << ", crate = " << crate << ", slot = " << slot <<  ", ch_count = " << ch_count << " chan = " << chanmap[ch_map]-chan_offset << " (+" << nchan << ") " << std::endl;
	 if(chanmap[ch_map]>=0){
	   if(ch_count<(int)nchan){
	     (fInvDetMap[detname])[chanmap[ch_map]-chan_offset]=detchaninfo(crate, slot, i);
	     if(fDebug>=3)std::cout << chanmap[ch_map]-chan_offset << " " << &(fInvDetMap.at(detname)).at(chanmap[ch_map]-chan_offset) << std::endl;
	   }else{
	     (fInvDetMap[detname])[chanmap[ch_map]+nchan-chan_offset]=detchaninfo(crate, slot, i);
	     if(fDebug>=3)std::cout <<&(fInvDetMap.at(detname)).at(chanmap[ch_map]+nchan-chan_offset) << std::endl;
	   }
	   ch_count++;
	 }
       }
     }
   }
  }//end else (if isgem)
  /*
  fChansPerSlotDetMap[detname] = cps;
  fSlotsPerCrateDetMap[detname] = spc;
  fFirstSlotDetMap[detname] = fs;
  fFirstCrateDetMap[detname] = fc;
  */
  
  return(THaAnalysisObject::kOK);
}


//-----------------------------------------------------------------------------
//static inline
void MOLLERSimDecoder::ChanToROC(const std::string& detname, Int_t h_chan,
			       Int_t& crate, Int_t& slot, UShort_t& chan )const 
{
  // Convert location parameters (row, col, chan) of the given Channel
  // to hardware channel (crate,slot,chan)
  // The (crate,slot,chan) assignment must match the detmap definition in
  // the database!  See TreeSearch/dbconvert.cxx
  // In the case of GRINCH/RICH: 
  // crate = GTP; slot = VETROC; chan = PMT. (NINOs are "transparent", in a similar way to the MPDs)
  
  /*
  int CPS = fChansPerSlotDetMap.at(detname);
  int SPC = fSlotsPerCrateDetMap.at(detname);
  int FS = fFirstSlotDetMap.at(detname);
  int FC = fFirstCrateDetMap.at(detname);
  
  //div_t d = div( h_chan, fManager->GetChanPerSlot() );
  div_t d = div( h_chan, CPS );
  slot = d.quot;
  chan = d.rem;

  d = div( slot, SPC );
  crate = d.quot+FC;
  slot  = d.rem+FS;
  */
  if(h_chan>=fInvDetMap.at(detname).size())std::cout << " " << detname << " "  << h_chan << " " << &fInvDetMap.at(detname) << std::endl;
  assert(h_chan<fInvDetMap.at(detname).size());
  
  if(fDebug>3){
  
    std::cout << &(fInvDetMap.at(detname)).at(h_chan) << std::endl;
  }
  crate = ((fInvDetMap.at(detname)).at(h_chan)).crate;
  slot = ((fInvDetMap.at(detname)).at(h_chan)).slot;
  chan = ((fInvDetMap.at(detname)).at(h_chan)).chan;
  
}

int MOLLERSimDecoder::APVnum(const std::string& detname, Int_t mod, Int_t h_chan,
			  Int_t &crate, Int_t &slot, UShort_t &chan) const
{
  // h_chan is a global strip index: modulo gives the strip within an APV,
  // while division gives the APV's database position.
  const Int_t apvPosition = h_chan / kPhysicalStripsPerAPV;
  const Int_t stripInAPV = h_chan % kPhysicalStripsPerAPV;
  const auto detectorMap = fInvGEMDetMap.find(detname);
  if (detectorMap == fInvGEMDetMap.end() || mod < 0 ||
      static_cast<size_t>(mod) >= detectorMap->second.size() ||
      apvPosition < 0 ||
      static_cast<size_t>(apvPosition) >= detectorMap->second[mod].size())
    return -1;

  const gemstripinfo& apv = detectorMap->second[mod][apvPosition];
  const Int_t rawChannel = MollerRawChannelForStrip(stripInAPV, apv.invert);
  if (rawChannel < 0)
    return -1;

  crate = apv.crate;
  slot = apv.slot;
  chan = static_cast<UShort_t>(rawChannel);
  return apv.apvnum;
}

/*
//-----------------------------------------------------------------------------
static inline
Int_t MakeROCKey( Int_t crate, Int_t slot, Int_t chan )
{
  return chan;// +
  //fManager->GetChanPerSlot()*( slot + fManager->GetSlotPerCrate()*crate );
}

//-----------------------------------------------------------------------------
Int_t MOLLERSimDecoder::ChanFromROC( Int_t crate, Int_t slot, Int_t chan ) const
{
  // Return index of digitized strip correspomding to hardware channel
  // (crate,slot,chan)

  if( fPMTMap.empty() )
    return -1;

  PMTMap_t::const_iterator found = fPMTMap.find( MakeROCKey(crate,slot,chan) );
  if( found == fPMTMap.end() )
    return -1;

  return found->second;
}
*/
