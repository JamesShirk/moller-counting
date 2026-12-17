/*
Run from the repository root with analyzer:
  analyzer -b -q 'MOLLER-replay/replay/replay_moller_gem_dig.C("input.root", "output.root", "MOLLER-replay/DB/20261214", 0, 1000, "4gem")'

Arguments:
  inputfile       Digitized GEM ROOT input file.
  outputfile      New ROOT output file; existing files are not overwritten.
  dbdir           Dated database directory, ending in YYYYMMDD.
  firstevent      Zero-based first input entry (default 0).
  nevents         Number of entries to process; 0 processes all entries.
  detectorConfig  Name suffix for the database and replay definition, and the
                  tracker name. Matching files must exist; default is "4gem".
*/

#include "TClass.h"
#include "TDatime.h"
#include "TSystem.h"
#include "TString.h"

#include "THaAnalyzer.h"
#include "THaApparatus.h"
#include "THaEvent.h"
#include "THaGlobals.h"
#include "THaInterface.h"

#include "MOLLERSimDecoder.h"
#include "MOLLERGEMSpectrometerTracker.h"
#include "MOLLERSpectrometer.h"
#include "SimFile.h"

#include <iostream>
#include <limits>

void replay_moller_gem_dig(
    const char* inputfile =
        "/home/jshirk/work/gem_digi_testing/moller-dig/rootfiles/o_moller_dig.root",
    const char* outputfile = "moller_gem_dig_replayed.root",
    const char* dbdir = "MOLLER-replay/DB/20261214",
    UInt_t firstevent = 0,
    Long64_t nevents = 0,
    const char* detectorConfig = "diggem")
{
    if (gSystem->AccessPathName(inputfile)) {
        std::cerr << "Input ROOT file does not exist: " << inputfile << std::endl;
        return;
    }

    const TString detectorName(detectorConfig);
    if (detectorName.IsNull()) {
        std::cerr << "Detector configuration name must not be empty." << std::endl;
        return;
    }

    TString replayDir = "MOLLER-replay";
    const char* replayEnv = gSystem->Getenv("MOLLER_REPLAY");
    if (replayEnv != nullptr && replayEnv[0] != '\0') {
        replayDir = replayEnv;
    }

    const TString odefile = TString::Format(
        "%s/replay/replay_moller_%s.odef",
        replayDir.Data(), detectorName.Data());
    if (gSystem->AccessPathName(odefile)) {
        std::cerr << "Replay definition does not exist: " << odefile << std::endl;
        return;
    }

    const TString dbfile = TString::Format(
        "%s/db_moller.%s.dat", dbdir, detectorName.Data());
    if (gSystem->AccessPathName(dbfile)) {
        std::cerr << "Detector database does not exist: " << dbfile << std::endl;
        return;
    }

    const TString dbRoot = gSystem->DirName(dbdir);
    const TString dbDateText = gSystem->BaseName(dbdir);
    bool validDBDate = dbDateText.Length() == 8;
    for (Int_t i = 0; validDBDate && i < dbDateText.Length(); ++i) {
        validDBDate = dbDateText[i] >= '0' && dbDateText[i] <= '9';
    }
    if (!validDBDate) {
        std::cerr << "Database directory must end with a YYYYMMDD date: "
                  << dbdir << std::endl;
        return;
    }

    const Int_t year = (dbDateText[0] - '0') * 1000 +
                       (dbDateText[1] - '0') * 100 +
                       (dbDateText[2] - '0') * 10 +
                       dbDateText[3] - '0';
    const Int_t month = (dbDateText[4] - '0') * 10 + dbDateText[5] - '0';
    const Int_t day = (dbDateText[6] - '0') * 10 + dbDateText[7] - '0';
    if (month < 1 || month > 12 || day < 1 || day > 31) {
        std::cerr << "Invalid YYYYMMDD database directory: " << dbdir
                  << std::endl;
        return;
    }

    // Use end-of-day so database entries dated on this day are active.
    const TDatime replayDate(year, month, day, 23, 59, 59);

    if (nevents < 0 ||
        (nevents > 0 &&
         static_cast<unsigned long long>(firstevent) +
                 static_cast<unsigned long long>(nevents) - 1 >
             std::numeric_limits<UInt_t>::max())) {
        std::cerr << "Invalid event range." << std::endl;
        return;
    }

    if (gSystem->Load("libmoller.so") < 0) {
        std::cerr << "Could not load libmoller.so; check LD_LIBRARY_PATH."
                  << std::endl;
        return;
    }

    // Route replayed data through MOLLERSimDecoder instead of the DAQ decoder.
    THaInterface::SetDecoder(MOLLERSimDecoder::Class());

    gSystem->Setenv("DB_DIR", dbRoot.Data());

    MOLLERSpectrometer* moller = new MOLLERSpectrometer("moller", "MOLLER GEM simulation");

    TString trackerDescription = detectorName + " GEM simulation";

    MOLLERGEMSpectrometerTracker* tracker = new MOLLERGEMSpectrometerTracker(detectorName.Data(), trackerDescription.Data());

    moller->AddDetector(tracker);
    gHaApps->Add(moller);

    THaEvent* event = new THaEvent;
    THaAnalyzer* analyzer = new THaAnalyzer;
    analyzer->SetEvent(event);
    analyzer->SetOutFile(outputfile);
    analyzer->SetOdefFile(odefile);
    analyzer->SetVerbosity(1);
    analyzer->SetMarkInterval(100);
    analyzer->EnableBenchmarks();

    SimFile run(inputfile);
    run.SetDate(replayDate);
    run.SetNumber(1);
    run.SetFirstEvent(firstevent);
    if (nevents > 0) {
        run.SetLastEvent(static_cast<UInt_t>(
            static_cast<unsigned long long>(firstevent) +
            static_cast<unsigned long long>(nevents) - 1));
    }
    run.SetDataRequired(0);

    const Int_t status = analyzer->Process(&run);
    delete analyzer;
    delete event;
    gHaApps->Remove(moller);
    delete moller;

    if (status < 0) {
        gSystem->Unlink(outputfile);
        std::cerr << "GEM replay failed with status " << status << std::endl;
        return;
    }

    std::cout << "Wrote GEM replay to " << outputfile << std::endl;
}
