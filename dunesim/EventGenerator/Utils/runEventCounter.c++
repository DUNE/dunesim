#include "ProtoDUNETriggeredBeamUtils.h"
#include "TROOT.h"
#include <iostream>
#include <fstream>
#include <string>
#include "TFile.h"
#include "TTree.h"
#include <thread>
#include <mutex>
#include <cstring>
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/types/Table.h"
#include "cetlib/filepath_maker.h"

using BeamUtils = evgen::ProtoDUNETriggeredBeamUtils;

fhicl::ParameterSet GetBeamFileService(fhicl::ParameterSet & pset);
fhicl::ParameterSet GetPars(std::string fcl_file);
void WriteOut(std::ofstream & outputfile, std::string filename, int count);
void CountFile(std::string filename, std::ofstream & output_file, BeamUtils & beam_utils);
void Loop(std::vector<std::string> filelist,
          std::ofstream & output_file, BeamUtils beam_utils,
          size_t worker_id, std::vector<size_t> n_files);


std::mutex event_count_mutex;

int main(int argc, char ** argv){

  std::string fcl_file;
  std::string output_filename;
  std::string mc_file;
  std::string data_file;
  std::string input_str = "";
  bool get_file_list_from_fcl = true;
  int nworkers = 1;
  // Options to run
  for (int iArg = 1; iArg < argc; iArg++) {
    if (!strcasecmp(argv[iArg],"-c")) {
     fcl_file = argv[++iArg];
    }
    if (!strcasecmp(argv[iArg],"-o")) {
     output_filename = argv[++iArg];
    }
    if (!strcasecmp(argv[iArg],"-n")) {
     nworkers = std::atoi(argv[++iArg]);
    }
    if ((!strcasecmp(argv[iArg],"-i"))) {
      input_str = argv[++iArg];
      get_file_list_from_fcl = false;
    }
    if (!strcasecmp(argv[iArg],"-h")) {
      std::cout << "Usage: runEventCounter -c fclfile.fcl -o output_file [-n nthreads]" << std::endl;
      return 1;
    }
  }

  //Fcl pars
  auto pset = GetPars(fcl_file);
  auto beam_service_pset = GetBeamFileService(pset);
  std::vector<std::string> file_list;
  if (get_file_list_from_fcl) {
    auto temp_list = pset.get<std::vector<std::string>>("Files");
    file_list.insert(file_list.end(), temp_list.begin(), temp_list.end());
  }
  else{
    // file_list.push_back(input_str);

    std::cout << "Parsing " << input_str << std::endl;

    size_t start = 0;
    std::string delimiter = ",";
    size_t end = input_str.find(delimiter);
    while (end != std::string::npos) {
        file_list.push_back(input_str.substr(start, end - start));
        start = end + delimiter.length();
        end = input_str.find(delimiter, start);
        std::cout << "Added " << file_list.back() << std::endl;
    }
    // Add the last token (or the original string if no delimiter was found)
    file_list.push_back(input_str.substr(start, input_str.length() - start));
    std::cout << "Added " << file_list.back() << std::endl;
  }
  

  //Make beam utils instance from the H4BeamFileService configuration
  BeamUtils beam_utils(fhicl::Table<BeamUtils::Config>(
      beam_service_pset, {"service_type", "service_provider"})());
  if (!beam_utils.HasBeamAxis()) {
    std::cerr << "services.H4BeamFileService has UseGeometryBeamAxis: true, but the "
                 "geometry is not available outside art. Set UseGeometryBeamAxis: false "
                 "and give BeamX and BeamY in the fcl file." << std::endl;
    return 1;
  }
  std::cout << beam_utils.GetSettings().NP04frontTreeName << std::endl;

  std::ofstream output_file(output_filename);

  ROOT::EnableThreadSafety();//Needed for root

  //To split up the file list
  int nfiles = file_list.size() / nworkers;
  int remainder = file_list.size() % nworkers;
  std::vector<size_t> file_list_split(nworkers, nfiles);
  while (remainder > nworkers) {
    nfiles = nfiles/nworkers;
    remainder = nfiles % nworkers;

    for (int i = 0; i < nworkers; ++i) {
      file_list_split[i] += nfiles;
    }
  }
  for (int i = 0; i < remainder; ++i) {
    file_list_split[i] += 1;
  }

  //Make threads
  std::vector<std::thread> workers;
  for (size_t workerid = 0; workerid < static_cast<size_t>(nworkers);
       ++workerid) {
    std::thread worker(
        &Loop, file_list, std::ref(output_file),
        std::ref(beam_utils), workerid, std::ref(file_list_split)
    );

    workers.emplace_back(std::move(worker));
  }
  for (auto &&worker : workers) { worker.join();}

  output_file.close();

  return 0;
}

void WriteOut(std::ofstream & outputfile, std::string filename, int count) {
  std::cout << "Writing out " << filename << " " << std::to_string(count) << std::endl;
  std::lock_guard<std::mutex> guard(event_count_mutex);
  outputfile << filename << " " << std::to_string(count) << "\n";
}

void Loop(std::vector<std::string> file_list,
          std::ofstream & output_file, BeamUtils beam_utils,
          size_t worker_id, std::vector<size_t> n_files) {

  size_t start_file = 0;
  for (size_t i = 0; i < worker_id; ++i) {
    start_file += n_files[i];
  }

  size_t end_file = start_file + n_files[worker_id];
  std::cout << "Loop " << worker_id << " " << start_file << " " << end_file << std::endl;

  //for (std::string & filename : file_list) {
  for (size_t i = start_file; i != end_file; ++i) {
    std::string & filename = file_list[i];
    CountFile(filename, output_file, beam_utils);
  } 
}

fhicl::ParameterSet GetPars(std::string fcl_file) {
  std::cout << "Fcl file: " << fcl_file << std::endl;
  fhicl::ParameterSet pset;

  // Configuration file lookup policy.
  char const* fhicl_env = getenv("FHICL_FILE_PATH");
  std::string search_path;

  if (fhicl_env == nullptr) {
    std::cerr << "Expected environment variable FHICL_FILE_PATH is missing or empty: using \".\"\n";
    search_path = ".";
  }
  else {
    search_path = std::string{fhicl_env};
  }

  cet::filepath_first_absolute_or_lookup_with_dot lookupPolicy{search_path};

  //fhicl::make_ParameterSet(fcl_file, lookupPolicy, pset);
  pset = fhicl::ParameterSet::make(fcl_file, lookupPolicy);
  return pset;

}

fhicl::ParameterSet GetBeamFileService(fhicl::ParameterSet & pset) {
  return pset.get<fhicl::ParameterSet>("services.H4BeamFileService");
}

void CountFile(std::string filename, std::ofstream & output_file, BeamUtils & beam_utils) {
  auto const & config = beam_utils.GetSettings();
  std::cout << filename << std::endl;
  //if (filename.find("/pnfs") != 0) {
  //  throw cet::exception("ProtoDUNETriggeredBeam") << "Filename " <<
  //      filename << " does not start with /pnfs as required for streaming" << std::endl;
  //}
  //filename.replace(0, 5, "root://fndca1.fnal.gov:1094//pnfs/fnal.gov/usr");

  auto * fIn = TFile::Open(filename.c_str());
  auto * tree = static_cast<TTree*>(fIn->Get("NTuples/GoodParticle"));
  if (tree == nullptr) {
    std::cout << "Error. File " << filename << " tree is malformed. Skipping" <<
                 std::endl;
    return;
  }
  std::cout << tree->GetEntries() << std::endl;

  // Fill all potential events from the NP04front tree
  TTree * frontFaceTree =
      static_cast<TTree*>(fIn->Get(config.NP04frontTreeName.c_str()));
  std::map<int, evgen::BeamEvent> allBeamEvents;
  beam_utils.FillParticleMaps(frontFaceTree, allBeamEvents);

  std::vector<int> triggeredEventIDs = beam_utils.FindTriggeredEvents(
      fIn, config.TRIG1TreeName, config.TRIG2TreeName, allBeamEvents);
  std::cout << "Proto trigger list has " << triggeredEventIDs.size() << " events" << std::endl;
  // For triggered events, we now need to attach the other instrument information
  std::vector<std::string> otherInstrumentTreeNames = {
    config.TOF1TreeName, config.BPROF1TreeName, config.BPROF2TreeName,
    config.BPROF3TreeName
  };
  if (!beam_utils.GetIsNP02())
    otherInstrumentTreeNames.push_back(config.BPROFEXTTreeName);
  otherInstrumentTreeNames.push_back(config.BPROF4TreeName);

  for(const std::string &treeName : otherInstrumentTreeNames){ 
    TTree *instrumentTree = (TTree*)fIn->Get(treeName.c_str());
    beam_utils.FillInstrumentInformation(triggeredEventIDs, instrumentTree, allBeamEvents);
    std::cout << " - Finished adding information from " << treeName << std::endl;
  }
  std::cout << "Final trigger list has " << triggeredEventIDs.size() << " events" << std::endl; 
  WriteOut(output_file, filename, triggeredEventIDs.size());

  fIn->Close();
}
