#include "art/Framework/Services/Registry/ActivityRegistry.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art/Framework/Services/Registry/ServiceMacros.h"
#include "fhiclcpp/ParameterSet.h"
#include "fhiclcpp/ParameterSetRegistry.h"
#include "fhiclcpp/types/Table.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "cetlib_except/exception.h"
#include "larcore/Geometry/Geometry.h"
#include "dunesim/EventGenerator/Utils/H4BeamFileService.h"

#include "TGeoMatrix.h"
#include "TGeoNode.h"
#include "TMath.h"

// constructor

dune::H4BeamFileService::H4BeamFileService(
    fhicl::ParameterSet const& p,
    art::ActivityRegistry& areg)
  : fBeamUtils(fhicl::Table<evgen::ProtoDUNETriggeredBeamUtils::Config>(
        p, {"service_type", "service_provider"})()) {

  fAllBeamEvents = std::make_unique<std::map<int, evgen::BeamEvent>>();
  fFinalTriggeredEventIDs = std::make_unique<std::vector<int>>();
}

void dune::H4BeamFileService::SetBeamAxisFromGeometry() {
  const std::string & volName = fBeamUtils.GetSettings().BeamAxisVolume;
  art::ServiceHandle<geo::Geometry const> geom;
  const auto paths = geom->FindAllVolumePaths({volName});
  if (paths.size() != 1) {
    throw cet::exception("H4BeamFileService") <<
        "Expected exactly one placement of BeamAxisVolume '" << volName <<
        "' in geometry " << geom->DetectorName() << ", found " << paths.size();
  }

  // Global transformation of the volume: product of the node matrices from
  // the top of the geometry down
  TGeoHMatrix toWorld;
  for (TGeoNode const * node : paths.front()) {
    toWorld.Multiply(node->GetMatrix());
  }

  double localOrigin[3] = {0., 0., 0.};
  double localZ[3] = {0., 0., 1.};
  double origin[3], axis[3];
  toWorld.LocalToMaster(localOrigin, origin);
  toWorld.LocalToMasterVect(localZ, axis);

  fBeamUtils.SetBeamAxis(TVector3(origin), TVector3(axis));

  const TVector3 & spot = fBeamUtils.GetBeamSpot();
  const TVector3 dir = fBeamUtils.GetBeamAxis();
  mf::LogInfo("H4BeamFileService") <<
      "Beam axis from geometry volume " << volName << ": theta = " <<
      dir.Theta()*180./TMath::Pi() << " deg, phi = " << dir.Phi()*180./TMath::Pi() <<
      " deg; crosses z = " << spot.Z() << " cm at x = " << spot.X() <<
      " cm, y = " << spot.Y() << " cm";
}

void dune::H4BeamFileService::OpenFile(const std::string & filename) {

  auto const & settings = fBeamUtils.GetSettings();

  if (settings.UseGeometryBeamAxis && !fBeamUtils.HasBeamAxis()) {
    SetBeamAxisFromGeometry();
  }

  std::cout << "Opening " << filename << std::endl;
  TFile * inputFile = TFile::Open(filename.c_str());
  // Check we have the file
  if(inputFile == 0x0){
      throw cet::exception("H4BeamFileService::OpenFile") <<
          "Input file " << filename << " cannot be read.\n";
  }

  for (auto const & p : fhicl::ParameterSetRegistry::get()) {
    if (p.second.has_key("source")) {
      if (p.second.has_key("source.firstSubRun")) {
        fSubRun = p.second.get<int>("source.firstSubRun");
        std::cout << "firstSubRun: " << fSubRun << std::endl;
      }
      if (p.second.has_key("source.firstRun")) {
        fRun = p.second.get<int>("source.firstRun");
        std::cout << "firstRun: " << fRun << std::endl;
        fOverrideRun = true;
      }
    }
  }

  if (!fOverrideRun) {
    const int first_pos = filename.find_last_of("_")+1;
    const int last_pos = filename.find_last_of(".");
    std::cout << "Getting run " <<
                 last_pos << " " <<
                 first_pos << " " <<
                 filename.substr(
                   first_pos, last_pos - first_pos) << std::endl;

    fRun = std::stoul(filename.substr(
      first_pos,
      last_pos - first_pos));
  }

  TTree *frontFaceTree = (TTree*)inputFile->Get(settings.NP04frontTreeName.c_str());
  std::cout << "Front face tree: " << frontFaceTree << std::endl;
  // Fill all potential events from the NP04front tree
  fBeamUtils.FillParticleMaps(frontFaceTree, (*fAllBeamEvents.get()));

  //// Now search for trigger events
  (*fFinalTriggeredEventIDs.get()) = fBeamUtils.FindTriggeredEvents(
      inputFile, settings.TRIG1TreeName, settings.TRIG2TreeName, (*fAllBeamEvents.get()));
  std::cout << "Proto trigger list has " << fFinalTriggeredEventIDs->size() <<
               " events" << std::endl;

  if (settings.CheckCenterlineRotation) {
    const double offset = fBeamUtils.CheckCenterlineRotation(
        *fFinalTriggeredEventIDs, *fAllBeamEvents);
    if (offset < 0.) {
      mf::LogWarning("H4BeamFileService") <<
          "CheckCenterlineRotation: no triggered particles to compare in " << filename;
    }
    else if (offset > settings.CenterlineCheckTolerance) {
      mf::LogWarning("H4BeamFileService") <<
          "CheckCenterlineRotation: TRIG2 and front-face directions differ by " <<
          offset << " mrad (tolerance " << settings.CenterlineCheckTolerance <<
          " mrad) in " << filename << ". Refit CenterlineRotation with "
          "fit_centerline_rotation.py";
    }
    else {
      mf::LogInfo("H4BeamFileService") <<
          "CheckCenterlineRotation: TRIG2 and front-face directions differ by " <<
          offset << " mrad";
    }
  }

  // For triggered events, we now need to attach the other instrument information
  std::vector<std::string> otherInstrumentTreeNames = {
    settings.TOF1TreeName,
    settings.BPROF1TreeName,
    settings.BPROF2TreeName,
    settings.BPROF3TreeName
  };
  if (!settings.IsNP02)
    otherInstrumentTreeNames.push_back(settings.BPROFEXTTreeName);
  otherInstrumentTreeNames.push_back(settings.BPROF4TreeName);

  for(const std::string &treeName : otherInstrumentTreeNames){
    TTree *instrumentTree = (TTree*)inputFile->Get(treeName.c_str());
    fBeamUtils.FillInstrumentInformation((*fFinalTriggeredEventIDs.get()),
                                         instrumentTree,
                                         (*fAllBeamEvents.get()));
    std::cout << " - Finished adding information from " << treeName <<
                 std::endl;
  }
  std::cout << "Final trigger list has " <<
               fFinalTriggeredEventIDs->size() << " events" << std::endl;

  inputFile->Close();
}

void dune::H4BeamFileService::Reset() {
  if (fAllBeamEvents)
    fAllBeamEvents->clear();
  if (fFinalTriggeredEventIDs)
    fFinalTriggeredEventIDs->clear();
}


DEFINE_ART_SERVICE(dune::H4BeamFileService)
