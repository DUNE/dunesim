#ifndef H4BeamFileService_H
#define H4BeamFileService_H

#include "art/Framework/Services/Registry/ActivityRegistry.h"
#include "art/Framework/Services/Registry/ServiceMacros.h"
#include "fhiclcpp/ParameterSet.h"
#include "TFile.h"
#include "dunesim/EventGenerator/Utils/ProtoDUNETriggeredBeamUtils.h"

namespace dune
{

  class H4BeamFileService {

  friend class H4BeamInputDetail;

  public:
    // Configuration: see evgen::ProtoDUNETriggeredBeamUtils::Config
    explicit H4BeamFileService(fhicl::ParameterSet const& p, art::ActivityRegistry& areg);

    void OpenFile(const std::string & filename);

    std::map<int, evgen::BeamEvent> * GetBeamEvents() {
      return fAllBeamEvents.get();
    };
    std::vector<int> * GetEventIDs() {
      return fFinalTriggeredEventIDs.get();
    };

    int GetCurrentEventID() {
      return fFinalTriggeredEventIDs->at(fCurrentEvent);
    };

    void Reset();
    size_t GetSubRun() {
      return fSubRun;
    };
    size_t GetRun() {
      return fRun;
    };

    size_t GetCurrentEvent() {
      return fCurrentEvent;
    };

    evgen::ProtoDUNETriggeredBeamUtils & GetBeamUtils() {
      return fBeamUtils;
    };

  private:

    void IncrementEvent(int n=1) {fCurrentEvent += n;}

    // Set the beam axis in fBeamUtils from the geometry volume named by
    // BeamAxisVolume (when UseGeometryBeamAxis is true)
    void SetBeamAxisFromGeometry();

    size_t fCurrentEvent = 0;
    std::unique_ptr<std::map<int, evgen::BeamEvent>> fAllBeamEvents;
    std::unique_ptr<std::vector<int>> fFinalTriggeredEventIDs;
    evgen::ProtoDUNETriggeredBeamUtils fBeamUtils;
    size_t fRun;
    size_t fSubRun = 1;
    bool fOverrideRun = false;

  };

}

DECLARE_ART_SERVICE(dune::H4BeamFileService, LEGACY)


#endif
