////////////////////////////////////////////////////////////////////////
// Class:       ProtoDUNETriggeredBeam
// Module Type: producer
// File:        ProtoDUNETriggeredBeam_module.cc
//
// Modified from the original ProtoDUNEBeam module to more accurately
// reflect what happens in reality. As such, it does not make use of
// the GoodParticle tree and uses the TRIG planes to work out which
// events are "Triggered" events
//
// The beam simulation file is read by H4BeamFileService, which also holds
// the beamline configuration and the coordinate transformations
// (evgen::ProtoDUNETriggeredBeamUtils). This module only builds the
// MCTruth and ProtoDUNEBeamEvent for each triggered event.
//
// Leigh Whitehead & Jake Calcutt
//
////////////////////////////////////////////////////////////////////////

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/SubRun.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Name.h"
#include "fhiclcpp/types/Comment.h"
#include "messagefacility/MessageLogger/MessageLogger.h"
#include "cetlib_except/exception.h"
#include "nusimdata/SimulationBase/MCTruth.h"
#include "nusimdata/SimulationBase/MCParticle.h"
#include "larcore/Geometry/Geometry.h"
#include "larcoreobj/SummaryData/RunData.h"
#include "lardataalg/Utilities/TrackingTypeUtils.h"
#include <memory>
#include <string>
#include <map>
#include <utility>
#include <vector>
#include "dunecore/DuneObj/ProtoDUNEBeamEvent.h"
// art extensions
#include "nurandom/RandomUtils/NuRandomService.h"
#include "art_root_io/TFileService.h"
#include <TTree.h>
#include <TVector3.h>
#include <TLorentzVector.h>
#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TMath.h>
#include "CLHEP/Random/RandFlat.h"

#include "dunesim/EventGenerator/Utils/ProtoDUNETriggeredBeamUtils.h"
#include "dunesim/EventGenerator/Utils/H4BeamFileService.h"

namespace evgen{

    class ProtoDUNETriggeredBeam : public art::EDProducer {
    public:

        // Module parameters only. The beamline geometry, tree names and
        // beam axis are configured in H4BeamFileService.
        struct Config {
          using Name = fhicl::Name;
          using Comment = fhicl::Comment;

          fhicl::Atom<float> Intensity{Name("Intensity"),
            Comment("Number of interactions on the secondary target in one spill")};
          fhicl::Atom<float> ReadoutWindow{Name("ReadoutWindow"),
            Comment("Readout window [ms]")};
          fhicl::Atom<float> BeamSpillLength{Name("BeamSpillLength"),
            Comment("SPS spill length [s]")};

          // Momentum spectrometer
          fhicl::Atom<float> L1{Name("L1")};
          fhicl::Atom<float> L2{Name("L2")};
          fhicl::Atom<float> L3{Name("L3")};
          fhicl::Atom<float> BeamBend{Name("BeamBend")};
          fhicl::Atom<float> LMag{Name("LMag")};
          fhicl::Atom<float> B{Name("B")};
          fhicl::Atom<double> NominalP{Name("NominalP"),
            Comment("Nominal beam momentum [GeV/c]")};

          fhicl::Atom<bool> SaveOutputTree{Name("SaveOutputTree"), false};
        };
        using Parameters = art::EDProducer::Table<Config>;

        explicit ProtoDUNETriggeredBeam(Parameters const & config);

        // Plugins should not be copied or assigned.
        ProtoDUNETriggeredBeam(ProtoDUNETriggeredBeam const &) = delete;
        ProtoDUNETriggeredBeam(ProtoDUNETriggeredBeam &&) = delete;
        ProtoDUNETriggeredBeam & operator = (ProtoDUNETriggeredBeam const &) = delete;
        ProtoDUNETriggeredBeam & operator = (ProtoDUNETriggeredBeam &&) = delete;

        // Required functions.
        void produce(art::Event & e) override;
        void beginJob() override;
        void beginRun(art::Run& run) override;

    private:

        // Calculate how many overlay events we need.
        void CalculateNOverlays();

        // Group the events to overlay a number of background events on each trigger event
        OverlaidTriggerEvent GenerateOverlaidEvent(const int &trigEventID);

        // Generate a true event based on a single entry from the input tree.
        void GenerateTrueEvent(simb::MCTruth &mcTruth, const OverlaidTriggerEvent &overlayEvent, beam::ProtoDUNEBeamEvent & beamEvent);

        // Convert our BeamParticle struct into a MCParticle object
        simb::MCParticle BeamParticleToMCParticle(
            const BeamParticle &beamParticle, const int outputTrackID,
            const float triggerParticleTime, const int primaryStatus,
            const std::string process, const int motherID = -1);

        TVector3 ProjectToTPC(TVector3 firstPoint, TVector3 secondPoint);
        double GetPosition( short fiber );
        void MakeTracks( beam::ProtoDUNEBeamEvent & beamEvent );
        void MomentumSpectrometer( beam::ProtoDUNEBeamEvent & beamEvent );
        double MomentumCosTheta( double, double, double );

        // Fill all of the ProtoDUNEBeamEvent information from the beam simulation trigger event
        void SetBeamEvent(beam::ProtoDUNEBeamEvent & beamevt, const BeamEvent &triggerEvent);
        beam::FBM MakeFiberMonitor( float pos );

        std::string GetPrimaryEndProcess(const int &primary_pdg, const std::vector<int> & secondary_pdgs);
        std::string GetSecondaryProcess(const int &primary_pdg, const int &secondary_pdg);

        ProtoDUNETriggeredBeamUtils const & BeamUtils() {
          return fBeamFileService->GetBeamUtils();
        };
        ProtoDUNETriggeredBeamUtils::Settings const & BeamSettings() {
          return fBeamFileService->GetBeamUtils().GetSettings();
        };

        // Variables
        CLHEP::RandFlat fFlatRnd;

        // Distinguishes for running NP04 vs NP02
        bool fIsNP02;

        //Names of detectors in real life
        std::string DetNameBProf1X;
        std::string DetNameBProf1Y;
        std::string DetNameBProf2;
        std::string DetNameBProf3;
        std::string DetNameBProfExtX;
        std::string DetNameBProfExtY;
        std::string DetNameBProf4X;
        std::string DetNameBProf4Y;

        // Parameters from the .fcl file to deal with overlaying events
        float fIntensity; // Number of interactions on the secondary target per SPS spill
        float fReadoutWindow; // Readout window (needs to match the values used in the simulation) in milliseconds
        float fBeamSpillLength; // The SPS spill length in seconds

        float fLB;
        float fL1;
        float fL2;
        float fL3;
        float fBeamBend;

        float fLMag;
        double fNominalP;
        float fB;

        bool fSaveOutputTree;
        TTree * fOutputTree = nullptr;
        int fOutputPDG;
        int fOutputEvent;
        std::vector<int> fOutputSecondaryPDGs;
        double fOutputMomentum;
        double fOutputTrigDirX, fOutputTrigDirY, fOutputTrigDirZ;
        double fOutputBeamTrackDirX, fOutputBeamTrackDirY, fOutputBeamTrackDirZ;

        art::ServiceHandle<dune::H4BeamFileService> fBeamFileService;

        // Number of beam interactions to overlay.
        int fOverlays;
    };
}

// Create the random number generator
namespace {
  std::string const instanceName = "protoDUNEBeam";
}

using evgen::BeamParticle, evgen::BeamEvent, evgen::OverlaidTriggerEvent;

//---------------------------------------------------------------------------------
//----------------------------------------constructors-----------------------------
evgen::ProtoDUNETriggeredBeam::ProtoDUNETriggeredBeam(Parameters const & config)
  : EDProducer{config}
    // now create the engine (for example, use art); seed will be set
    // by calling declareEngine
  , fFlatRnd(createEngine(art::ServiceHandle<rndm::NuRandomService>{}->declareEngine(instanceName),
                          "HepJamesRandom", instanceName))
{
    // Call appropriate produces<>() functions here.
    produces< std::vector<simb::MCTruth> >();
    produces< sumdata::RunData, art::InRun >();
    produces< std::vector< beam::ProtoDUNEBeamEvent > >();

    fIsNP02 = BeamUtils().GetIsNP02();
    //Names of the detectors in real life
    if (fIsNP02) {
      DetNameBProf1X = "XBPF021655";
      DetNameBProf1Y = "";
      DetNameBProf2 = "XBPF021659";
      DetNameBProf3 = "XPBF";
      DetNameBProfExtX = "";
      DetNameBProfExtY = "";
      DetNameBProf4X = "XBPF021669";
      DetNameBProf4Y = "XBPF021670";//Dummy for now
    }
    else {
      DetNameBProf1X   = "XBPF022697";
      DetNameBProf1Y   = "XBPF022698";
      DetNameBProf2    = "XBPF022701";
      DetNameBProf3    = "XBPF022702";
      DetNameBProfExtX = "XBPF022707";
      DetNameBProfExtY = "XBPF022708";
      DetNameBProf4X   = "XBPF022716";
      DetNameBProf4Y   = "XBPF022717";
    }

    // Intensity variables
    fIntensity = config().Intensity();
    fReadoutWindow = config().ReadoutWindow();
    fBeamSpillLength = config().BeamSpillLength();

    fL1 = config().L1();
    fL2 = config().L2();
    fL3 = config().L3();
    fBeamBend = config().BeamBend();

    //New values for momentum spectrometer
    fLMag = config().LMag();
    fB    = config().B();
    fNominalP = config().NominalP();
    fLB = fB * fLMag * fNominalP / 7.;

    fSaveOutputTree = config().SaveOutputTree();
}

//-------------------------------------------------------------------------------------
void evgen::ProtoDUNETriggeredBeam::beginJob(){

    // Calculate the number of events to overlay
    CalculateNOverlays();

    if (fSaveOutputTree) {
      art::ServiceHandle<art::TFileService> tfs;
      fOutputTree = tfs->make<TTree>("tree", "");
      fOutputTree->Branch("PDG", &fOutputPDG);
      fOutputTree->Branch("Event", &fOutputEvent);
      fOutputTree->Branch("Momentum", &fOutputMomentum);
      fOutputTree->Branch("SecondaryPDGs", &fOutputSecondaryPDGs);
      // Direction of the triggered particle and of the reconstructed beam
      // monitor track (-999 if there is none), both in the detector frame
      fOutputTree->Branch("TrigDirX", &fOutputTrigDirX);
      fOutputTree->Branch("TrigDirY", &fOutputTrigDirY);
      fOutputTree->Branch("TrigDirZ", &fOutputTrigDirZ);
      fOutputTree->Branch("BeamTrackDirX", &fOutputBeamTrackDirX);
      fOutputTree->Branch("BeamTrackDirY", &fOutputBeamTrackDirY);
      fOutputTree->Branch("BeamTrackDirZ", &fOutputBeamTrackDirZ);
    }
}

//----------------------------------------------------------------------------------------

void evgen::ProtoDUNETriggeredBeam::beginRun(art::Run& run)
{
    // Grab the geometry object to see what geometry we are using
    art::ServiceHandle<geo::Geometry> geo;
    std::unique_ptr<sumdata::RunData> runcol(new sumdata::RunData(geo->DetectorName()));
    run.put(std::move(runcol), art::fullRun());
}

//--------------------------------------------------------------------------------------------
void evgen::ProtoDUNETriggeredBeam::produce(art::Event & e)
{
    // Define the truth collection for this event.
    auto truthcol = std::make_unique< std::vector<simb::MCTruth> >();

    std::unique_ptr<std::vector<beam::ProtoDUNEBeamEvent> > beamData(new std::vector<beam::ProtoDUNEBeamEvent>);

    simb::MCTruth truth;
    beam::ProtoDUNEBeamEvent beamEvent;

    // Group the events together: a triggered event with fOverlay background events
    OverlaidTriggerEvent overlayEvent = GenerateOverlaidEvent(
      fBeamFileService->GetCurrentEventID()
    );

    // Fill the MCTruth object
    fOutputEvent = e.id().event();
    GenerateTrueEvent(truth, overlayEvent, beamEvent);

    // Add the MCTruth to the vector
    truthcol->push_back(truth);

    // Finally, add the MCTruth to the event
    e.put(std::move(truthcol));

    beamData->push_back( beamEvent );
    e.put( std::move( beamData ) );

}

//--------------------------------------------------------------------------------------

// Group the events to overlay a number of background events on each trigger event
OverlaidTriggerEvent evgen::ProtoDUNETriggeredBeam::GenerateOverlaidEvent(const int &trigEventID)
{
  OverlaidTriggerEvent newTriggerEvent(trigEventID);
  // Look to see if any of these neighbouring events had particles
  for(int overlayID = trigEventID - (fOverlays / 2); overlayID < trigEventID + (fOverlays/2); ++overlayID){
    if (fBeamFileService->GetBeamEvents()->find(overlayID) ==
        fBeamFileService->GetBeamEvents()->end()) continue;

    newTriggerEvent.AddOverlay(overlayID);
  }

  return newTriggerEvent;
}

//-------------------------------------------------------------------------------------------------

void evgen::ProtoDUNETriggeredBeam::GenerateTrueEvent(simb::MCTruth &mcTruth, const OverlaidTriggerEvent &overlayEvent, beam::ProtoDUNEBeamEvent & beamEvent){

  // A single particle seems the most accurate description.
  mcTruth.SetOrigin(simb::kSingleParticle);

  // Get the actual triggered event first and the beam particle
  const BeamEvent & trigEvent = fBeamFileService->GetBeamEvents()->at(
      overlayEvent.fTriggerEventID);

  // We need to be slightly careful here... there are rare events where the pion decays between TRIG2 and NP04front
  BeamParticle trigParticle;
  int primaryStatus = 1; // 1 means track in G4, 0 means don't track
  if(!trigEvent.fHasInteracted){
    trigParticle = trigEvent.fParticlesFront.at(trigEvent.fTriggerID);
  }
  else{
    const std::string trig2Name =
        ProtoDUNETriggeredBeamUtils::InstrumentName(BeamSettings().TRIG2TreeName);
    trigParticle = trigEvent.fTriggeredParticleInfo.at(trig2Name);
    primaryStatus = 0;
  }

  std::cout << "- Generating event with trigger particle type " << trigParticle.fPDG << std::endl;

  // Time of the triggered particle (will make all times relative to this)
  const float triggerParticleTime = trigParticle.fPosT;

  // The track ID for primary particles in LArSoft should be negative. This is -1 for our triggered particle
  int trigOutputTrackID = -1*(mcTruth.NParticles() + 1);

  // Create the MCParticle for the triggered beam particle - NB the time offset sets T = 0 for this particle
  simb::MCParticle triggerParticle = BeamParticleToMCParticle(
      trigParticle, trigOutputTrackID, triggerParticleTime, primaryStatus, "primary");

  // Fill the ProtoDUNEBeamEvent here to store beamline information
  SetBeamEvent(beamEvent,trigEvent);
  std::cout << "  - Active? " << primaryStatus << std::endl;
  std::cout << "  - Located at " << triggerParticle.EndX() << " " <<
               triggerParticle.EndY() << " " << triggerParticle.EndZ() <<
               std::endl;

  std::vector<simb::MCParticle> secondaries;
  std::vector<int> secondary_pdgs;
  // Now we can add any secondaries produced in the interaction before NP04front
  if(trigEvent.fHasInteracted){
    int count = mcTruth.NParticles();
    for(const int &id : trigEvent.fSecondaryTrackIDs){
      trigOutputTrackID = -1*(count + 2);
      BeamParticle secondary = trigEvent.fParticlesFront.at(id);
      // Same offset as the trigger particle, so T is relative to the trigger
      simb::MCParticle secondaryParticle = BeamParticleToMCParticle(
          secondary, trigOutputTrackID, triggerParticleTime, 1,
          GetSecondaryProcess(trigParticle.fPDG, secondary.fPDG), triggerParticle.TrackId());
      secondaries.push_back(secondaryParticle);
      triggerParticle.AddDaughter(trigOutputTrackID);
      secondary_pdgs.push_back(secondary.fPDG);
      ++count;
    }
  }

  if(!secondaries.empty()){
    std::cout << "  - Trigger particle has daughters:";
    for (int i = 0; i < triggerParticle.NumberDaughters(); ++i) {
      std::cout << " " << triggerParticle.Daughter(i);
    }
    std::cout << std::endl;
  }

  // Add the trigger particle now that the hierarchy has been established
  if (trigEvent.fHasInteracted) {
    triggerParticle.SetEndProcess(
        GetPrimaryEndProcess(trigParticle.fPDG, secondary_pdgs));
  }
  mcTruth.Add(triggerParticle);
  // Now add all of the secondaries (if any)
  for (const simb::MCParticle & sec : secondaries) {
    mcTruth.Add(sec);
    std::cout << "  - Added secondary " << sec.TrackId() <<
                 " of type " << sec.PdgCode() << " with process " <<
                 sec.Process() <<
                 " from interacting primary " << triggerParticle.PdgCode() <<
                 " " << triggerParticle.Mother() << std::endl;
    std::cout << "  - Located at " << sec.EndX() << " " <<
                 sec.EndY() << " " <<
                 sec.EndZ() << std::endl;
  }

  // Now let's deal with all of the background events
  for(const int &eventID : overlayEvent.fOverlayEventIDs){
    // Each overlay event needs a base time within +/- fBeamWindow of the triggered beam event
    double baseTime = (fFlatRnd.fire() - 0.5)*2.0*(fReadoutWindow*1000.*1000.);
    // Special case for triggered event
    if(overlayEvent.fTriggerEventID == eventID) baseTime = triggerParticleTime;

    for (std::pair<int,BeamParticle> element : fBeamFileService->GetBeamEvents()->at(eventID).fParticlesFront){
      // Don't double count the trigger particle
      if(overlayEvent.fTriggerEventID == eventID && element.first == trigParticle.fTrackID) continue;
      BeamParticle particle = element.second;

      const int outputTrackID =  -1*(mcTruth.NParticles() + 1);
      // For background particles we need to "back-strapolate" them to BPROFEXT so that they can hit the CRT
      BeamUtils().ShiftUpstreamToMonitor(particle, BeamSettings().BPROFEXTPosZ);
      simb::MCParticle backgroundParticle = BeamParticleToMCParticle(particle,outputTrackID,baseTime,1,"primaryBackground");
      mcTruth.Add(backgroundParticle);
    }

  }

  std::cout << "Created event with " << mcTruth.NParticles() << " particles." << std::endl;

  if (fSaveOutputTree) {
    fOutputPDG = triggerParticle.PdgCode();
    fOutputMomentum = triggerParticle.P();
    fOutputSecondaryPDGs = secondary_pdgs;

    const TVector3 trigDir = triggerParticle.Momentum().Vect().Unit();
    fOutputTrigDirX = trigDir.X();
    fOutputTrigDirY = trigDir.Y();
    fOutputTrigDirZ = trigDir.Z();

    fOutputBeamTrackDirX = fOutputBeamTrackDirY = fOutputBeamTrackDirZ = -999.;
    if (!beamEvent.GetBeamTracks().empty()) {
      const auto dir = beamEvent.GetBeamTracks().front().StartDirection();
      fOutputBeamTrackDirX = dir.X();
      fOutputBeamTrackDirY = dir.Y();
      fOutputBeamTrackDirZ = dir.Z();
    }

    fOutputTree->Fill();
  }

}

//---------------------------------------------------------------------------------------

simb::MCParticle evgen::ProtoDUNETriggeredBeam::BeamParticleToMCParticle(
    const BeamParticle &beamParticle, const int outputTrackID,
    const float timeOffset, const int primaryStatus, const std::string process,
    const int motherID){

  simb::MCParticle newParticle(outputTrackID,beamParticle.fPDG,process, motherID, -1.0, primaryStatus);

  // Get the position four-vector
  const TLorentzVector pos(beamParticle.fPosX,beamParticle.fPosY,beamParticle.fPosZ,beamParticle.fPosT - timeOffset);

  // Get the mass to calculate the momentum four-vector
  const TDatabasePDG* databasePDG = TDatabasePDG::Instance();
  const TParticlePDG* definition = databasePDG->GetParticle(beamParticle.fPDG);
  const float mass = definition->Mass();
  const float energy = sqrt(mass*mass + TVector3(beamParticle.fMomX,beamParticle.fMomY,beamParticle.fMomZ).Mag2());

  const TLorentzVector mom(beamParticle.fMomX,beamParticle.fMomY,beamParticle.fMomZ,energy);

  // Add the single trajectory point to the MCParticle
  newParticle.AddTrajectoryPoint(pos,mom);
  return newParticle;
}

//---------------------------------------------------------------------------------------

std::string evgen::ProtoDUNETriggeredBeam::GetPrimaryEndProcess(
    const int &primary_pdg, const std::vector<int> &secondary_pdgs) {

  if (primary_pdg == 2212) {
    return "protonInelastic";
  }
  else if (primary_pdg == 211) {
    if (std::find(secondary_pdgs.begin(), secondary_pdgs.end(), -13) !=
        secondary_pdgs.end()) {
      return "Decay";
    }
    else {
      return "pi+Inelastic";
    }
  }
  else if (primary_pdg == -211) {
    if (std::find(secondary_pdgs.begin(), secondary_pdgs.end(), 13) !=
        secondary_pdgs.end()) {
      return "Decay";
    }
    else {
      return "pi-Inelastic";
    }
  }
  else if (primary_pdg == 321) {
    return "Decay";
  }

  return "default";
}

std::string evgen::ProtoDUNETriggeredBeam::GetSecondaryProcess(
    const int &primary_pdg, const int &secondary_pdg) {

  std::string preamble = "primary:";
  if (primary_pdg == 2212) {
    return preamble + "protonInelastic";
  }
  else if (primary_pdg == 211) {
    if (secondary_pdg == -13) {
      return preamble + "Decay";
    }
    else if (secondary_pdg == 211 || secondary_pdg == -211 ||
            secondary_pdg == 2212 || secondary_pdg == 2112 ||
            secondary_pdg > 2212 || secondary_pdg == 22) {
      return preamble + "pi+Inelastic";
    }
  }
  else if (primary_pdg == -211) {
    if (secondary_pdg == 13) {
      return preamble + "Decay";
    }
    else if (secondary_pdg == 211 || secondary_pdg == -211 ||
            secondary_pdg == 2212 || secondary_pdg == 2112 ||
            secondary_pdg > 2212 || secondary_pdg == 22) {
      return preamble + "pi-Inelastic";
    }
  }
  else if (primary_pdg == 321) {
    return preamble + "Decay";
  }

  std::cout << "Notice! Unknown secondary option " << primary_pdg << " " <<
               secondary_pdg << std::endl;
  return preamble + "default";
}

//----------------------------------------------------------------------------------

void evgen::ProtoDUNETriggeredBeam::CalculateNOverlays(){

    // The number of events to overlay is as follows:
    // N = Intensity * 2.0 * ReadoutWindow / BeamSpillLength
    fOverlays = fIntensity * (2.0 * fReadoutWindow / 1000.) / fBeamSpillLength;
    std::cout << "Number of overlays = " << fOverlays << std::endl;
}

//----------------------------------------------------------------------------------

void evgen::ProtoDUNETriggeredBeam::SetBeamEvent(beam::ProtoDUNEBeamEvent & beamevt, const BeamEvent &triggerEvent){

  using Utils = ProtoDUNETriggeredBeamUtils;
  auto const & settings = BeamSettings();

  // Instrument names
  const std::string tof1Name     = Utils::InstrumentName(settings.TOF1TreeName);
  const std::string bprof1Name   = Utils::InstrumentName(settings.BPROF1TreeName);
  const std::string bprof2Name   = Utils::InstrumentName(settings.BPROF2TreeName);
  const std::string bprof3Name   = Utils::InstrumentName(settings.BPROF3TreeName);
  const std::string bprof4Name   = Utils::InstrumentName(settings.BPROF4TreeName);
  const std::string trig2Name    = Utils::InstrumentName(settings.TRIG2TreeName);

  // TOF first
  const float trig2Time = triggerEvent.fTriggeredParticleInfo.at(trig2Name).fPosT;
  const float tof1Time  = triggerEvent.fTriggeredParticleInfo.at(tof1Name).fPosT;
  beamevt.SetTOFs(std::vector<double>{trig2Time - tof1Time});
  beamevt.SetTOFChans( std::vector<int>{ 0 } );
  beamevt.SetUpstreamTriggers( std::vector<size_t>{0} );
  beamevt.SetDownstreamTriggers( std::vector<size_t>{0} );
  beamevt.SetCalibrations( 0., 0., 0., 0. );
  beamevt.DecodeTOF();

  // Fibre monitors (raw centerline positions in mm)
  const BeamParticle &bprof1Particle = triggerEvent.fTriggeredParticleInfo.at(bprof1Name);
  const BeamParticle &bprof2Particle = triggerEvent.fTriggeredParticleInfo.at(bprof2Name);
  const BeamParticle &bprof3Particle = triggerEvent.fTriggeredParticleInfo.at(bprof3Name);
  const BeamParticle &bprof4Particle = triggerEvent.fTriggeredParticleInfo.at(bprof4Name);

  // (x,y) for BPROF1
  beamevt.SetFBMTrigger( DetNameBProf1X, MakeFiberMonitor( bprof1Particle.fPosX ) );
  if (!fIsNP02)
    beamevt.SetFBMTrigger( DetNameBProf1Y, MakeFiberMonitor( bprof1Particle.fPosY ) );
  // Just x for BPROF2 and BPROF3
  beamevt.SetFBMTrigger( DetNameBProf2, MakeFiberMonitor( bprof2Particle.fPosX ) );
  beamevt.SetFBMTrigger( DetNameBProf3, MakeFiberMonitor( bprof3Particle.fPosX ) );
  if (!fIsNP02) {
    // (x,y) for BPROFEXT
    const std::string bprofEXTName = Utils::InstrumentName(settings.BPROFEXTTreeName);
    const BeamParticle &bprofExtParticle = triggerEvent.fTriggeredParticleInfo.at(bprofEXTName);
    beamevt.SetFBMTrigger( DetNameBProfExtX, MakeFiberMonitor( bprofExtParticle.fPosX ) );
    beamevt.SetFBMTrigger( DetNameBProfExtY, MakeFiberMonitor( bprofExtParticle.fPosY ) );
  }
  // (x,y) for BPROF4
  beamevt.SetFBMTrigger( DetNameBProf4X, MakeFiberMonitor( bprof4Particle.fPosX ) );
  if (!fIsNP02)
    beamevt.SetFBMTrigger( DetNameBProf4Y, MakeFiberMonitor( bprof4Particle.fPosY ) );

  // Cherenkovs aren't simulated, so set to dummy values
  beam::CKov dummy;
  dummy.trigger = 0;
  dummy.pressure = 0.;
  dummy.timeStamp = 0.;
  beamevt.SetCKov0( dummy );
  beamevt.SetCKov1( dummy );

  // Trigger information
  beamevt.SetMagnetCurrent( 0. );
  beamevt.SetTimingTrigger( 12 );
  beamevt.SetActiveTrigger(0);
  beamevt.SetT0( std::make_pair(0.,0.) );

  // Do the beamline instrumentation reconstruction
  if (!fIsNP02)
    MakeTracks( beamevt );
  MomentumSpectrometer( beamevt );
}

//----------------------------------------------------------------------------------

beam::FBM evgen::ProtoDUNETriggeredBeam::MakeFiberMonitor( float pos ){
  beam::FBM theFBM;

  //I should probably just make this into
  //a constructor for the FBM...
  theFBM.ID = -1;
  theFBM.glitch_mask = {};
  std::uninitialized_fill( std::begin(theFBM.fiberData), std::end(theFBM.fiberData), 0. );
  std::uninitialized_fill( std::begin(theFBM.timeData), std::end(theFBM.timeData), 0. );
  theFBM.timeStamp = 0.;

  const short f = 96 -  short( floor(pos) ) - 1;
  theFBM.fibers[f] = 1;
  theFBM.active.push_back(f);
  theFBM.decoded = true;

  return theFBM;
}

//----------------------------------------------------------------------------------

double evgen::ProtoDUNETriggeredBeam::GetPosition( short fiber ){
  return ((96 - fiber) - .5);
}

//----------------------------------------------------------------------------------

void evgen::ProtoDUNETriggeredBeam::MakeTracks( beam::ProtoDUNEBeamEvent & beamEvent ){

  //We should only have one active fiber at a time
  //
  //Might need to ask Leigh, etc. if it's possible
  //to have multiple particles going through at the
  //same time. In which case -- try to implement it

  auto const & settings = BeamSettings();

  const short fx1 = beamEvent.GetFBM( DetNameBProfExtX ).active[0];
  const short fy1 = beamEvent.GetFBM( DetNameBProfExtY ).active[0];

  const double x1 = GetPosition( fx1 );
  const double y1 = GetPosition( fy1 );

  TVector3 pos1 = BeamUtils().ConvertProfCoordinates(x1, y1, settings.BPROFEXTPosZ);

  const short fx2 = beamEvent.GetFBM( DetNameBProf4X ).active[0];
  const short fy2 = beamEvent.GetFBM( DetNameBProf4Y ).active[0];

  const double x2 = GetPosition( fx2 );
  const double y2 = GetPosition( fy2 );

  TVector3 pos2 = BeamUtils().ConvertProfCoordinates(x2, y2, settings.BPROF4PosZ);

  std::vector< TVector3 > thePoints = { pos1, pos2, ProjectToTPC( pos1, pos2 ) };
  std::vector< TVector3 > theMomenta = {
    ( pos2 - pos1 ).Unit(),
    ( pos2 - pos1 ).Unit(),
    ( pos2 - pos1 ).Unit()
  };

  beamEvent.AddBeamTrack(
    recob::Track(
      recob::TrackTrajectory(recob::tracking::convertCollToPoint( thePoints ),
                             recob::tracking::convertCollToVector( theMomenta ),
                             recob::Track::Flags_t( thePoints.size() ),
                             false ),
      0, -1., 0, recob::tracking::SMatrixSym55(), recob::tracking::SMatrixSym55(), 1
    )
  );

}

//----------------------------------------------------------------------------------

TVector3 evgen::ProtoDUNETriggeredBeam::ProjectToTPC(TVector3 firstPoint, TVector3 secondPoint){
  const TVector3 dR = (secondPoint - firstPoint);

  const double deltaZ = -1.*secondPoint.Z();
  const double deltaX = deltaZ * (dR.X() / dR.Z());
  const double deltaY = deltaZ * (dR.Y() / dR.Z());

  TVector3 lastPoint = secondPoint + TVector3(deltaX, deltaY, deltaZ);
  return lastPoint;
}

//----------------------------------------------------------------------------------

void evgen::ProtoDUNETriggeredBeam::MomentumSpectrometer( beam::ProtoDUNEBeamEvent & beamEvent ){

  const short f1 = beamEvent.GetFBM( DetNameBProf1X ).active[0];
  const short f2 = beamEvent.GetFBM( DetNameBProf2 ).active[0];
  const short f3 = beamEvent.GetFBM( DetNameBProf3 ).active[0];

  const double x1 = -1.e-3 * GetPosition( f1 );
  const double x2 = -1.e-3 * GetPosition( f2 );
  const double x3 = -1.e-3 * GetPosition( f3 );

  const double cos_theta = MomentumCosTheta( x1, x2, x3 );
  const double momentum = 299792458.0*fLB/(1.E9 * acos(cos_theta));
  beamEvent.AddRecoBeamMomentum( momentum );

}

//----------------------------------------------------------------------------------

double evgen::ProtoDUNETriggeredBeam::MomentumCosTheta(double x1, double x2, double x3){
  const double a =  (x2*fL3 - x3*fL2)*cos(fBeamBend)/(fL3-fL2);

  const double numTerm = (a - x1)*( (fL3 - fL2)*tan(fBeamBend) + (x3 - x2)*cos(fBeamBend) ) + fL1*( fL3 - fL2 );

  const double denomTerm1 = sqrt( fL1*fL1 + (a - x1)*(a - x1) );
  const double denomTerm2 = sqrt( TMath::Power( ( (fL3 - fL2)*tan(fBeamBend) + (x3 - x2)*cos(fBeamBend) ),2)
                   + TMath::Power( ( (fL3 - fL2) ),2) );
  const double denom = denomTerm1 * denomTerm2;

  const double cosTheta = numTerm/denom;
  return cosTheta;
}


DEFINE_ART_MODULE(evgen::ProtoDUNETriggeredBeam)
