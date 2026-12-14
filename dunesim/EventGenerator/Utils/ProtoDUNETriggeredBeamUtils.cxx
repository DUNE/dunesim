#include "ProtoDUNETriggeredBeamUtils.h"
#include "TMath.h"
#include "TVector3.h"
#include "cetlib_except/exception.h"

#include <algorithm>
#include <cmath>

namespace {
  constexpr double kDeg = TMath::Pi() / 180.;

  // Read the standard set of branches of a G4beamline tree
  struct G4BLBranches {
    float eventID, trackID, pdgCode, parentID;
    float posX, posY, posZ, posT;
    float momX, momY, momZ;

    void Attach(TTree * tree) {
      tree->SetBranchAddress("EventID",&eventID);
      tree->SetBranchAddress("TrackID",&trackID);
      tree->SetBranchAddress("PDGid",&pdgCode);
      tree->SetBranchAddress("ParentID",&parentID);
      tree->SetBranchAddress("x",&posX);
      tree->SetBranchAddress("y",&posY);
      tree->SetBranchAddress("z",&posZ);
      tree->SetBranchAddress("t",&posT);
      tree->SetBranchAddress("Px",&momX);
      tree->SetBranchAddress("Py",&momY);
      tree->SetBranchAddress("Pz",&momZ);
    }

    // Particle with the raw values of the current entry
    evgen::BeamParticle Raw() const {
      return evgen::BeamParticle(static_cast<int>(trackID), static_cast<int>(pdgCode),
                                 static_cast<int>(parentID), posX, posY, posZ, posT,
                                 momX, momY, momZ);
    }
  };
}

evgen::ProtoDUNETriggeredBeamUtils::ProtoDUNETriggeredBeamUtils(Config const & config) {
  auto & s = fSettings;
  s.TOF1TreeName      = config.TOF1TreeName();
  s.BPROF1TreeName    = config.BPROF1TreeName();
  s.BPROF2TreeName    = config.BPROF2TreeName();
  s.BPROF3TreeName    = config.BPROF3TreeName();
  s.TRIG1TreeName     = config.TRIG1TreeName();
  s.BPROFEXTTreeName  = config.BPROFEXTTreeName();
  s.BPROF4TreeName    = config.BPROF4TreeName();
  s.TRIG2TreeName     = config.TRIG2TreeName();
  s.NP04frontTreeName = config.NP04frontTreeName();

  s.IsNP02 = config.IsNP02();
  s.NP02Rotation = (s.IsNP02 ? config.NP02Rotation() : 0.);
  s.ReduceNP04frontArea = config.ReduceNP04frontArea();

  s.BeamZ = config.BeamZ();
  s.UseGeometryBeamAxis = config.UseGeometryBeamAxis();
  s.BeamAxisVolume = (s.UseGeometryBeamAxis ? config.BeamAxisVolume() : "");
  s.BeamX = (s.UseGeometryBeamAxis ? 0. : config.BeamX());
  s.BeamY = (s.UseGeometryBeamAxis ? 0. : config.BeamY());
  s.BeamThetaShift = config.BeamThetaShift();
  s.BeamPhiShift = config.BeamPhiShift();

  s.CenterlineYawY   = config.CenterlineRotation().YawY();
  s.CenterlinePitchX = config.CenterlineRotation().PitchX();
  s.CenterlineRollZ  = config.CenterlineRotation().RollZ();
  s.CheckCenterlineRotation = config.CheckCenterlineRotation();
  s.CenterlineCheckTolerance = (s.CheckCenterlineRotation ?
                                config.CenterlineCheckTolerance() : 0.);

  s.BPROFEXTPosZ  = config.BPROFEXTPosZ();
  s.BPROF4PosZ    = config.BPROF4PosZ();
  s.TRIG2PosZ     = config.TRIG2PosZ();
  s.NP04frontPosZ = config.NP04frontPosZ();

  // TRotation::RotateA left-multiplies, so this gives Ry * Rx * Rz
  fRCenterline.RotateZ(s.CenterlineRollZ * kDeg);
  fRCenterline.RotateX(s.CenterlinePitchX * kDeg);
  fRCenterline.RotateY(s.CenterlineYawY * kDeg);

  if (s.IsNP02) {
    // Rotate about the G4beamline vertical, then map the axes:
    // detector x = y, detector y = -x (a -90 deg rotation about z)
    fRDet.RotateY(s.NP02Rotation * kDeg);
    fRDet.RotateZ(-90. * kDeg);
  }

  if (!s.UseGeometryBeamAxis) {
    fBeamSpot = TVector3(s.BeamX, s.BeamY, s.BeamZ);
    SetTargetAxis(NominalAxis());
    fHasBeamAxis = true;
  }
}

TVector3 evgen::ProtoDUNETriggeredBeamUtils::NominalAxis() const {
  return fRDet * (fRCenterline * TVector3(0., 0., 1.));
}

void evgen::ProtoDUNETriggeredBeamUtils::SetBeamAxis(
    TVector3 const & point, TVector3 const & direction) {
  TVector3 dir = direction.Unit();
  if (dir.Z() < 0.) dir = -dir;
  if (std::abs(dir.Z()) < 1.e-6) {
    throw cet::exception("ProtoDUNETriggeredBeamUtils") <<
        "Beam axis is perpendicular to z; cannot find its crossing with z = BeamZ";
  }
  const double t = (fSettings.BeamZ - point.Z()) / dir.Z();
  fBeamSpot = point + t*dir;
  SetTargetAxis(dir);
  fHasBeamAxis = true;
}

void evgen::ProtoDUNETriggeredBeamUtils::SetTargetAxis(TVector3 const & axis) {
  // Optional tilt on top of the chosen axis
  TVector3 target = axis.Unit();
  target.SetTheta(target.Theta() + fSettings.BeamThetaShift);
  target.SetPhi(target.Phi() + fSettings.BeamPhiShift);

  // Smallest rotation taking the nominal axis onto the target
  const TVector3 nominal = NominalAxis().Unit();
  const TVector3 rotAxis = nominal.Cross(target);
  fRShift = TRotation();
  if (rotAxis.Mag() > 1.e-12) {
    fRShift.Rotate(nominal.Angle(target), rotAxis);
  }

  fRFront = fRShift * fRDet;
  fRMonitor = fRFront * fRCenterline;
  fBMBasisX = fRMonitor * TVector3(1., 0., 0.);
  fBMBasisY = fRMonitor * TVector3(0., 1., 0.);
  fBMBasisZ = fRMonitor * TVector3(0., 0., 1.);
}

void evgen::ProtoDUNETriggeredBeamUtils::CheckHasBeamAxis() const {
  if (!fHasBeamAxis) {
    throw cet::exception("ProtoDUNETriggeredBeamUtils") <<
        "Beam axis not set. With UseGeometryBeamAxis: true, SetBeamAxis must be "
        "called before converting coordinates";
  }
}

void evgen::ProtoDUNETriggeredBeamUtils::ConvertCoordinates(
    float & x, float & y, float & z) const {
  CheckHasBeamAxis();
  // Rigid placement of the front face plane (mm -> cm) about the beam spot
  const TVector3 pos = fBeamSpot + fRFront * TVector3(x/10., y/10., 0.);
  x = pos.X();
  y = pos.Y();
  z = pos.Z();
}

void evgen::ProtoDUNETriggeredBeamUtils::ConvertMomentum(
    float & px, float & py, float & pz) const {
  CheckHasBeamAxis();
  // MeV -> GeV
  const TVector3 mom = fRFront * TVector3(px/1000., py/1000., pz/1000.);
  px = mom.X();
  py = mom.Y();
  pz = mom.Z();
}

TVector3 evgen::ProtoDUNETriggeredBeamUtils::ConvertProfCoordinates(
    double x, double y, double zMonitor) const {
  CheckHasBeamAxis();
  // Offset from the front face centre along the centerline (mm -> cm)
  const TVector3 offset(x/10., y/10., (zMonitor - fSettings.NP04frontPosZ)/10.);
  return fBeamSpot + fRMonitor * offset;
}

TVector3 evgen::ProtoDUNETriggeredBeamUtils::ConvertMonitorMomentum(
    double px, double py, double pz) const {
  CheckHasBeamAxis();
  return fRMonitor * TVector3(px/1000., py/1000., pz/1000.);
}

void evgen::ProtoDUNETriggeredBeamUtils::ShiftUpstreamToMonitor(
    BeamParticle & particle, double zMonitor) const {
  const TVector3 pos(particle.fPosX, particle.fPosY, particle.fPosZ);
  const TVector3 dir = TVector3(particle.fMomX, particle.fMomY, particle.fMomZ).Unit();
  // Fixed path length: the distance along the beam axis between the
  // monitor and the front face (mm -> cm)
  const double length = (fSettings.NP04frontPosZ - zMonitor)/10.;
  const TVector3 newPos = pos - length*dir;
  particle.fPosX = newPos.X();
  particle.fPosY = newPos.Y();
  particle.fPosZ = newPos.Z();
}

void evgen::ProtoDUNETriggeredBeamUtils::FillParticleMaps(
    TTree * frontFaceTree, std::map<int, BeamEvent> & allBeamEvents){

  G4BLBranches b;
  b.Attach(frontFaceTree);

  // Loop over all particles and group them by events
  for(unsigned int p = 0; p < frontFaceTree->GetEntries(); ++p){

    frontFaceTree->GetEntry(p);

    // Don't consider nuclei here
    const int intPdgCode = static_cast<int>(b.pdgCode);
    if(intPdgCode > 10000) continue;

    // If this particle is travelling backwards then it won't hit the detector
    if(b.momZ < 0) continue;

    // Keep only those particles that might reach the detector. The box is
    // applied before the beam-axis rotation, so the selected particles do
    // not depend on the beam axis settings.
    if(fSettings.ReduceNP04frontArea){
      CheckHasBeamAxis();
      const double boxX = fBeamSpot.X() + b.posX/10.;
      const double boxY = fBeamSpot.Y() + b.posY/10.;
      if(boxX < -500 || boxX > 500) continue;
      if(boxY < -150 || boxY > 850) continue;
    }

    // Convert to detector coordinate system
    float posX = b.posX, posY = b.posY, posZ = b.posZ;
    ConvertCoordinates(posX,posY,posZ);

    // Convert momentum
    float momX = b.momX, momY = b.momY, momZ = b.momZ;
    ConvertMomentum(momX,momY,momZ);

    const int intEventID = static_cast<int>(b.eventID);
    BeamParticle newParticle(static_cast<int>(b.trackID), intPdgCode,
                             static_cast<int>(b.parentID),
                             posX, posY, posZ, b.posT, momX, momY, momZ);

    auto evIter = allBeamEvents.find(intEventID);
    if(evIter == allBeamEvents.end()){
      BeamEvent newBeamEvent(intEventID);
      newBeamEvent.AddParticle(newParticle);
      allBeamEvents.insert(std::make_pair(intEventID,newBeamEvent));
    }
    else{
      evIter->second.AddParticle(newParticle);
    }

  }

  std::cout << "Found " << allBeamEvents.size() << " potential events" << std::endl;

  // Reset the branch addresses as the variables are going out of scope
  frontFaceTree->ResetBranchAddresses();
}

void evgen::ProtoDUNETriggeredBeamUtils::FillInstrumentInformation(
    std::vector<int> &eventIDs, TTree *instrumentTree,
    std::map<int, BeamEvent> & allBeamEvents) {

  G4BLBranches b;
  b.Attach(instrumentTree);

  const std::string trig1Name = InstrumentName(fSettings.TRIG1TreeName);
  const std::string trig2Name = InstrumentName(fSettings.TRIG2TreeName);

  // Buffer all of the tree entries for trigger events
  std::map<const int,std::vector<unsigned int>> triggerIndices;
  std::map<const int,const int> trig1TrackIDs;
  std::map<const int,const int> trig2TrackIDs;
  std::map<const int,bool> foundTrackInEvent;
  for(const int &trigEventID : eventIDs){
    BeamEvent &event = allBeamEvents.at(trigEventID);
    trig1TrackIDs.insert(std::make_pair(trigEventID,event.fTriggeredParticleInfo.at(trig1Name).fTrackID));
    trig2TrackIDs.insert(std::make_pair(trigEventID,event.fTriggeredParticleInfo.at(trig2Name).fTrackID));
    foundTrackInEvent.insert(std::make_pair(trigEventID,false));
    triggerIndices.insert(std::make_pair(trigEventID,std::vector<unsigned int>()));
  }

  // Strip the first part of the tree name to get just the instrument name
  const std::string treeName = InstrumentName(instrumentTree->GetName());

  for(unsigned int p = 0; p < instrumentTree->GetEntries(); ++p){
    instrumentTree->GetEntry(p);
    // If this isn't a triggered event then move on
    const int thisEvent = static_cast<int>(b.eventID);
    if(triggerIndices.find(thisEvent) == triggerIndices.end()) continue;

    triggerIndices.at(thisEvent).push_back(p);
    const int thisParticle = static_cast<int>(b.trackID);
    if(trig2TrackIDs.at(thisEvent) == thisParticle){
      allBeamEvents.at(thisEvent).fTriggeredParticleInfo.insert(std::make_pair(treeName,b.Raw()));
      foundTrackInEvent.at(thisEvent) = true;
    }
  }

  for (auto it = eventIDs.begin(); it != eventIDs.end();) {
    const int ev = *it;
    if(foundTrackInEvent.at(ev)) {
      ++it;
      continue;
    }

    // If we didn't find TRIG2 particle, then look for the TRIG1 one
    for(const unsigned int index : triggerIndices.at(ev)){
      instrumentTree->GetEntry(index);
      if(trig1TrackIDs.at(ev) == static_cast<int>(b.trackID)){
        allBeamEvents.at(ev).fTriggeredParticleInfo.insert(std::make_pair(treeName,b.Raw()));
        foundTrackInEvent.at(ev) = true;
        break;
      }
    }

    if(foundTrackInEvent.at(ev)) {
      ++it;
      continue;
    }
    // In the rare case that we still don't have the particle, try the TRIG1 parent
    const int parentTrack = allBeamEvents.at(ev).fTriggeredParticleInfo.at(trig1Name).fParentID;
    for(const unsigned int index : triggerIndices.at(ev)){
      instrumentTree->GetEntry(index);
      if(parentTrack == static_cast<int>(b.trackID)){
        allBeamEvents.at(ev).fTriggeredParticleInfo.insert(std::make_pair(treeName,b.Raw()));
        foundTrackInEvent.at(ev) = true;
        break;
      }
    }

    if(!foundTrackInEvent.at(ev)){
      allBeamEvents.at(ev).fTriggerID = -999;
      // Remove this event from the input vector
      it = eventIDs.erase(it);
      std::cout << "Issue found with event " << ev << ". Removing it from the trigger list - " << eventIDs.size() << " remain" << std::endl;
    }
    else {
      ++it;
    }
  }

  instrumentTree->ResetBranchAddresses();
}

std::vector<int> evgen::ProtoDUNETriggeredBeamUtils::FindTriggeredEvents(
   TFile * inputFile, std::string trig1TreeName, std::string trig2TreeName,
   std::map<int, BeamEvent> & allBeamEvents) {

  TTree *trig1Tree = (TTree*)inputFile->Get(trig1TreeName.c_str());
  TTree *trig2Tree = (TTree*)inputFile->Get(trig2TreeName.c_str());

  const std::vector<int> allowedPDGs = {11,-11,13,-13,211,-211,321,-321,2212};
  auto isAllowed = [&allowedPDGs](float pdg) {
    return std::find(allowedPDGs.begin(), allowedPDGs.end(),
                     static_cast<int>(pdg)) != allowedPDGs.end();
  };

  G4BLBranches b;

  // Look at trigger two first to reduce computation
  b.Attach(trig2Tree);

  // Temporarily store the particle for events with particle in TRIG2. Just store
  // the first one if there are two
  std::map<int,BeamParticle> trig2Particles;

  for(unsigned int p = 0; p < trig2Tree->GetEntries(); ++p){

    trig2Tree->GetEntry(p);

    const int intEventID = static_cast<int>(b.eventID);

    // If this event didn't have any particles at NP04front then move on
    if(allBeamEvents.find(intEventID) == allBeamEvents.end()) continue;

    // Carry on if we already found a particle for this event
    if(trig2Particles.find(intEventID) != trig2Particles.end()) continue;

    // If the particle isn't of the type we want then move on
    if(!isAllowed(b.pdgCode)) continue;

    // TRIG2 is used as the primary for events that interact before the
    // front face, so convert it fully to the detector frame
    const TVector3 detPos = ConvertProfCoordinates(b.posX, b.posY, fSettings.TRIG2PosZ);
    const TVector3 detMom = ConvertMonitorMomentum(b.momX, b.momY, b.momZ);
    BeamParticle particle(static_cast<int>(b.trackID), static_cast<int>(b.pdgCode),
                          static_cast<int>(b.parentID),
                          detPos.X(), detPos.Y(), detPos.Z(), b.posT,
                          detMom.X(), detMom.Y(), detMom.Z());
    trig2Particles.insert(std::make_pair(intEventID,particle));
  }

  trig2Tree->ResetBranchAddresses();

  // Now look at TRIG1
  b.Attach(trig1Tree);

  std::map<int,BeamParticle> trig1Particles;
  for(unsigned int p = 0; p < trig1Tree->GetEntries(); ++p){

    trig1Tree->GetEntry(p);
    const int intEventID = static_cast<int>(b.eventID);

    // Move on if this event had no particle in TRIG2
    if(trig2Particles.find(intEventID) == trig2Particles.end()) continue;

    if(!isAllowed(b.pdgCode)) continue;

    trig1Particles.insert(std::make_pair(intEventID,b.Raw()));
  }

  // Add the particle information at TRIG1 and TRIG2 to the triggered events
  const std::string trig1TreeSubName = InstrumentName(trig1TreeName);
  const std::string trig2TreeSubName = InstrumentName(trig2TreeName);

  std::vector<int> trigEventIDs;
  for(auto const &element : trig1Particles){
    BeamEvent &event = allBeamEvents.at(element.first);
    // Check that this makes sense... the same particle or one particle is the parent of the other
    if((element.second.fTrackID != trig2Particles.at(element.first).fTrackID) &&
       (element.second.fTrackID != trig2Particles.at(element.first).fParentID)) continue;

    event.fTriggerID = trig2Particles.at(element.first).fTrackID;
    event.fTriggeredParticleInfo.insert(std::make_pair(trig1TreeSubName,element.second));
    event.fTriggeredParticleInfo.insert(std::make_pair(trig2TreeSubName,trig2Particles.at(element.first)));

    bool isTriggerEvent = false;
    // There is a rare case where the TRIG2 particle can decay before NP04front
    if(event.fParticlesFront.find(event.fTriggerID) == event.fParticlesFront.end()){
      event.fHasInteracted = true;
      // Find the child particle in the map
      std::cout << "- Candidate event " << trigEventIDs.size() << " trigger particle of type " << trig2Particles.at(element.first).fPDG << " not at the front face... searching for children" << std::endl;
      for(const std::pair<const int,BeamParticle> & partPair : event.fParticlesFront){
        if(partPair.second.fParentID == event.fTriggerID){
          std::cout << "  - Found child with PDG = " << partPair.second.fPDG << std::endl;
          event.fSecondaryTrackIDs.push_back(partPair.first);
          isTriggerEvent = true;
        }
      }
    }
    else{
      isTriggerEvent = true;
    }

    if(isTriggerEvent) trigEventIDs.push_back(element.first);
  }

  trig1Tree->ResetBranchAddresses();

  return trigEventIDs;
}

double evgen::ProtoDUNETriggeredBeamUtils::CheckCenterlineRotation(
    std::vector<int> const & eventIDs,
    std::map<int, BeamEvent> const & allBeamEvents) const {

  // Average the difference of the unit vectors: multiple scattering averages
  // out, leaving any systematic rotation between the two frames.
  const std::string trig2Name = InstrumentName(fSettings.TRIG2TreeName);
  TVector3 sumDiff(0., 0., 0.);
  size_t n = 0;
  for (const int ev : eventIDs) {
    const BeamEvent & event = allBeamEvents.at(ev);
    if (event.fHasInteracted) continue;
    auto front = event.fParticlesFront.find(event.fTriggerID);
    auto trig2 = event.fTriggeredParticleInfo.find(trig2Name);
    if (front == event.fParticlesFront.end() ||
        trig2 == event.fTriggeredParticleInfo.end()) continue;
    const TVector3 pFront(front->second.fMomX, front->second.fMomY, front->second.fMomZ);
    const TVector3 pTrig2(trig2->second.fMomX, trig2->second.fMomY, trig2->second.fMomZ);
    if (pFront.Mag() <= 0. || pTrig2.Mag() <= 0.) continue;
    // Skip particles that lost a lot of momentum in between
    if (std::abs(pFront.Mag() - pTrig2.Mag()) / pTrig2.Mag() > 0.02) continue;
    sumDiff += pFront.Unit() - pTrig2.Unit();
    ++n;
  }
  if (n == 0) return -1.;
  return 1.e3 * sumDiff.Mag() / n;
}
