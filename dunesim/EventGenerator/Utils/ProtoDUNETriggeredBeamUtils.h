#ifndef ProtoDUNETriggeredBeamUtils_h
#define ProtoDUNETriggeredBeamUtils_h

#include "TTree.h"
#include "TVector3.h"
#include "TRotation.h"
#include "TFile.h"
#include <iostream>
#include <map>
#include <string>
#include <vector>
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/Name.h"
#include "fhiclcpp/types/Comment.h"

namespace evgen {
// Simple struct to store the information for each particle at the front face
 struct BeamParticle {
   BeamParticle(){
     fTrackID=-999;
     fPDG=-999;
     fParentID=-999;
     fPosX = -999;
     fPosY = -999;
     fPosZ = -999;
     fPosT = -999;
     fMomX = -999;
     fMomY = -999;
     fMomZ = -999;
   };
   BeamParticle(int trackid, int pdg, int parentid, float posX, float posY, float posZ, float posT,
                float momX, float momY, float momZ){
     fTrackID = trackid;
     fPDG     = pdg;
     fParentID= parentid;
     fPosX    = posX;
     fPosY    = posY;
     fPosZ    = posZ;
     fPosT    = posT;
     fMomX    = momX;
     fMomY    = momY;
     fMomZ    = momZ;
   };
   void Print(){
     std::cout << "Particle " << fPDG << ": (" << fPosX << "," << fPosY << "," << fPosZ << "," << fPosT << ") "
                              << ": (" << fMomX << "," << fMomY << "," << fMomZ << ") " << std::endl;
   };
   int fTrackID, fPDG, fParentID;
   float fPosX, fPosY, fPosZ, fPosT;
   float fMomX, fMomY, fMomZ;
 };

 // Struct to contain the particles reaching the cryostat wall for each event
 // in the beam simulation files
 struct BeamEvent {
   BeamEvent(){
     fEventID = -999;
     fTriggerID = -999;
     fHasInteracted = false;
   }
   BeamEvent(int eventid){
     fEventID = eventid;
     fTriggerID = -999;
     fHasInteracted = false;
   };

   void AddParticle(BeamParticle particle){
     fParticlesFront.insert(std::make_pair(particle.fTrackID,particle));
   };

   int fEventID;

   // Map of particles to the track ID. Detector frame: cm, GeV/c
   std::map<int,BeamParticle> fParticlesFront;

   int fTriggerID;

   // Information for the triggered particle at each beamline instrument,
   // keyed by instrument name (tree name without the directory).
   // TRIG2 is converted to the detector frame (cm, GeV/c) because it is used
   // as the primary for events that interact before the front face. All other
   // instruments are left in the raw G4beamline centerline frame (mm, MeV/c),
   // which is what the fibre monitor emulation needs.
   std::map<std::string,BeamParticle> fTriggeredParticleInfo;

   // Some events can interact before between TRIG2 and NP04front
   bool fHasInteracted;
   std::vector<int> fSecondaryTrackIDs;
 };

 // Convenience struct to encapsulate all particles that would
 // deposit energy within one readout window of the TPC
 struct OverlaidTriggerEvent {

   OverlaidTriggerEvent(int trigID){
     fTriggerEventID = trigID;
   };

   void AddOverlay(int overlayID){
     fOverlayEventIDs.push_back(overlayID);
   };

   std::vector<int> fOverlayEventIDs;
   int fTriggerEventID;

 };

 // Coordinate frames used here:
 //  - centerline: G4beamline frame of the beam monitors (BPROF*, TRIG*),
 //                z along the beamline after the last bending magnet.
 //  - front:      local frame of the G4beamline NP04front/NP02front plane.
 //  - detector:   LArSoft detector frame.
 //
 //  front    = R_cl    * centerline   (CenterlineRotation, from the beam simulation)
 //  detector = R_shift * R_det * front
 //
 // R_det is the identity for NP04, and for NP02 maps the front frame onto
 // the NP02 axes. R_shift is the smallest rotation that takes the nominal
 // beam axis R_det*R_cl*z onto the requested beam axis: either the axis of a
 // geometry volume (e.g. the beam plug) or the nominal axis tilted by
 // BeamThetaShift/BeamPhiShift. The same R_shift*R_det is applied to the
 // front-face particles and to the beam monitors, so the two always agree.
 class ProtoDUNETriggeredBeamUtils {
  public:

   struct CenterlineRotationConfig {
     fhicl::Atom<double> YawY{fhicl::Name("YawY"),
       fhicl::Comment("Rotation about y [deg], applied last")};
     fhicl::Atom<double> PitchX{fhicl::Name("PitchX"),
       fhicl::Comment("Rotation about x [deg], applied second")};
     fhicl::Atom<double> RollZ{fhicl::Name("RollZ"),
       fhicl::Comment("Rotation about z [deg], applied first")};
   };

   // FHiCL schema, shared by H4BeamFileService and anything else that
   // needs to interpret the beam simulation files.
   struct Config {
     using Name = fhicl::Name;
     using Comment = fhicl::Comment;

     fhicl::Atom<std::string> TOF1TreeName{Name("TOF1TreeName")};
     fhicl::Atom<std::string> BPROF1TreeName{Name("BPROF1TreeName")};
     fhicl::Atom<std::string> BPROF2TreeName{Name("BPROF2TreeName")};
     fhicl::Atom<std::string> BPROF3TreeName{Name("BPROF3TreeName")};
     fhicl::Atom<std::string> TRIG1TreeName{Name("TRIG1TreeName")};
     fhicl::Atom<std::string> BPROFEXTTreeName{Name("BPROFEXTTreeName"),
       Comment("Not present in the H2 (NP02) beamline"), std::string("")};
     fhicl::Atom<std::string> BPROF4TreeName{Name("BPROF4TreeName")};
     fhicl::Atom<std::string> TRIG2TreeName{Name("TRIG2TreeName")};
     fhicl::Atom<std::string> NP04frontTreeName{Name("NP04frontTreeName"),
       Comment("Front face tree (NP04front or NP02front)")};

     fhicl::Atom<bool> IsNP02{Name("IsNP02"), false};
     fhicl::Atom<double> NP02Rotation{Name("NP02Rotation"),
       Comment("NP02: rotation about the G4beamline y axis [deg], applied before the "
               "axis mapping (detector x = y, detector y = -x)"),
       [this]{ return IsNP02(); }};

     fhicl::Atom<bool> ReduceNP04frontArea{Name("ReduceNP04frontArea"),
       Comment("Only keep front-face particles in a 10m x 10m box")};

     fhicl::Atom<double> BeamZ{Name("BeamZ"),
       Comment("z [cm] of the plane where the front face is centred")};

     fhicl::Atom<bool> UseGeometryBeamAxis{Name("UseGeometryBeamAxis"),
       Comment("true: beam axis (direction and x,y at BeamZ) from the axis of BeamAxisVolume "
               "in the detector geometry. false: from BeamX, BeamY and the nominal beam "
               "simulation direction")};
     fhicl::Atom<std::string> BeamAxisVolume{Name("BeamAxisVolume"),
       Comment("Geometry volume whose local z axis defines the beam axis (e.g. volBeamPlugMod)"),
       [this]{ return UseGeometryBeamAxis(); }};
     fhicl::Atom<double> BeamX{Name("BeamX"), Comment("x [cm] of the beam axis at BeamZ"),
       [this]{ return !UseGeometryBeamAxis(); }};
     fhicl::Atom<double> BeamY{Name("BeamY"), Comment("y [cm] of the beam axis at BeamZ"),
       [this]{ return !UseGeometryBeamAxis(); }};

     fhicl::Atom<double> BeamThetaShift{Name("BeamThetaShift"),
       Comment("Tilt [rad] of the beam axis in theta, on top of the chosen axis"), 0.};
     fhicl::Atom<double> BeamPhiShift{Name("BeamPhiShift"),
       Comment("Tilt [rad] of the beam axis in phi, on top of the chosen axis"), 0.};

     fhicl::Table<CenterlineRotationConfig> CenterlineRotation{Name("CenterlineRotation"),
       Comment("G4beamline centerline -> front face rotation, R = Ry(YawY) Rx(PitchX) Rz(RollZ). "
               "Derive with fit_centerline_rotation.py")};
     fhicl::Atom<bool> CheckCenterlineRotation{Name("CheckCenterlineRotation"),
       Comment("Compare TRIG2 and front-face directions of the triggered particles in each "
               "input file against CenterlineRotation, and warn if they disagree"),
       false};
     fhicl::Atom<double> CenterlineCheckTolerance{Name("CenterlineCheckTolerance"),
       Comment("Warning threshold for CheckCenterlineRotation [mrad]"),
       [this]{ return CheckCenterlineRotation(); }, 2.};

     fhicl::Atom<double> BPROFEXTPosZ{Name("BPROFEXTPosZ"), Comment("Centerline z [mm]")};
     fhicl::Atom<double> BPROF4PosZ{Name("BPROF4PosZ"), Comment("Centerline z [mm]")};
     fhicl::Atom<double> TRIG2PosZ{Name("TRIG2PosZ"), Comment("Centerline z [mm]")};
     fhicl::Atom<double> NP04frontPosZ{Name("NP04frontPosZ"), Comment("Centerline z [mm]")};
   };

   // Plain copy of the configuration values
   struct Settings {
     std::string TOF1TreeName, BPROF1TreeName, BPROF2TreeName, BPROF3TreeName,
                 TRIG1TreeName, BPROFEXTTreeName, BPROF4TreeName, TRIG2TreeName,
                 NP04frontTreeName;
     bool IsNP02;
     double NP02Rotation;
     bool ReduceNP04frontArea;
     double BeamZ;
     bool UseGeometryBeamAxis;
     std::string BeamAxisVolume;
     double BeamX, BeamY;
     double BeamThetaShift, BeamPhiShift;
     double CenterlineYawY, CenterlinePitchX, CenterlineRollZ;
     bool CheckCenterlineRotation;
     double CenterlineCheckTolerance;
     double BPROFEXTPosZ, BPROF4PosZ, TRIG2PosZ, NP04frontPosZ;
   };

   explicit ProtoDUNETriggeredBeamUtils(Config const & config);

   Settings const & GetSettings() const { return fSettings; };
   bool GetIsNP02() const { return fSettings.IsNP02; };

   // "VirtualDetector/TRIG2" -> "TRIG2"
   static std::string InstrumentName(std::string const & treeName) {
     return treeName.substr(treeName.find("/")+1);
   };

   // Set the beam axis (detector frame, cm). Must be called before any
   // conversion when UseGeometryBeamAxis is true. The beam spot is where the
   // axis crosses z = BeamZ.
   void SetBeamAxis(TVector3 const & point, TVector3 const & direction);
   bool HasBeamAxis() const { return fHasBeamAxis; };
   TVector3 const & GetBeamSpot() const { return fBeamSpot; };
   TVector3 GetBeamAxis() const { return fBMBasisZ; };

   // Fill the above maps and vector.
   void FillParticleMaps(TTree * frontFaceTree,
                         std::map<int, BeamEvent> & allBeamEvents);

   // Add the triggered particle information for a given instrument
   void FillInstrumentInformation(
       std::vector<int> &eventIDs, TTree *instrumentTree,
       std::map<int, BeamEvent> & allBeamEvents);

   // Front face (mm) -> detector frame (cm)
   void ConvertCoordinates(float & x, float & y, float & z) const;

   // Front face momentum (MeV/c) -> detector frame (GeV/c)
   void ConvertMomentum(float & momX, float & momY, float & momZ) const;

   // Beam monitor position (mm, centerline frame, monitor at centerline
   // z = zMonitor [mm]) -> detector frame (cm)
   TVector3 ConvertProfCoordinates(double x, double y, double zMonitor) const;

   // Beam monitor momentum (MeV/c, centerline frame) -> detector frame (GeV/c)
   TVector3 ConvertMonitorMomentum(double px, double py, double pz) const;

   // Move a detector-frame particle back along its own direction by the
   // distance along the beam axis between the front face and the monitor at
   // centerline z = zMonitor [mm]. Particles along the beam axis end up on
   // the monitor plane.
   void ShiftUpstreamToMonitor(BeamParticle & particle, double zMonitor) const;

   // Find trigger events
   std::vector<int> FindTriggeredEvents(
       TFile * inputFile, std::string trig1TreeName, std::string trig2TreeName,
       std::map<int, BeamEvent> & allBeamEvents);

   // Systematic angle [mrad] between the TRIG2 and front-face directions of
   // the triggered particles (magnitude of the mean unit-vector difference).
   // Tests CenterlineRotation against the input file.
   // Returns a negative value if no events could be compared.
   double CheckCenterlineRotation(std::vector<int> const & eventIDs,
                                  std::map<int, BeamEvent> const & allBeamEvents) const;

   // Monitor basis vectors in the detector frame
   TVector3 const & GetBMBasisX() const { return fBMBasisX; };
   TVector3 const & GetBMBasisY() const { return fBMBasisY; };
   TVector3 const & GetBMBasisZ() const { return fBMBasisZ; };

  private:
   // Nominal beam axis in the detector frame before R_shift
   TVector3 NominalAxis() const;
   void SetTargetAxis(TVector3 const & target);
   void CheckHasBeamAxis() const;

   Settings fSettings;

   TRotation fRCenterline;  // centerline -> front
   TRotation fRDet;         // front -> detector (unshifted)
   TRotation fRShift;       // detector -> shifted detector
   TRotation fRFront;       // front -> detector = fRShift * fRDet
   TRotation fRMonitor;     // centerline -> detector = fRFront * fRCenterline

   bool fHasBeamAxis = false;
   TVector3 fBeamSpot;
   TVector3 fBMBasisX;
   TVector3 fBMBasisY;
   TVector3 fBMBasisZ;
 };
}

#endif
