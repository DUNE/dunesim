#!/usr/bin/env python
"""Derive the G4beamline centerline -> front-face rotation for ProtoDUNETriggeredBeam.

The beam monitors (BPROF*, TRIG*) in the G4beamline output are recorded in the
"centerline" frame that follows the beamline, whereas the detector front face
(NP04front / NP02front) is recorded in its own local frame. There is no field
between TRIG2 and the front face, so the momentum of a particle seen at both is
the same physical vector expressed in the two frames. A Kabsch fit over many
matched particles gives the rotation R_cl with

    p_front = R_cl * p_centerline

which is printed as the CenterlineRotation block used by H4BeamFileService:

    R_cl = R_y(YawY) * R_x(PitchX) * R_z(RollZ)      (angles in degrees)

i.e. the same order as TVector3::RotateZ(RollZ), then RotateX(PitchX), then
RotateY(YawY).

Usage:
    fit_centerline_rotation.py H4_file.root [--trig2 VirtualDetector/TRIG2]
                               [--front Detector/NP04front]
"""

import argparse
import sys

import numpy as np


def load(ROOT, filename, tree_name):
    df = ROOT.RDataFrame(tree_name, filename)
    cols = df.AsNumpy(["EventID", "TrackID", "Px", "Py", "Pz"])
    key = cols["EventID"].astype(np.int64) * 10_000_000 + cols["TrackID"].astype(np.int64)
    # Keep the first crossing of each track
    key, first = np.unique(key, return_index=True)
    mom = np.stack([cols["Px"], cols["Py"], cols["Pz"]], axis=1)[first].astype(np.float64)
    return key, mom


def rx(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def ry(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def rz(a):
    c, s = np.cos(a), np.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def decompose(R):
    """Return (yaw, pitch, roll) in radians with R = Ry(yaw) Rx(pitch) Rz(roll)."""
    z = R[:, 2]
    pitch = -np.arcsin(np.clip(z[1], -1, 1))
    yaw = np.arctan2(z[0], z[2])
    rem = (ry(yaw) @ rx(pitch)).T @ R  # = Rz(roll)
    roll = np.arctan2(rem[1, 0], rem[0, 0])
    return yaw, pitch, roll


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("filename")
    parser.add_argument("--trig2", default="VirtualDetector/TRIG2")
    parser.add_argument("--front", default="Detector/NP04front")
    parser.add_argument("--min-p", type=float, default=100.,
                        help="Minimum momentum [MeV/c] (default 100)")
    parser.add_argument("--max-dp", type=float, default=0.02,
                        help="Max fractional momentum change TRIG2 -> front (default 0.02)")
    args = parser.parse_args()

    import ROOT
    ROOT.gErrorIgnoreLevel = ROOT.kError

    k_trig, p_trig = load(ROOT, args.filename, args.trig2)
    k_front, p_front = load(ROOT, args.filename, args.front)
    _, i_trig, i_front = np.intersect1d(k_trig, k_front, assume_unique=True,
                                        return_indices=True)
    a = p_trig[i_trig]
    b = p_front[i_front]
    pa = np.linalg.norm(a, axis=1)
    pb = np.linalg.norm(b, axis=1)
    good = (pa > args.min_p) & (np.abs(pa - pb) / pa < args.max_dp)
    if good.sum() < 10:
        sys.exit(f"Only {good.sum()} matched particles; cannot fit")
    a = a[good] / pa[good, None]
    b = b[good] / pb[good, None]

    U, _, Vt = np.linalg.svd(a.T @ b)
    D = np.diag([1., 1., np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T

    resid = 1.e3 * np.arccos(np.clip(np.einsum("ij,ij->i", (R @ a.T).T, b), -1, 1))
    yaw, pitch, roll = decompose(R)
    z = R[:, 2]

    print(f"# {good.sum()} matched particles, median residual {np.median(resid):.3f} mrad")
    print(f"# Centerline z in front frame: ({z[0]:.6f}, {z[1]:.6f}, {z[2]:.6f}), "
          f"theta = {np.degrees(np.arccos(z[2])):.4f} deg, "
          f"phi = {np.degrees(np.arctan2(z[1], z[0])):.4f} deg")
    print("CenterlineRotation: {")
    print(f"  YawY:   {np.degrees(yaw):.5f}")
    print(f"  PitchX: {np.degrees(pitch):.5f}")
    print(f"  RollZ:  {np.degrees(roll):.5f}")
    print("}")


if __name__ == "__main__":
    main()
