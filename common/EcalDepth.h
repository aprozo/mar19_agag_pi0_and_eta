#ifndef __ECAL_DEPTH__
#define __ECAL_DEPTH__
// Shower-depth placement of ECAL clusters. HEmcClusterF puts the cluster at the cell front face, but the cells are
// non-projective (module tilt 29-31 deg) and the shower centroid lies 80-120 mm deep: opening angles come out too large,
// more at high pt (pi0 peak 131.6 -> 136.6 MeV vs pt in data). The point is moved along the cell axis
// by t(E) = X0 (ln(E/Ec) + 0.5), X0 = 25.1 mm, Ec = 15 MeV (lead glass). Enabled by depthCorr.txt in the calibration
// directory (content: 1), so data and simulation of one calibration set are treated alike.
#include "EcalGeom.h"
#include "TString.h"
#include "TMath.h"
#include <fstream>
struct EcalDepth {
	Bool_t on = kFALSE;
	Double_t scale = 1; // fraction of the depth applied
	EcalGeom geo;
	// depthCorr.txt: "a" (same for simulation and data) or "a b": a = fraction for the simulation, b = for the data.
	// Electron tracks point to the cell positions of the data as they are, i.e. b = 0.
	EcalDepth(const TString & corrDir, Bool_t isSim = kTRUE) {
		std::ifstream f((corrDir + "/depthCorr.txt").Data()); Double_t a = 0, b = 0;
		if (f && (f >> a)) { if (!(f >> b)) b = a; scale = isSim ? a : b; on = scale != 0; }
	}
	static Double_t depth(Double_t e) { return e > 15. ? 25.1 * (TMath::Log(e / 15.) + 0.5) : 0.; }
	// direction (from the target) of a cluster at lab position x,y,z (front face) of sector s with energy e
	TVector3 point(Int_t s, Double_t x, Double_t y, Double_t z, Double_t e) const {
		TVector3 p(x, y, z); if (on && s >= 0 && s < 6) p += scale * depth(e) * geo.axis(s); return p;
	}
};
#endif
