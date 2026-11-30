#ifndef __ECALGEOM__
#define __ECALGEOM__
// HADES ECAL cell geometry (mar19 sim ascii Geometry_MAR19SIM_v4.txt): cells are 92x92x420 mm boxes on a 94 mm grid,
// all parallel to the module axis (non-projective); cell origin = centre of the FRONT face.
// module local: x = (col-8)*94, y = -622.244 + row*94, z = depth; lab = R*local + T (R row-major).
#include "TVector3.h"
#include "TMath.h"
struct EcalGeom {
	double R[6][9], T[6][3];
	EcalGeom() {
		const double r[6][12] = {
			{0.9999983, 0.0016926, 0.0008918, -0.0019124, 0.8725138, 0.4885865, 0.0000488, -0.4885872, 0.8725154, 0.764, 1077.675, 2098.080},
			{0.4950914, -0.7451021, -0.4468865, 0.8687873, 0.4302487, 0.2451408, 0.0096173, -0.5096168, 0.8603482, -954.123, 545.579, 2177.603},
			{-0.4970383, -0.7597581, -0.4191897, 0.8677223, -0.4369075, -0.2369997, -0.0030846, -0.4815383, 0.8764202, -962.268, -557.653, 2165.267},
			{-0.9999824, -0.0051685, -0.0029308, 0.0059414, -0.8704058, -0.4922998, -0.0000064, -0.4923087, 0.8704211, -5.800, -1076.220, 2094.995},
			{-0.4942256, 0.7448825, 0.4482089, -0.8692675, -0.4297832, -0.2442534, 0.0106925, -0.5103301, 0.8599126, 961.873, -567.079, 2189.602},
			{0.4983919, 0.7501122, 0.4346685, -0.8669471, 0.4328104, 0.2471383, -0.0027469, -0.5000067, 0.8660176, 969.185, 550.174, 2187.009},
		};
		for (int s = 0; s < 6; s++) { for (int i = 0; i < 9; i++) R[s][i] = r[s][i]; for (int i = 0; i < 3; i++) T[s][i] = r[s][9 + i]; }
	}
	static double locX(int raw) { return (raw % 17 - 8) * 94.; }
	static double locY(int raw) { return -622.244 + (raw / 17) * 94.; }
	TVector3 lab(int s, double x, double y, double z = 0) const {
		const double* a = R[s];
		return TVector3(a[0] * x + a[1] * y + a[2] * z + T[s][0], a[3] * x + a[4] * y + a[5] * z + T[s][1], a[6] * x + a[7] * y + a[8] * z + T[s][2]);
	}
	TVector3 axis(int s) const { return TVector3(R[s][2], R[s][5], R[s][8]); } // cell axis (module normal) in lab
	TVector3 cellLab(int s, int raw, double depth = 0) const { return lab(s, locX(raw), locY(raw), depth); }
	// lab point -> module local (inverse rotation = transpose)
	TVector3 local(int s, const TVector3& p) const {
		const double d[3] = {p.X() - T[s][0], p.Y() - T[s][1], p.Z() - T[s][2]}; const double* a = R[s];
		return TVector3(a[0] * d[0] + a[3] * d[1] + a[6] * d[2], a[1] * d[0] + a[4] * d[1] + a[7] * d[2], a[2] * d[0] + a[5] * d[1] + a[8] * d[2]);
	}
};
#endif
