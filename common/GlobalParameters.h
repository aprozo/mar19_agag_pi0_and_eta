#pragma once
// Analysis parameters: "KEY value [# comment]" lines, '#' comment lines. Defaults and meaning: parameters/REF.conf.
// A key missing in the file takes the fallback below (files written before REF.conf held every key) with a warning;
// MIDRAPIDITY then comes from the environment (datasets/<ds>.conf), N_PT_BINS has none (0: yields.C stops).
#include "TString.h"
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>

class GlobalParameters {
public:
	GlobalParameters(TString filename) {
		std::ifstream in(filename.Data());
		if (!in) std::cerr << "GlobalParameters: cannot open " << filename << std::endl;
		std::string line, key, val;
		std::map<std::string, std::string> m;
		while (std::getline(in, line)) {
			if (line.empty() || line[0] == '#') continue;
			std::istringstream is(line);
			if (is >> key >> val) m[key] = val;
		}
		TString missing;
		auto num = [&](const char * k, Double_t fallback) { if (m.count(k)) return atof(m[k].c_str()); missing += TString(" ") + k; return fallback; };
		auto str = [&](const char * k, char * dst) { if (m.count(k)) snprintf(dst, 256, "%s", m[k].c_str()); };
		RPC_TIME_CUT = num("RPC_TIME_CUT", 2.0); RPC_XY_CUT = num("RPC_XY_CUT", 10.); ENERGY_CUT = num("ENERGY_CUT", 100.);
		BETA_CUT = num("BETA_CUT", 1.); CLUSTER_SIZE_CUT = (Int_t) num("CLUSTER_SIZE_CUT", 3); ANGLE_CUT = num("ANGLE_CUT", 8.);
		SECTOR_0 = num("SECTOR_0", 0); SECTOR_1 = num("SECTOR_1", 1); SECTOR_2 = num("SECTOR_2", 1);
		SECTOR_3 = num("SECTOR_3", 0); SECTOR_4 = num("SECTOR_4", 1); SECTOR_5 = num("SECTOR_5", 1);
		N_PT_BINS = (Int_t) num("N_PT_BINS", 0); N_Y_BINS = (Int_t) num("N_Y_BINS", 10);
		N_PHI_BINS = (Int_t) num("N_PHI_BINS", 12); N_PT_FLOW_BINS = (Int_t) num("N_PT_FLOW_BINS", 4); N_Y_FLOW_BINS = (Int_t) num("N_Y_FLOW_BINS", 4);
		const char * envY = getenv("MIDRAPIDITY");
		MIDRAPIDITY = num("MIDRAPIDITY", envY ? atof(envY) : NAN);
		FIT_MIN = num("FIT_MIN", 40);
		BKG_MODEL = (Int_t) num("BKG_MODEL", 0); RSIM_PT = (Int_t) num("RSIM_PT", 0);
		EMB_ESIGMA = num("EMB_ESIGMA", 3.); CELL_THRESHOLD_SIM = num("CELL_THRESHOLD_SIM", 50.);
		Y_FIT_MIN = num("Y_FIT_MIN", 0.15); Y_FIT_MAX = num("Y_FIT_MAX", 0.65);
		NORM_MIN = num("NORM_MIN", 220.); NORM_MAX = num("NORM_MAX", 250.); WINDOW_SIGMA = num("WINDOW_SIGMA", 2.);
		str("PATH_TO_CORRECTION_DATA", PATH_TO_CORRECTION_DATA); str("PATH_TO_SECTOR_LIST", PATH_TO_SECTOR_LIST); str("CENTRALITY_FILE", CENTRALITY_FILE);
		str("EFF_RATIO_FILE", EFF_RATIO_FILE); str("EP_EFF_FILE", EP_EFF_FILE);
		PT_MIN = num("PT_MIN", 150.); BOLTZ2_R = num("BOLTZ2_R", 1.88); BOLTZ2_F = num("BOLTZ2_F", 0.36); CLOSURE_SMOOTH = (Int_t) num("CLOSURE_SMOOTH", 0);
		SIGNAL_SHAPE = (Int_t) num("SIGNAL_SHAPE", 0); TEMPLATE_NARROW = (Int_t) num("TEMPLATE_NARROW", 0); TEMPLATE_Y = (Int_t) num("TEMPLATE_Y", 0);
		BETA_SIM_FILL = (Int_t) num("BETA_SIM_FILL", 0); EFF_PER_SECTOR = (Int_t) num("EFF_PER_SECTOR", 0); BKG_POL = (Int_t) num("BKG_POL", -1);
		EVT_FLAGS_EXTRA = (UInt_t) strtoul(m.count("EVT_FLAGS_EXTRA") ? m["EVT_FLAGS_EXTRA"].c_str() : "0", nullptr, 0);
		if (!m.count("EVT_FLAGS_EXTRA")) missing += " EVT_FLAGS_EXTRA";
		NSTART_MAX = (Int_t) num("NSTART_MAX", -1); TRACK_ANGLE_MIN = num("TRACK_ANGLE_MIN", 0);
		str("QUALITY_FILE", QUALITY_FILE); QUALITY_CELLS = (Int_t) num("QUALITY_CELLS", 0); QUALITY_SIMBLOCK = (Int_t) num("QUALITY_SIMBLOCK", 0); QUALITY_DAY = (Int_t) num("QUALITY_DAY", 0);
		if (missing.Length()) std::cerr << "GlobalParameters: keys missing in " << filename << " (fallback values):" << missing << std::endl;
		if (std::isnan(MIDRAPIDITY)) std::cerr << "GlobalParameters: no MIDRAPIDITY in " << filename << " nor in the environment" << std::endl;
	}
	UInt_t EVT_FLAGS_EXTRA;                   // Particle::eEventSelect bits required in addition (data, embedding; trees with evtSel), e.g. 0x10040 =
	                                          // kNoSTART | kNoFlashMDC; 0: off
	Int_t NSTART_MAX;                         // getNStartCluster() <= NSTART_MAX (additional START clusters: 4 = NSTART <= 5); -1: off
	Float_t TRACK_ANGLE_MIN;                  // photons closer than this [deg] to a used track are dropped (all samples; trees with trkAng); 0: off
	char QUALITY_FILE[256] = "";              // run/sector/cell quality list (common/Quality.h; calibration input), required by the pair step
	Int_t QUALITY_CELLS;                      // 1: also drop photons at dead cells of the list (data and simulation)
	Int_t QUALITY_DAY;                        // > 0: only beam-time bins of this day (simulation with the dead-cell masks of the embedding day)
	Int_t QUALITY_SIMBLOCK;                   // > 0: simulation draws a beam-time bin every QUALITY_SIMBLOCK events (not per event), so that mixing pools
	                                          // hold events with the same cell masks, as in the time-ordered data; 0: one draw per event
	Bool_t sectorOn(Int_t s) const { const Bool_t on[6] = { SECTOR_0, SECTOR_1, SECTOR_2, SECTOR_3, SECTOR_4, SECTOR_5 }; return s >= 0 && s < 6 && on[s]; }

	Int_t N_PT_BINS, N_Y_BINS, N_PHI_BINS, N_Y_FLOW_BINS, N_PT_FLOW_BINS, CLUSTER_SIZE_CUT;
	Float_t RPC_TIME_CUT, RPC_XY_CUT, ENERGY_CUT, BETA_CUT, ANGLE_CUT, MIDRAPIDITY;
	Float_t CELL_THRESHOLD_SIM;               // offline threshold [MeV] on simulated non-leading cells (data: hardware, ~50 MeV)
	Int_t RSIM_PT;                            // 1: background/mixed ratio of the simulation in 4 pt ranges (BKG_MODEL 0; systematic variant), 0: pt-integrated
	Float_t FIT_MIN;                          // lower edge of the pi0 fit [MeV] (< 0: 70, model 2: 40)
	Int_t BKG_MODEL;                          // pi0 background: 0 mixed*R_sim*pol1, 1 mixed*pol1, 2 mixed*pol2 over 40-400 MeV
	Int_t BKG_POL;                            // order (1-3) of the polynomial that multiplies the mixed background; < 0: that of BKG_MODEL
	Int_t SIGNAL_SHAPE;                       // pi0 signal: 0 true-pair template of the simulation, 1 Crystal Ball (alpha, n from the simulated true pairs per pt bin;
	                                          // mean, sigma per pt bin from the rapidity-integrated fit), 2 Crystal Ball, mean and sigma free in every (y, pt) bin
	Int_t EFF_PER_SECTOR;                     // 1: embedding/simulation photon-efficiency ratio per sector (hEffRatio_cent<c>_sec<s>); 0: sector-averaged
	Int_t TEMPLATE_Y;                         // 1: signal template of each rapidity bin (true pairs of the bin, widened by up to two bins to 3000 pairs); 0: rapidity-integrated
	Int_t TEMPLATE_NARROW;                    // data template narrowed where the data core is narrower than the simulated one: 1 per pt bin, 2 per (y, pt) bin, 0: off
	Int_t BETA_SIM_FILL;                      // 1: simulated beta windows: cells without an own fit take the median of their sector and energy bin
	char EP_EFF_FILE[256] = "";               // emb.root with embVT<n>_c<cent>: event-plane dependence of the photon efficiency, weights of the flow histograms (data); empty: off
	Int_t CLOSURE_SMOOTH;                     // 1: closure as a straight line in pt; 2: times a straight line in rapidity
	Float_t BOLTZ2_R, BOLTZ2_F;               // two-slope Boltzmann with < 6 pt points: T2/T1 and fraction of the T2 component fixed (PARAMS of the conf)
	Float_t PT_MIN;                           // (y, pt) bins below this pt [MeV/c] are not used (S/B 1-4 %, not stable)
	Float_t EMB_ESIGMA;                       // |E - E_true| < EMB_ESIGMA * sigma_E in the single-photon efficiency (embedding, sim)
	Float_t Y_FIT_MIN, Y_FIT_MAX;             // rapidity range used for the 4pi multiplicity (well inside the acceptance)
	Float_t NORM_MIN, NORM_MAX, WINDOW_SIGMA; // mixed-event normalisation sideband [MeV], pi0 integration window [sigma]
	Bool_t SECTOR_0, SECTOR_1, SECTOR_2, SECTOR_3, SECTOR_4, SECTOR_5;
	char PATH_TO_CORRECTION_DATA[256] = "";
	char EFF_RATIO_FILE[256] = ""; // single-photon efficiency ratio exp/sim from embedding, made with the cuts of this set
	char PATH_TO_SECTOR_LIST[256] = "";      // sector file list (datasets/<ds>.conf)
	char CENTRALITY_FILE[256] = "";          // HParticleEvtChara parameters (datasets/<ds>.conf)
};
