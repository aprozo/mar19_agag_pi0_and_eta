#ifndef __QUALITY__
#define __QUALITY__
// Data-driven run/sector/cell quality list (calibration input, corr_final/quality.txt) replacing the hard-coded beam-time windows of
// isGoodBeamTime (exp_setup_cells.h). Off unless QUALITY_FILE is set. File lines:
//   B t0 t1 mask n0 n1 n2   beam-time bin [t0, t1) (day.fraction): mask bit 6 (64) = events excluded, bit s (0-5) = sector s
//                           dropped (its photons are not used, the event is kept); n0..n2 = good events per centrality class
//   C t0 t1 sector cell     cell dead in [t0, t1): with QUALITY_CELLS 1 photons seeded in it or in one of its 8 neighbours are dropped
// Data: the event time selects the bin. Simulation / embedding: every event gets a bin drawn with the weights n_cent of
// the bins the mode accepts, and its sector and cell masks, so that the simulated acceptance follows the data.
// QUALITY_MODE 1: all bins that pass.
// day > 0 (QUALITY_DAY): only bins of that beam-time day (simulation with the masks of the embedding day, efficiency ratio).
// block > 0 (QUALITY_SIMBLOCK): the simulation takes a new bin only every `block` events and mixes only within the block;
// the bins of the blocks follow the data weights (all centralities) as a low-discrepancy sequence with a per-job start
// (setStream; a fixed seed gave every job the same few bins). With
// cell masks every bin has its own acceptance; drawn per event, the mixing pools combine photons of different masks and the
// mixed background no longer has the acceptance of the same-event pairs (background/mixed of the simulation rises at low mass).
#include "exp_setup_cells.h"
#include "TRandom3.h"
#include "TString.h"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <set>
#include <sstream>
#include <string>
#include <vector>
#include <iostream>

struct Quality {
	Bool_t on = kFALSE, useCells = kFALSE;
	Int_t mode = 0, day = 0;
	std::vector<Double_t> lo, hi;
	std::vector<Int_t> mask;
	std::vector<Double_t> cum[3], cumAll;       // cumulative weights of the accepted bins (simulation), per centrality and summed
	Long64_t block = 0, nSim = 0;
	Bool_t simEvent = kFALSE;
	std::vector<std::set<Int_t>> blocked;       // per bin: sector*163+cell of photons to drop (dead cells and their neighbours)
	Int_t cur = -1, blockBin = -1;              // bin of the current event; bin of the current block (simulation, block > 0)
	TRandom3 rnd{ 4357 };
	Double_t offset = 0; Long64_t nBlock = 0;   // simulation blocks: start of the low-discrepancy sequence, blocks drawn so far
	// per-job stream (e.g. the input file list): different bins in every job, reproducible
	void setStream(const TString & key) { const UInt_t h = key.Hash(); offset = h / 4294967296.; rnd.SetSeed(h + 1); }

	Quality(const TString & file, Int_t mode_, Int_t cells, Int_t block_ = 0, Int_t day_ = 0) : mode(mode_), day(day_), block(block_) {
		if (!file.Length() || mode == 0) return;
		std::ifstream f(file.Data());
		if (!f) { std::cerr << "Quality: cannot open " << file << std::endl; exit(1); }
		std::string line; std::vector<Double_t> w[3];
		struct Dead { Double_t a, b; Int_t s, c; }; std::vector<Dead> dead;
		while (std::getline(f, line)) {
			std::istringstream is(line); std::string k; is >> k;
			if (k == "B") { Double_t a, b, n[3]; Int_t m; is >> a >> b >> m >> n[0] >> n[1] >> n[2]; lo.push_back(a); hi.push_back(b); mask.push_back(m); for (Int_t c = 0; c < 3; c++) w[c].push_back(n[c]); }
			else if (k == "C") { Dead d; is >> d.a >> d.b >> d.s >> d.c; dead.push_back(d); }
		}
		on = !lo.empty(); useCells = cells;
		blocked.resize(lo.size());
		if (useCells) for (auto & d : dead) for (size_t i = 0; i < lo.size(); i++) {
			if (lo[i] >= d.b || hi[i] <= d.a) continue;
			blocked[i].insert(d.s * 163 + d.c);
			for (Int_t k = 0; k < 8; k++) { const Int_t nb = getNearbyCell(d.c, k); if (nb >= 0) blocked[i].insert(d.s * 163 + nb); }
		}
		for (Int_t c = 0; c < 3; c++) {
			Double_t s = 0;
			for (size_t i = 0; i < lo.size(); i++) { if (accept(i, 0.5 * (lo[i] + hi[i]))) s += w[c][i]; cum[c].push_back(s); }
		}
		for (size_t i = 0; i < lo.size(); i++) cumAll.push_back(cum[0][i] + cum[1][i] + cum[2][i]);
		std::cout << "Quality: " << file << ", " << lo.size() << " bins, " << dead.size() << " dead-cell periods (" << (useCells ? "used" : "not used") << "), mode " << mode << (day > 0 ? Form(", day %d only", day) : "") << std::endl;
	}
	Bool_t accept(size_t i, Double_t t) const {
		if (mask[i] & 64) return kFALSE;
		if (day > 0 && (Int_t) std::floor(t) != day) return kFALSE;
		return kTRUE;
	}
	// kFALSE: skip the event. Simulation: draws the beam-time bin of the event.
	Bool_t event(Bool_t isSim, Int_t cent, Double_t t) {
		cur = -1; simEvent = isSim;
		if (isSim) {
			if (cent < 0 || cent > 2 || cum[cent].empty() || cum[cent].back() <= 0) return kFALSE;
			if (block > 0) {
				if (nSim++ % block == 0 || blockBin < 0) { // stratified over the data weights: Weyl sequence, per-job offset (setStream)
					const Double_t u = std::fmod(offset + 0.6180339887498949 * nBlock++, 1.);
					cur = std::upper_bound(cumAll.begin(), cumAll.end(), u * cumAll.back()) - cumAll.begin(); if (cur >= (Int_t) lo.size()) cur = lo.size() - 1; blockBin = cur; }
				cur = blockBin;
				return kTRUE;
			}
			const Double_t r = rnd.Rndm() * cum[cent].back();
			cur = std::upper_bound(cum[cent].begin(), cum[cent].end(), r) - cum[cent].begin();
			if (cur >= (Int_t) lo.size()) cur = lo.size() - 1;
			return kTRUE;
		}
		const Int_t i = std::upper_bound(lo.begin(), lo.end(), t) - lo.begin() - 1;
		if (i < 0 || t >= hi[i]) return kFALSE;   // time not covered by the list
		if (!accept(i, t)) return kFALSE;
		cur = i;
		return kTRUE;
	}
	// beam time of the current simulated event (centre of its bin); -1 without a list
	Float_t simTime() const { return cur >= 0 ? 0.5 * (lo[cur] + hi[cur]) : -1; }
	Bool_t photonOff(Int_t sec, Int_t cell) const {
		if (cur < 0) return kFALSE;
		if (mask[cur] & (1 << sec)) return kTRUE;
		return useCells && blocked[cur].count(sec * 163 + cell);
	}
	// mixing class of the acceptance: sector-drop pattern; simulation with blocks: the block (its cell masks), so that photons
	// with different masks are never mixed (pools that span blocks distorted background/mixed by up to 2 % at low mass)
	Long64_t mixKey() const { if (cur < 0) return 0; if (block > 0 && simEvent) return 64 + (nSim - 1) / block; return mask[cur] & 63; }
};
#endif
