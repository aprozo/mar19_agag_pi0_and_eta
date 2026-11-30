#ifndef __PHOTON_TREE__
#define __PHOTON_TREE__
// Reader of the photon trees written by exp_sim_to_photons (one row per photon, events grouped by newEvent/multPhoton).
#include "TChain.h"
#include "TFile.h"
#include "TH1.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TString.h"
#include <vector>
#include <iostream>

struct PID {
	Float_t newEvent, multTofRpc, multEmc, multPhoton, centBin,
	        targetBin, beamTime, RPlanePhi, impPar, emc_mq, qualityDTime, betaCand,
	        sector, cell, size, beta, energy, time, xpos, ypos, zpos, track, trackParent, mom_kine, idParent;
};

const Int_t kMaxCells = 32;
struct Row {
	PID pid;
	Int_t nc = 0;                       // cells in cluster
	Float_t ctot[kMaxCells], ccell[kMaxCells]; // ToT and cell index (0..162) of each cell
	Float_t edst = 0;                   // cluster energy from DST
	Float_t psiGen = -1000;             // generator reaction plane (sim)
	Float_t ppar[3] = { 0, 0, 0 };      // momentum of the primary pi0/eta parent (sim trees that have the branch) [MeV/c]
	UInt_t evtSel = 0;                  // HParticleEvtInfo selector word (trees with the branch; hasEvt())
	Int_t nStart = -1;                  // getNStartCluster(): additional START clusters
	Float_t trkAng = 180;               // smallest angle to a used track [deg] (trees with the branch; hasTrk())
};

class PhotonTree {
public:
	PhotonTree(const TString & commaList) : chain("nt") {
		TObjArray * arr = commaList.Tokenize(",");
		for (Int_t i = 0; i < arr->GetEntries(); i++) {
			files.push_back(((TObjString *) arr->At(i))->GetString());
			chain.AddFile(files.back());
		}
		delete arr;
		chain.SetBranchAddress("pid", &row.pid.newEvent);
		hasCells = chain.GetBranch("nc") != nullptr;
		if (hasCells) {
			chain.SetBranchAddress("nc", &row.nc);
			chain.SetBranchAddress("ctot", row.ctot);
			chain.SetBranchAddress("ccell", row.ccell);
			chain.SetBranchAddress("edst", &row.edst);
			chain.SetBranchAddress("psiGen", &row.psiGen);
		}
		hasPar = chain.GetBranch("ppar") != nullptr;
		if (hasPar) chain.SetBranchAddress("ppar", row.ppar);
		hasEvtB = chain.GetBranch("evtSel") != nullptr && chain.GetBranch("nStart") != nullptr;
		if (hasEvtB) { chain.SetBranchAddress("evtSel", &row.evtSel); chain.SetBranchAddress("nStart", &row.nStart); }
		hasTrkB = chain.GetBranch("trkAng") != nullptr;
		if (hasTrkB) chain.SetBranchAddress("trkAng", &row.trkAng);
		n = chain.GetEntries();
	}
	// next event: photons (empty if the event has none), ev = event-level info. kFALSE at the end.
	Bool_t nextEvent(std::vector<Row> & photons, PID & ev) {
		photons.clear();
		if (i >= n) return kFALSE;
		chain.GetEntry(i++);
		ev = row.pid; evtSel = row.evtSel; nStart = row.nStart;
		const Int_t nPhot = (Int_t) row.pid.multPhoton;
		if (nPhot == 0) return kTRUE;
		photons.push_back(row);
		for (Int_t k = 1; k < nPhot && i < n; k++) {
			chain.GetEntry(i);
			if (row.pid.newEvent == 1) { std::cerr << "PhotonTree: truncated event at entry " << i << std::endl; break; }
			photons.push_back(row);
			i++;
		}
		return kTRUE;
	}
	Bool_t isSim() { if (n == 0) return kFALSE; chain.GetEntry(0); return row.psiGen > -999 || row.pid.mom_kine > 0; }
	// sum of a histogram over all input files (event counters, generated pi0, ...)
	TH1 * sum(const char * name) {
		TH1 * h = nullptr;
		for (auto & f : files) {
			TFile * in = TFile::Open(f);
			TH1 * hi = in ? (TH1 *) in->Get(name) : nullptr;
			if (hi) { if (!h) { h = (TH1 *) hi->Clone(); h->SetDirectory(0); } else h->Add(hi); }
			delete in;
		}
		return h;
	}
	Long64_t entries() const { return n; }
	Long64_t entry() const { return i; }
	Bool_t hasEvt() const { return hasEvtB; }
	Bool_t hasTrk() const { return hasTrkB; }
	UInt_t evtSel = 0; Int_t nStart = -1; // of the event last read
	std::vector<TString> files;
private:
	TChain chain;
	Row row;
	Bool_t hasCells = kFALSE; Bool_t hasPar = kFALSE; Bool_t hasEvtB = kFALSE, hasTrkB = kFALSE;
	Long64_t i = 0, n = 0;
};
#endif
