#ifndef __RPC_VETO__
#define __RPC_VETO__
// RPC veto of photon candidates: a cluster is charged if its RPC match is within the time window around the peak.
// Data, embedding and own sim DSTs (01_simulation_dst, data cluster settings) match with setRpcMatchParDTimeInNs(0,2): q in ns, |q| < 2.
// The official gen6 sim used the default 3-sigma match (q in sigma units); for it only, rpcVetoEmulation.root
// vetoes matched clusters with |q - mid| below the data matched fraction. Missing file: plain window (use for 01_simulation_dst sims).
#include "TFile.h"
#include "TH2.h"
#include "TMath.h"
#include "TString.h"
#include <iostream>
struct RpcVeto {
	Float_t mid, half;
	TH2 * hLimit = nullptr;
	// window mid +- windowCut around the matched-time peak: simulation -0.10 ns, data and embedding -0.30 ns
	RpcVeto(Bool_t isSim, Float_t windowCut, const TString & emulationFile, Bool_t emulate = kTRUE) {
		mid = isSim ? -0.10 : -0.30; half = windowCut;
		if (!isSim || !emulate) return;
		TFile * f = TFile::Open(emulationFile);
		if (!f || f->IsZombie()) { std::cout << "RpcVeto: no " << emulationFile << " -> simulation vetoed with its own matching" << std::endl; return; }
		hLimit = (TH2 *) f->Get("hQmax"); if (hLimit) hLimit->SetDirectory(0);
		delete f;
		if (hLimit) std::cout << "RpcVeto: simulation vetoed with the data matched fraction (" << emulationFile << ")" << std::endl;
	}
	// kTRUE: charged (reject)
	Bool_t vetoed(Float_t q, Float_t energy, Int_t cent) const {
		if (q < -50) return kFALSE;                          // no RPC match
		const Float_t d = TMath::Abs(q - mid);
		if (d >= half) return kFALSE;                        // match outside the window
		if (!hLimit) return kTRUE;
		const Int_t bx = TMath::Min(TMath::Max(hLimit->GetXaxis()->FindBin(energy), 1), hLimit->GetNbinsX());
		const Int_t by = TMath::Min(TMath::Max(cent + 1, 1), hLimit->GetNbinsY());
		return d < hLimit->GetBinContent(bx, by);
	}
};
#endif
