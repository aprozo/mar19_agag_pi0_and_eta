#ifndef __EFF__
#define __EFF__
// Data-driven single-photon efficiency ratio exp/sim vs photon energy and centrality (thesis 4.6, corr_exp/sim in eq. 4.5).
// Pair weight in data = 1/(r1*r2). Missing file: loaded() false (an error for data). Per sector (EFF_PER_SECTOR): hEffRatio_cent<c>_sec<s> where present.
#include "TFile.h"
#include "TH1.h"
#include "TString.h"
#include <iostream>
struct EffRatio {
	TH1 * h[3] = { nullptr, nullptr, nullptr }, * hs[3][6] = {};
	EffRatio(const TString & file, Bool_t perSector = kFALSE) {
		TFile * f = TFile::Open(file);
		if (!f || f->IsZombie()) { std::cout << "EffRatio: no " << file << std::endl; return; }
		for (Int_t c = 0; c < 3; c++) { h[c] = (TH1 *) f->Get(Form("hEffRatio_cent%d", c)); if (h[c]) h[c]->SetDirectory(0);
			for (Int_t k = 0; k < 6 && perSector; k++) { hs[c][k] = (TH1 *) f->Get(Form("hEffRatio_cent%d_sec%d", c, k)); if (hs[c][k]) hs[c][k]->SetDirectory(0); } }
		if (perSector) std::cout << "EffRatio: per-sector ratios " << (hs[0][2] ? "used" : "missing (sector-averaged ratio)") << std::endl;
		delete f;
	}
	Bool_t loaded() const { return h[0] && h[1] && h[2]; }
	Double_t ratio(Int_t cent, Double_t energy, Int_t sector = -1) const {
		if (cent < 0 || cent > 2 || !h[cent]) return 1;
		TH1 * x = sector >= 0 && sector < 6 && hs[cent][sector] ? hs[cent][sector] : h[cent];
		const Int_t b = TMath::Min(TMath::Max(x->FindBin(energy), 1), x->GetNbinsX());
		const Double_t r = x->GetBinContent(b);
		return r > 0.2 ? r : 1; // empty / meaningless bins: no correction
	}
};
#endif
