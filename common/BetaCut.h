#ifndef __BETA_CUT__
#define __BETA_CUT__
// Photon velocity window per cell, energy bin and beam-time period: |beta - mean| < n*sigma (thesis 4.5).
#include "TFile.h"
#include "TH2.h"
#include "TString.h"
#include <iostream>
#include <vector>
#include "TMath.h"
// fine energy bins: the per-cell mean beta(E) is the residual time-walk correction for photons
const Int_t kBeamBins = 3, kBetaEBins = 12;
const Double_t kBetaEEdges[kBetaEBins + 1] = { 0, 100, 125, 150, 175, 200, 250, 300, 400, 500, 650, 800, 5000 };
inline Int_t getBeamBin(Float_t beamTime) { return beamTime < 74.4 ? 0 : (beamTime < 82.5 ? 1 : 2); } // sim (0) -> 0
inline Int_t getBetaEBin(Float_t e) { Int_t b = 0; while (b < kBetaEBins - 1 && e >= kBetaEEdges[b + 1]) b++; return b; }

struct BetaCut {
	TH2 * mean[kBeamBins] = { nullptr }, * sigma[kBeamBins] = { nullptr };
	Bool_t ok = kFALSE;
	// fill: cells without an own window take the median mean and sigma of the fitted cells of their sector in that energy bin
	// (simulation table: cells with too few simulated photons for a fit would otherwise lose all photons, while the data keep them)
	BetaCut(const TString & file, Bool_t fill = kFALSE) {
		TFile * f = TFile::Open(file);
		if (!f || f->IsZombie()) { std::cout << "BetaCut: no " << file << " -> no beta cut" << std::endl; return; }
		ok = kTRUE;
		for (Int_t b = 0; b < kBeamBins; b++) {
			mean[b]  = (TH2 *) f->Get(Form("hBetaMean_beam%d", b));
			sigma[b] = (TH2 *) f->Get(Form("hBetaSigma_beam%d", b));
			if (!mean[b] || !sigma[b]) { ok = kFALSE; continue; }
			mean[b]->SetDirectory(0); sigma[b]->SetDirectory(0);
			if (fill) { Int_t nf = 0;
				for (Int_t sec = 0; sec < 6; sec++) for (Int_t e = 1; e <= sigma[b]->GetNbinsY(); e++) {
					std::vector<Double_t> mu, sg;
					for (Int_t c = 0; c < 163; c++) { const Double_t v = sigma[b]->GetBinContent(sec * 163 + c + 1, e); if (v > 0) { sg.push_back(v); mu.push_back(mean[b]->GetBinContent(sec * 163 + c + 1, e)); } }
					if (sg.size() < 5) continue;
					const Double_t mm = TMath::Median(mu.size(), mu.data()), ms = TMath::Median(sg.size(), sg.data());
					for (Int_t c = 0; c < 163; c++) if (sigma[b]->GetBinContent(sec * 163 + c + 1, e) <= 0) { sigma[b]->SetBinContent(sec * 163 + c + 1, e, ms); mean[b]->SetBinContent(sec * 163 + c + 1, e, mm); nf++; }
				}
				if (b == 0) std::cout << "BetaCut: " << nf << " (cell, energy) entries of " << file << " from the sector median" << std::endl; }
		}
		delete f;
	}
	// kFALSE: no window for this cell, energy and beam period (photon rejected in the data); beamTime < 0: all periods
	Bool_t hasWindow(Int_t cellIdx, Float_t energy, Float_t beamTime) const {
		if (!ok) return kTRUE;
		for (Int_t b = 0; b < kBeamBins; b++) if ((beamTime < 0 || b == getBeamBin(beamTime)) && sigma[b]->GetBinContent(cellIdx + 1, getBetaEBin(energy) + 1) <= 0) return kFALSE;
		return kTRUE;
	}
	// distance from the photon peak in sigmas (1e9 if no table entry)
	Float_t nSigma(Int_t cellIdx, Float_t energy, Float_t beta, Float_t beamTime) const {
		if (!ok) return 0;
		const Int_t b = getBeamBin(beamTime), e = getBetaEBin(energy);
		const Double_t s = sigma[b]->GetBinContent(cellIdx + 1, e + 1);
		return s > 0 ? TMath::Abs(beta - mean[b]->GetBinContent(cellIdx + 1, e + 1)) / s : 1e9;
	}
};
#endif
