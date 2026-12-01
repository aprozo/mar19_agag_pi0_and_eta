#ifndef __CALIB__
#define __CALIB__
// Offline ECAL energy: exp  E = sum_cells c(cell) * [a0 + exp(a1 + a2*ToT)] * g(sector, time) * nonlin(E)   (thesis eq. 3.9, 3.11, 3.14)
//                      sim  E = E_DST / s(lead cell)
// Missing input file: that step is the identity.
#include "PhotonTree.h"
#include "EcalCellPar.h"
#include "TF1.h"
#include "TMath.h"
#include "TH2.h"
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

struct Calib {
	Bool_t sim = kFALSE, hasPar = kFALSE;
	// simulated non-leading cells below this threshold dropped offline [MeV]
	Double_t simCellThreshold = 50;
	Double_t dataCellThreshold = 0; // data: non-leading cells below this energy dropped [MeV] (dataCellThreshold.txt; 0 = off)
	Double_t lowCellAlpha = 0; // soft-cell correction of non-leading cells (data)
	EcalCellPar par[6][163];
	Double_t c[6][163], s[6][163];
	struct Period { Int_t s, c; Double_t t0, t1, a0, a1, a2; };
	std::vector<Period> periods;   // cells with another gain in a beam-time period (calibration: energyFit)
	Bool_t hasPeriod[6][163];
	TH2 * hTime = nullptr;         // energy scale vs (beam time, sector) from the pi0 peak (calibration: timeDepFit)
	TH1 * hNonlin = nullptr;
	TH1 * hNonlinSim = nullptr; // simulation: E_corr/E vs E (calibration: simFit)

	Calib(const TString & dir, Bool_t isSim, Bool_t usePeak = kTRUE, Bool_t useNonlin = kTRUE) : sim(isSim) {
		for (Int_t i = 0; i < 6; i++) for (Int_t j = 0; j < 163; j++) { c[i][j] = 1; s[i][j] = 1; hasPeriod[i][j] = kFALSE; }
		{ std::ifstream fa((dir + "/lowCellAlpha.txt").Data()); if (fa) fa >> lowCellAlpha; }
		{ std::ifstream ft((dir + "/dataCellThreshold.txt").Data()); if (ft) ft >> dataCellThreshold; }
		if (sim) {
			hNonlinSim = get(dir + "/simCorrEnergyEcal.root", "hNonlin");
			if (useNonlin) hNonlin = get(dir + "/NonlinearityPi0PeakEnergyCorrectionSim.root", "hEnergyCorrection");
			TH1 * h = get(dir + "/simCorrEnergyEcal.root", "correction");
			if (h) for (Int_t i = 0; i < 6; i++) for (Int_t j = 0; j < 163; j++) {
				const Double_t v = h->GetBinContent(i * 200 + j + 1);
				if (v > 0) s[i][j] = v;
			}
			return;
		}
		hasPar = readParams(dir + "/mar19EmcCalParNewEnergy.txt", par) == 0;
		std::ifstream fp((dir + "/mar19EmcCalParNewEnergyPeriods.txt").Data());
		std::string line;
		while (std::getline(fp, line)) {
			if (line.empty() || line[0] == '#') continue;
			Period p;
			if (std::istringstream(line) >> p.s >> p.c >> p.t0 >> p.t1 >> p.a0 >> p.a1 >> p.a2) { periods.push_back(p); hasPeriod[p.s][p.c] = kTRUE; }
		}
		if (usePeak) hTime = (TH2 *) get(dir + "/TimeDependence.root", "hScale");
		if (usePeak) {
			TH1 * h = get(dir + "/CorrFactorsPi0Peak.root", "AllCorrFactors1D");
			if (h) for (Int_t i = 0; i < 6; i++) {
				// cells without their own factor (not calibrated as leading cell, but neighbours in clusters): sector median
				std::vector<Double_t> fitted;
				for (Int_t j = 0; j < 163; j++) { const Double_t v = h->GetBinContent(i * 163 + j + 1); if (v > 0 && v != 1) fitted.push_back(v); }
				const Double_t med = fitted.empty() ? 1. : TMath::Median(fitted.size(), fitted.data());
				for (Int_t j = 0; j < 163; j++) { const Double_t v = h->GetBinContent(i * 163 + j + 1); c[i][j] = (v > 0 && v != 1) ? v : med; }
			}
		}
		if (useNonlin) hNonlin = get(dir + "/NonlinearityPi0PeakEnergyCorrection.root", "hEnergyCorrection");
	}
	Double_t nonlin(Double_t e) const {
		if (!hNonlin) return 1;
		const TAxis * ax = hNonlin->GetXaxis();
		return hNonlin->Interpolate(TMath::Min(TMath::Max(e, ax->GetBinCenter(1)), ax->GetBinCenter(ax->GetNbins())));
	}
	// ToT -> energy of one cell at a given beam time; < -1e5 if the cell is masked then
	Double_t cellEnergy(Int_t sec, Int_t cell, Double_t tot, Double_t beamTime) const {
		if (hasPeriod[sec][cell])
			for (const Period & p : periods) if (p.s == sec && p.c == cell && beamTime >= p.t0 && beamTime < p.t1)
				return p.a2 > 0 ? p.a0 + TMath::Exp(p.a1 + p.a2 * tot) : -1e6;
		const Params & p = par[sec][cell].newParams;
		return p.adc0 + TMath::Exp(p.adc1 + p.adc2 * tot);
	}
	Double_t timeScale(Int_t sec, Double_t beamTime) const {
		if (!hTime) return 1;
		const Double_t v = hTime->GetBinContent(hTime->GetXaxis()->FindBin(beamTime), sec + 1);
		return v > 0 ? v : 1;
	}
	// cluster energy; negative if a cell of the cluster is masked
	Float_t energy(const Row & r) const {
		const Int_t sec = (Int_t) r.pid.sector, cell = (Int_t) r.pid.cell;
		if (sim) {
			if (r.nc == 0) return r.edst / s[sec][cell]; // trees without cell energies
			Double_t e = 0;
			for (Int_t k = 0; k < r.nc; k++) if (k == 0 || r.ctot[k] / s[sec][cell] > simCellThreshold) e += r.ctot[k];
			e /= s[sec][cell];
			if (hNonlinSim) e *= hNonlinSim->Interpolate(TMath::Min(TMath::Max(e, 5.), 995.));
			return e * nonlin(e);
		}
		if (!hasPar || r.nc == 0) return r.pid.energy; // old trees without ToT
		Double_t e = 0;
		for (Int_t k = 0; k < r.nc; k++) { // every cell with its own pi0-peak factor
			Double_t ek = cellEnergy(sec, (Int_t) r.ccell[k], r.ctot[k], r.pid.beamTime);
			if (ek < -1e5) return -1;
			if (k > 0 && ek < 150) ek *= 1 - lowCellAlpha * (1 - ek / 150); // soft-cell correction; leading cell: lepton scale
			if (k > 0 && ek * c[sec][(Int_t) r.ccell[k]] < dataCellThreshold) continue;
			e += ek * c[sec][(Int_t) r.ccell[k]];
		}
		e *= timeScale(sec, r.pid.beamTime);
		return e * nonlin(e);
	}
	// number of cells, with the same cell threshold as in energy()
	Int_t size(const Row & r) const {
		if (!sim && dataCellThreshold > 0 && hasPar && r.nc > 0) { // data: threshold on the corrected non-leading cells
			const Int_t sec = (Int_t) r.pid.sector; Int_t n = 0;
			for (Int_t k = 0; k < r.nc; k++) { if (k == 0) { n++; continue; }
				Double_t ek = cellEnergy(sec, (Int_t) r.ccell[k], r.ctot[k], r.pid.beamTime); if (ek < -1e5) continue;
				if (ek < 150) ek *= 1 - lowCellAlpha * (1 - ek / 150);
				if (ek * c[sec][(Int_t) r.ccell[k]] >= dataCellThreshold) n++; }
			return n; }
		if (!sim || r.nc == 0) return (Int_t) r.pid.size;
		const Int_t sec = (Int_t) r.pid.sector, cell = (Int_t) r.pid.cell;
		Int_t n = 0;
		for (Int_t k = 0; k < r.nc; k++) if (k == 0 || r.ctot[k] / s[sec][cell] > simCellThreshold) n++;
		return n;
	}
private:
	static TH1 * get(const TString & file, const char * name) {
		TFile * f = TFile::Open(file);
		TH1 * h = (f && !f->IsZombie()) ? (TH1 *) f->Get(name) : nullptr;
		if (!h) { std::cout << "Calib: no " << name << " in " << file << " -> identity" << std::endl; return nullptr; }
		h->SetDirectory(0);
		delete f;
		return h;
	}
};
#endif
