// Systematic uncertainties of the eta yield (N(4pi), eta/pi0, pt spectra 0-30 % and per centrality, dN/dy 0-30 %).
//   root -l -b -q 'etasys.C+("<ana dir>")'   -> <ana dir>/eta_systematics.root
// Inputs: <ana>/<SET>/eta.root (sets with own histograms), <ana>/REF/eta_<FIT|THR|YR>_n.root (extraction variations, run_analysis.sh sys),
// <ana>/systematics.root (groups that change only the pi0). A group contributes the r.m.s. deviation of its variations.
// Track-angle sets use the gen2.3 simulation only: their reference is <ana>/sim_gen23/eta.root (REF data, gen2.3 simulation).
#include "TFile.h"
#include "TH1D.h"
#include "TSystem.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TSystemDirectory.h"
#include "TPRegexp.h"
#include "TMath.h"
#include <map>
#include <vector>
#include <iostream>

// participants (Glauber) 0-10, 10-20, 20-30 %: NPART_GLAUBER of the data-set conf
Double_t participants(Int_t iClass)
{
	TString all = gSystem->Getenv("NPART_GLAUBER") ? gSystem->Getenv("NPART_GLAUBER") : "";
	TObjArray * tokens = all.Tokenize(" ");
	if (tokens->GetEntries() < 3) { printf("etasys: NPART_GLAUBER not set\n"); gSystem->Exit(1); }
	const Double_t value = ((TObjString *) tokens->At(iClass))->String().Atof();
	delete tokens;
	return value;
}

TH1 * get(const TString & file, const char * name)
{
	TFile * f = TFile::Open(file);
	if (!f || f->IsZombie()) return nullptr;
	TH1 * h = (TH1 *) f->Get(name);
	if (h) h->SetDirectory(nullptr);
	f->Close();
	return h;
}

// SYS_SETS (environment, run_analysis.sh): the variation sets of the chain; unset: every <GROUP>_<n> directory
Bool_t inChain(const TString & s) { const char * e = gSystem->Getenv("SYS_SETS"); return !e || (" " + TString(e) + " ").Contains(" " + s + " "); }
void etasys(TString dir)
{
	const TString A = dir + "/";
	const Int_t nQ = 7;
	const char * quant[nQ] = { "hEtaMult", "hEtaPi0", "hEtaPt", "hEtaPt_c0", "hEtaPt_c1", "hEtaPt_c2", "hEtadNdy" };
	TH1 * ref[nQ];
	for (Int_t q = 0; q < nQ; q++) { ref[q] = get(A + "REF/eta.root", quant[q]); if (!ref[q]) { std::cerr << "no " << quant[q] << std::endl; return; } }
	std::map<TString, std::vector<std::pair<TString, TString>>> groups; // group -> (variation, reference)
	TSystemDirectory d("ana", A);
	TIter it(d.GetListOfFiles());
	while (TObject * o = it()) {
		const TString s = o->GetName();
		if (!TPRegexp("^[A-Z]+_[0-9]+$").MatchB(s) || !inChain(s) || gSystem->AccessPathName(A + s + "/eta.root")) continue;
		groups[TString(s(0, s.Last('_')))].push_back({ A + s + "/eta.root", s.BeginsWith("TRKANG") ? A + "sim_gen23/eta.root" : A + "REF/eta.root" });
	}
	for (Int_t i = 1; i <= 8; i++) groups["FIT"].push_back({ A + Form("REF/eta_FIT_%d.root", i), A + "REF/eta.root" });
	for (Int_t i = 1; i <= 3; i++) groups["THRESHOLD"].push_back({ A + Form("REF/eta_THR_%d.root", i), A + "REF/eta.root" });
	for (Int_t i = 1; i <= 2; i++) groups["YRANGE"].push_back({ A + Form("REF/eta_YR_%d.root", i), A + "REF/eta.root" });
	const Double_t kBetaCorr = 0.009; // relative error of the beta-cut correction (eta.log)
	TFile * out = TFile::Open(A + "eta_systematics.root", "RECREATE");
	std::vector<TString> names;
	std::vector<std::vector<Double_t>> table; // [group][bin of hEtaMult]
	TH1 * sys[nQ];
	for (Int_t q = 0; q < nQ; q++) {
		const Int_t nb = ref[q]->GetNbinsX();
		std::vector<Double_t> tot2(nb + 1, 0.);
		for (auto & g : groups) {
			if (q >= 2 && g.first == "YRANGE") continue; // another rapidity window is another spectrum
			std::vector<Double_t> s2(nb + 1, 0.); std::vector<Int_t> n(nb + 1, 0);
			for (auto & v : g.second) {
				TH1 * hv = get(v.first, quant[q]), * hr = v.second == A + "REF/eta.root" ? ref[q] : get(v.second, quant[q]);
				if (!hv || !hr) { printf("missing %s\n", v.first.Data()); continue; }
				for (Int_t b = 1; b <= nb; b++) {
					if (hr->GetBinContent(b) <= 0 || hv->GetBinContent(b) <= 0 || ref[q]->GetBinContent(b) <= 0) continue;
					const Double_t rel = hv->GetBinContent(b) / hr->GetBinContent(b) - 1;
					s2[b] += rel * rel; n[b]++;
				}
			}
			TH1 * hg = (TH1 *) ref[q]->Clone(Form("%s_sys_%s", quant[q], g.first.Data())); hg->Reset();
			std::vector<Double_t> row;
			for (Int_t b = 1; b <= nb; b++) { const Double_t r = n[b] ? TMath::Sqrt(s2[b] / n[b]) : 0; hg->SetBinContent(b, r); tot2[b] += r * r; row.push_back(r); }
			out->cd(); hg->Write();
			if (q == 0) { names.push_back(g.first); table.push_back(row); }
		}
		if (q == 1) { // groups that change only the pi0 multiplicity
			TFile * fs = TFile::Open(A + "systematics.root");
			TIter kt(fs->GetListOfKeys());
			while (TObject * k = kt()) {
				const TString kn = k->GetName();
				if (!kn.BeginsWith("hMult_sys_")) continue;
				const TString g = kn(10, 99);
				if (groups.count(g)) continue; // already in the per-set ratio
				TH1 * h = (TH1 *) fs->Get(kn);
				Double_t w = 0, m = 0;
				for (Int_t b = 1; b <= 3; b++) { tot2[b] += TMath::Power(h->GetBinContent(b), 2); m += h->GetBinContent(b); w++; }
				tot2[4] += TMath::Power(m / w, 2);
			}
		}
		sys[q] = (TH1 *) ref[q]->Clone(Form("%s_sys", quant[q]));
		for (Int_t b = 1; b <= nb; b++) sys[q]->SetBinError(b, ref[q]->GetBinContent(b) * TMath::Sqrt(tot2[b] + kBetaCorr * kBetaCorr));
		out->cd(); ref[q]->Write(quant[q]); sys[q]->Write();
	}
	printf("eta 4pi multiplicity, relative systematic contributions (0-10, 10-20, 20-30, 0-30 %%):\n");
	for (size_t i = 0; i < names.size(); i++) printf("  %-12s %5.1f%% %5.1f%% %5.1f%% %5.1f%%\n", names[i].Data(), 100 * table[i][0], 100 * table[i][1], 100 * table[i][2], 100 * table[i][3]);
	const char * cl[4] = { "00-10%", "10-20%", "20-30%", "00-30%" };
	for (Int_t b = 1; b <= 4; b++) printf("N_eta (4pi) %s: %.4f +- %.4f (stat) +- %.4f (sys)   eta/pi0 = %.4f +- %.4f +- %.4f\n", cl[b - 1], ref[0]->GetBinContent(b), ref[0]->GetBinError(b), sys[0]->GetBinError(b),
	                                   ref[1]->GetBinContent(b), ref[1]->GetBinError(b), sys[1]->GetBinError(b));
	for (Int_t b = 1; b <= 3; b++) printf("N_eta/A_part %s: (%.2f +- %.2f +- %.2f) x 1e-3\n", cl[b - 1], 1e3 * ref[0]->GetBinContent(b) / participants(b - 1), 1e3 * ref[0]->GetBinError(b) / participants(b - 1), 1e3 * sys[0]->GetBinError(b) / participants(b - 1));
	for (Int_t q = 2; q <= 5; q++) { printf("d2N/dpt dy (%s):", q == 2 ? "0-30%" : cl[q - 3]); for (Int_t b = 1; b <= 4; b++) printf("  %.0f MeV/c: (%.2f +- %.2f +- %.2f) x 1e-5", ref[q]->GetBinCenter(b), 1e5 * ref[q]->GetBinContent(b), 1e5 * ref[q]->GetBinError(b), 1e5 * sys[q]->GetBinError(b)); printf("\n"); }
	printf("dN/dy (0-30%%):"); for (Int_t b = 1; b <= ref[6]->GetNbinsX(); b++) printf("  %.2f: %.4f +- %.4f +- %.4f", ref[6]->GetBinCenter(b), ref[6]->GetBinContent(b), ref[6]->GetBinError(b), sys[6]->GetBinError(b)); printf("\n");
	out->Close();
}
