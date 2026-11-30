// Flow systematics in integrated / merged bins (flowInt.C outputs of REF and the sets): per group r.m.s. of variation - REF,
// without and with Barlow (d^2 - |s_v^2 - s_r^2|), METHOD = quadrant estimator; cut groups on v(pt): shift fitted with a constant over pt.
// Also dv1/dy (line in y_cm, pt-integrated) per set. Prints value, stat, sys (no Barlow / Barlow / Barlow + smoothing), largest groups.
//   root -l -b -q 'flowSys.C+("flowint dir","tag","out.root")'      (flowint dir: REF and the sets of the chain)
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TSystem.h"
#include "TMath.h"
#include "TPRegexp.h"
#include "TObjString.h"
#include <map>
#include <set>
#include <vector>
#include <algorithm>

const std::set<TString> kCutGroups = { "BETA", "RPCTIME", "RPCXY", "ENERGY", "ANGLE", "CLUSTERSIZE", "TRKANG", "CELL" };

struct Q { TString name; Bool_t smooth; };
// SYS_SETS (environment, run_analysis.sh): the variation sets of the chain; unset: every <GROUP>_<n> file
Bool_t inChain(const TString & s) { const char * e = gSystem->Getenv("SYS_SETS"); return !e || (" " + TString(e) + " ").Contains(" " + s + " "); }

Double_t slope(TH1D * h, Double_t & e) { TGraphErrors g; for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinError(b) > 0) { g.SetPoint(g.GetN(), h->GetBinCenter(b), h->GetBinContent(b)); g.SetPointError(g.GetN() - 1, 0, h->GetBinError(b)); }
	TF1 f("fs", "pol1", 0, 1); if (g.GetN() < 3 || Int_t(g.Fit(&f, "QN"))) { e = 0; return 0; } e = f.GetParError(1); return f.GetParameter(1); }

void flowSys(TString dir, TString tag, TString outFile)
{
	std::map<TString, std::vector<TString>> groups;
	void * d = gSystem->OpenDirectory(dir); const char * e;
	while ((e = gSystem->GetDirEntry(d))) { TString s = e; if (!s.EndsWith(".root")) continue; s.ReplaceAll(".root", "");
		if (!TPRegexp("^[A-Z]+_[0-9]+$").MatchB(s) || !inChain(s)) continue; TString g = s(0, s.Last('_')); if (g == "NPT" || g == "NY" || g == "YRANGE") continue; groups[g].push_back(s); }
	gSystem->FreeDirectory(d);
	TFile * fr = TFile::Open(dir + "/REF.root");
	std::map<TString, TFile *> fs; for (auto & g : groups) for (auto & s : g.second) fs[s] = TFile::Open(dir + "/" + s + ".root");
	std::vector<Q> qs;
	for (Int_t c = 0; c < 4; c++) { qs.push_back({ Form("v1pt_std_c%d", c), kTRUE }); qs.push_back({ Form("v2pt_std_c%d", c), kTRUE }); qs.push_back({ Form("v1y_std_c%d", c), kFALSE }); }
	for (const char * n : { "v1fix_std", "v2fix_std", "v1confix_std", "v2confix_std" }) qs.push_back({ n, kFALSE });
	qs.push_back({ "v2int_std", kFALSE }); qs.push_back({ "v1int_std", kFALSE }); qs.push_back({ "v1con_std", kFALSE }); qs.push_back({ "v2con_std", kFALSE });
	TFile * out = new TFile(outFile, "RECREATE");
	auto barlow = [](Double_t dv, Double_t sv, Double_t sr) { return TMath::Max(dv * dv - TMath::Abs(sv * sv - sr * sr), 0.); };
	for (auto & q : qs) {
		TH1D * r = (TH1D *) fr->Get(q.name); if (!r) continue; const Int_t nb = r->GetNbinsX();
		TH1D * hNB = (TH1D *) r->Clone(q.name + "_sysNoBarlow"), * hB = (TH1D *) r->Clone(q.name + "_sysBarlow"), * hS = (TH1D *) r->Clone(q.name + "_sysSmooth");
		std::vector<Double_t> tNB(nb + 1, 0.), tB(nb + 1, 0.), tS(nb + 1, 0.); std::map<TString, std::vector<Double_t>> gS;
		auto addGroup = [&](const TString & g, const std::vector<TH1D *> & vars, Bool_t cut) {
			std::vector<Double_t> nb2(nb + 1, 0.), b2(nb + 1, 0.), s2(nb + 1, 0.); std::vector<Int_t> n(nb + 1, 0);
			for (TH1D * v : vars) {
				TGraphErrors gr; std::vector<Int_t> bs;
				for (Int_t b = 1; b <= nb; b++) { if (r->GetBinError(b) <= 0 || v->GetBinError(b) <= 0) continue;
					const Double_t dv = v->GetBinContent(b) - r->GetBinContent(b); nb2[b] += dv * dv; b2[b] += barlow(dv, v->GetBinError(b), r->GetBinError(b)); n[b]++;
					gr.SetPoint(gr.GetN(), b, dv); gr.SetPointError(gr.GetN() - 1, 0, TMath::Max(TMath::Sqrt(TMath::Abs(TMath::Power(v->GetBinError(b), 2) - TMath::Power(r->GetBinError(b), 2))), 0.1 * r->GetBinError(b))); bs.push_back(b); }
				if (q.smooth && cut && gr.GetN() >= 2) { TF1 f("f0", "pol0", 0, 100); gr.Fit(&f, "QN"); const Double_t s = TMath::Max(f.GetParameter(0) * f.GetParameter(0) - f.GetParError(0) * f.GetParError(0), 0.); for (Int_t b : bs) s2[b] += s; }
				else for (Int_t b : bs) s2[b] += barlow(gr.GetY()[std::find(bs.begin(), bs.end(), b) - bs.begin()], v->GetBinError(b), r->GetBinError(b));
			}
			std::vector<Double_t> gv(nb + 1, 0.);
			for (Int_t b = 1; b <= nb; b++) if (n[b]) { tNB[b] += nb2[b] / n[b]; tB[b] += b2[b] / n[b]; tS[b] += s2[b] / n[b]; gv[b] = TMath::Sqrt(s2[b] / n[b]); }
			gS[g] = gv;
		};
		for (auto & g : groups) { std::vector<TH1D *> vars; for (auto & s : g.second) { TH1D * v = fs[s] ? (TH1D *) fs[s]->Get(q.name) : nullptr; if (v) vars.push_back(v); }
			if (!vars.empty()) addGroup(g.first, vars, kCutGroups.count(g.first)); }
		{ TString qn = q.name; qn.ReplaceAll("_std", "_quad"); TH1D * v = (TH1D *) fr->Get(qn); if (v) addGroup("METHOD", { v }, kFALSE); }
		for (Int_t b = 1; b <= nb; b++) { hNB->SetBinError(b, TMath::Sqrt(tNB[b])); hB->SetBinError(b, TMath::Sqrt(tB[b])); hS->SetBinError(b, TMath::Sqrt(tS[b])); }
		out->cd(); r->Write(q.name); hNB->Write(); hB->Write(); hS->Write();
		printf("%s %s:\n", tag.Data(), q.name.Data());
		for (Int_t b = 1; b <= nb; b++) { if (r->GetBinError(b) <= 0) continue;
			std::vector<std::pair<Double_t, TString>> top; for (auto & g : gS) top.push_back({ g.second[b], g.first }); std::sort(top.rbegin(), top.rend());
			printf("  bin %d: %+.4f stat %.4f sys noBarlow %.4f Barlow %.4f smooth %.4f | %s %.4f %s %.4f %s %.4f\n", b, r->GetBinContent(b), r->GetBinError(b), TMath::Sqrt(tNB[b]), TMath::Sqrt(tB[b]), TMath::Sqrt(tS[b]),
			       top[0].second.Data(), top[0].first, top[1].second.Data(), top[1].first, top[2].second.Data(), top[2].first); }
	}
	// dv1/dy, pt-integrated, per class: REF and per set, groups with Barlow on the slope
	for (Int_t c = 0; c < 4; c++) {
		Double_t er; const Double_t sr = slope((TH1D *) fr->Get(Form("v1y_std_c%d", c)), er);
		Double_t tNB = 0, tB = 0; std::vector<std::pair<Double_t, TString>> top;
		for (auto & g : groups) { Double_t a = 0, b = 0; Int_t n = 0;
			for (auto & s : g.second) { TH1D * v = fs[s] ? (TH1D *) fs[s]->Get(Form("v1y_std_c%d", c)) : nullptr; if (!v) continue; Double_t ev; const Double_t sv = slope(v, ev); if (ev <= 0) continue;
				a += (sv - sr) * (sv - sr); b += barlow(sv - sr, ev, er); n++; }
			if (n) { tNB += a / n; tB += b / n; top.push_back({ TMath::Sqrt(b / n), g.first }); } }
		{ Double_t eq; const Double_t sq = slope((TH1D *) fr->Get(Form("v1y_quad_c%d", c)), eq); if (eq > 0) { tNB += (sq - sr) * (sq - sr); const Double_t bb = barlow(sq - sr, eq, er); tB += bb; top.push_back({ TMath::Sqrt(bb), "METHOD" }); } }
		std::sort(top.rbegin(), top.rend());
		printf("%s dv1/dy class %d: %+.4f stat %.4f sys noBarlow %.4f Barlow %.4f | %s %.4f %s %.4f %s %.4f\n", tag.Data(), c, sr, er, TMath::Sqrt(tNB), TMath::Sqrt(tB),
		       top[0].second.Data(), top[0].first, top[1].second.Data(), top[1].first, top[2].second.Data(), top[2].first);
	}
	out->Close();
}
