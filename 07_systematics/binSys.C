// Per-bin pi0 yield systematics, raw and smoothed, measured range (0.15 < y_cm < 0.65, 150-750 MeV/c).
//   raw: per group r.m.s. over variations of max(d^2 - |s_v^2 - s_r^2|, 0), s = full stat error (hYieldFull: fit, acc x eff, closure line)
//   smoothed (cut groups): relative shift v/r - 1 per variation fitted with a line in pt per y bin and class (weights s_B = sqrt|s_v^2 - s_r^2|),
//   fitted value f per bin, max(f^2 - s_f^2, 0); other groups raw.
//   root -l -b -q 'binSys.C+("<ana dir>","outdir")'      (sets: SYS_SETS)
#include "TFile.h"
#include "TH2.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include <vector>
#include <map>
#include <set>
#include <algorithm>

const std::set<TString> kCut = { "BETA", "RPCTIME", "RPCXY", "ENERGY", "ANGLE", "CLUSTERSIZE", "TRKANG", "CELL" };
const std::set<TString> kExcl = { "EVT_1", "NPHI_1", "NPHI_2" }; // event-cut and flow-binning sets: not per bin
// SYS_SETS (environment, run_analysis.sh): the variation sets of the chain; unset: every <GROUP>_<n> directory
Bool_t inChain(const TString & s) { const char * e = gSystem->Getenv("SYS_SETS"); return !e || (" " + TString(e) + " ").Contains(" " + s + " "); }


TH2 * get(TFile * f, Int_t c) { if (!f) return nullptr; TH2 * h = (TH2 *) f->Get(Form("hYieldFull_c%d", c)); return h ? h : (TH2 *) f->Get(Form("hYield_c%d", c)); }
Bool_t same(TH2 * a, TH2 * b) { return a && b && a->GetNbinsX() == b->GetNbinsX() && a->GetNbinsY() == b->GetNbinsY() && TMath::Abs(a->GetYaxis()->GetXmax() - b->GetYaxis()->GetXmax()) < 1e-6; }
Double_t median(std::vector<Double_t> s) { if (s.empty()) return 0; std::sort(s.begin(), s.end()); return s[s.size() / 2]; }

void binSys(TString dir, TString out)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPaintTextFormat(".1f"); gSystem->mkdir(out, kTRUE);
	std::map<TString, std::vector<TString>> groups;
	void * d = gSystem->OpenDirectory(dir); const char * e;
	while ((e = gSystem->GetDirEntry(d))) { TString s = e; if (s == "REF" || s.BeginsWith(".") || !s.Contains("_") || kExcl.count(s) || !inChain(s)) continue;
		if (gSystem->AccessPathName(dir + "/" + s + "/yields.root")) continue; TString g = s(0, s.Last('_')); TString gu = g; gu.ToUpper(); if (g != gu || g == "YRANGE") continue; groups[g].push_back(s); } // lower case: studies; YRANGE: extrapolation only
	gSystem->FreeDirectory(d);
	TFile * fr = TFile::Open(dir + "/REF/yields.root");
	FILE * txt = fopen(out + "/differential_systematics_smoothed.txt", "w");
	auto P = [&](const TString & x) { printf("%s", x.Data()); fprintf(txt, "%s", x.Data()); };
	TCanvas cv("cv", "", 1500, 1000); cv.Divide(3, 2);
	for (Int_t c = 0; c < 3; c++) {
		TH2 * r = get(fr, c); if (!r) continue;
		const Int_t nx = r->GetNbinsX(), ny = r->GetNbinsY();
		std::map<TString, std::vector<Double_t>> raw2, smo2; // per group, per cell index (ix * (ny+2) + iy)
		std::map<TString, std::pair<Double_t, Int_t>> chi; // per group: sum chi2, sum ndf
		auto idx = [&](Int_t i, Int_t j) { return i * (ny + 2) + j; };
		auto inRange = [&](Int_t i, Int_t j) { const Double_t y = r->GetXaxis()->GetBinCenter(i), pt = r->GetYaxis()->GetBinCenter(j);
			return y > 0.15 && y < 0.65 && pt > 150 && pt < 750 && r->GetBinContent(i, j) > 0; };
		for (auto & g : groups) {
			std::vector<TH2 *> vars;
			for (auto & s : g.second) { TFile * fv = TFile::Open(dir + "/" + s + "/yields.root"); TH2 * v = get(fv, c);
				TFile * fa = s.BeginsWith("TRKANG") && !gSystem->AccessPathName(dir + "/sim_gen23/yields.root") ? TFile::Open(dir + "/sim_gen23/yields.root") : nullptr;
				if (fa) { TH2 * a = get(fa, c); if (!same(r, a) || !same(r, v)) continue; v = (TH2 *) v->Clone(Form("%s_%d", s.Data(), c));
					for (Int_t b = 0; b < v->GetNcells(); b++) { const Double_t k = a->GetBinContent(b) > 0 ? r->GetBinContent(b) / a->GetBinContent(b) : 0; v->SetBinContent(b, v->GetBinContent(b) * k); v->SetBinError(b, v->GetBinError(b) * k); } }
				if (same(r, v)) vars.push_back(v); }
			if (vars.empty()) continue;
			std::vector<Double_t> R((nx + 2) * (ny + 2), 0.), S((nx + 2) * (ny + 2), 0.); std::vector<Int_t> nR((nx + 2) * (ny + 2), 0), nS((nx + 2) * (ny + 2), 0);
			for (TH2 * v : vars) {
				for (Int_t i = 1; i <= nx; i++) {
					TGraphErrors gr; std::vector<Int_t> js;
					for (Int_t j = 1; j <= ny; j++) { if (!inRange(i, j) || v->GetBinContent(i, j) <= 0) continue;
						const Double_t rv = r->GetBinContent(i, j), dv = v->GetBinContent(i, j) - rv, sb2 = TMath::Abs(TMath::Power(v->GetBinError(i, j), 2) - TMath::Power(r->GetBinError(i, j), 2));
						R[idx(i, j)] += TMath::Max(dv * dv - sb2, 0.) / (rv * rv); nR[idx(i, j)]++;
						const Double_t sb = TMath::Max(TMath::Sqrt(sb2), 0.1 * r->GetBinError(i, j)) / rv; // floor: identical samples
						gr.SetPoint(gr.GetN(), r->GetYaxis()->GetBinCenter(j), dv / rv); gr.SetPointError(gr.GetN() - 1, 0, sb); js.push_back(j); }
					if (!kCut.count(g.first)) continue;
					if (gr.GetN() == 0) continue;
					TF1 f("f", gr.GetN() >= 3 ? "pol1" : "pol0", 0, 1000);
					TFitResultPtr fp = gr.Fit(&f, "QNS");
					if (!fp.Get() || !fp->IsValid()) continue;
					chi[g.first].first += f.GetChisquare(); chi[g.first].second += f.GetNDF();
					for (Int_t j : js) { const Double_t x = r->GetYaxis()->GetBinCenter(j), fv = f.Eval(x);
						Double_t ef2 = fp->CovMatrix(0, 0); if (f.GetNpar() > 1) ef2 += x * x * fp->CovMatrix(1, 1) + 2 * x * fp->CovMatrix(0, 1);
						S[idx(i, j)] += TMath::Max(fv * fv - ef2, 0.); nS[idx(i, j)]++; }
				}
			}
			raw2[g.first].assign((nx + 2) * (ny + 2), 0.); smo2[g.first].assign((nx + 2) * (ny + 2), 0.);
			for (Int_t k = 0; k < (Int_t) R.size(); k++) { if (nR[k]) raw2[g.first][k] = R[k] / nR[k];
				smo2[g.first][k] = kCut.count(g.first) ? (nS[k] ? S[k] / nS[k] : raw2[g.first][k]) : raw2[g.first][k]; }
		}
		P(Form("\n%d-%d0 %%: y_cm  pt[MeV/c]  stat%%  sysRaw%%  sysSmooth%%   largest groups smoothed (%%)\n", 10 * c, c + 1));
		TH2 * mR = (TH2 *) r->Clone(Form("mapRaw%d", c)), * mS = (TH2 *) r->Clone(Form("mapSmooth%d", c)); mR->Reset(); mS->Reset();
		std::vector<Double_t> vs, vr, vst;
		for (Int_t i = 1; i <= nx; i++) for (Int_t j = 1; j <= ny; j++) { if (!inRange(i, j)) continue;
			Double_t tr = 0, ts = 0; std::vector<std::pair<Double_t, TString>> top;
			for (auto & q : raw2) { tr += q.second[idx(i, j)]; ts += smo2[q.first][idx(i, j)]; top.push_back({ 100 * TMath::Sqrt(smo2[q.first][idx(i, j)]), q.first }); }
			std::sort(top.rbegin(), top.rend());
			const Double_t st = 100 * r->GetBinError(i, j) / r->GetBinContent(i, j); tr = 100 * TMath::Sqrt(tr); ts = 100 * TMath::Sqrt(ts);
			vst.push_back(st); vr.push_back(tr); vs.push_back(ts); mR->SetBinContent(i, j, tr); mS->SetBinContent(i, j, ts);
			P(Form("        %.2f  %4.0f   %5.1f   %5.1f   %5.1f    %s %.1f, %s %.1f, %s %.1f\n", r->GetXaxis()->GetBinCenter(i), r->GetYaxis()->GetBinCenter(j), st, tr, ts,
			       top[0].second.Data(), top[0].first, top[1].second.Data(), top[1].first, top[2].second.Data(), top[2].first)); }
		P(Form("%d-%d0 %%: %zu bins, median stat %.1f %%, sys raw %.1f %%, sys smoothed %.1f %%; bins smoothed > 10 %%: %ld\n", 10 * c, c + 1, vs.size(), median(vst), median(vr), median(vs),
		       std::count_if(vs.begin(), vs.end(), [](Double_t x) { return x > 10; })));
		P("   line fits (relative shift vs pt per y bin): ");
		for (auto & q : chi) P(Form("%s %.1f/%d  ", q.first.Data(), q.second.first, q.second.second)); P("\n");
		P("   group medians raw / smoothed: ");
		for (auto & q : raw2) { std::vector<Double_t> a, b; for (Int_t i = 1; i <= nx; i++) for (Int_t j = 1; j <= ny; j++) if (inRange(i, j)) { a.push_back(100 * TMath::Sqrt(q.second[idx(i, j)])); b.push_back(100 * TMath::Sqrt(smo2[q.first][idx(i, j)])); }
			P(Form("%s %.1f/%.1f  ", q.first.Data(), median(a), median(b))); } P("\n");
		for (Int_t k = 0; k < 2; k++) { cv.cd(1 + c + 3 * k); gPad->SetRightMargin(0.14); TH2 * m = k ? mS : mR; m->GetXaxis()->SetRangeUser(0.15, 0.65); m->GetYaxis()->SetRangeUser(150, 750);
			m->SetMinimum(0); m->SetMaximum(30); m->GetZaxis()->SetTitle(Form("%s sys [%%], %d-%d0%%", k ? "smoothed" : "raw", 10 * c, c + 1)); m->Draw("colz text"); }
	}
	cv.SaveAs(out + "/differential_systematics_smoothed.png"); cv.SaveAs(out + "/differential_systematics_smoothed.pdf");
	fclose(txt);
}
