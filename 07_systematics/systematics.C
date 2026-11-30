// Systematic uncertainties of pi0 yields and flow (thesis 4.8.2, 4.8.3, eq. 4.17):
//   sigma_sys^2 = sum over groups (N_ref - mean of the variations in the group)^2
//   root -l -b -q 'systematics.C+("<ana dir>")'     <ana dir>/<SET>/{yields.root, flow_exp.root}, SET = GROUP_n or REF
// Yields: relative to REF bin by bin; flow: absolute differences (v_n crosses zero). Sets with another binning are compared
// only for quantities whose binning is unchanged. The flow extraction methods form one more group.
// Output <ana dir>/systematics.root: <hist> (statistical errors), <hist>_sys (systematic errors), <hist>_sys_<GROUP> (contribution).
// Barlow: d^2 -> max(d^2 - |sigma_var^2 - sigma_ref^2|, 0) per bin (SYS_BARLOW=0: off). Sets: SYS_SETS.
// N(4pi): analysis groups enter as the yield ratio in the common box (150-800 MeV/c, 0.15 < y_cm < 0.65, REF bins measured in all,
// any binning; Barlow with bin errors + closure line + tag and probe); extrapolation groups (kExtrap) as 4pi ratios; METHOD: SYS_EXTRAP = "spread" or a relative value, SYS_CENTRAL = urqmd (generated SMASH shape; option name kept).
// spread: one-slope Boltzmann extrapolation divided by its bias on the generated spectrum (hMultFitCorr, hdNdyBoltzCorr_c), Barlow.
// hVis (measured range) gets the analysis groups only.
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TSystem.h"
#include "TSystemDirectory.h"
#include "TList.h"
#include "TMath.h"
#include "TPRegexp.h"
#include <map>
#include <algorithm>
#include <vector>
#include <iostream>

std::map<TString, std::vector<TString>> groups; // group -> sets
// SYS_SETS (environment, run_analysis.sh): the variation sets of the chain; unset: every <GROUP>_<n> directory
Bool_t inChain(const TString & s) { const char * e = gSystem->Getenv("SYS_SETS"); return !e || (" " + TString(e) + " ").Contains(" " + s + " "); }
// track-angle sets use the gen2.3 simulation only (own sim trees lack trkAng): yields compared with REF data + gen2.3 simulation (N(4pi): box ratio to it)
// (none when that production is absent, e.g. 1.23: REF)
TString gAna;
TString altRef(const TString & s) { return s.BeginsWith("TRKANG") && !gSystem->AccessPathName(gAna + "/sim_gen23") ? "sim_gen23" : ""; }
const std::vector<TString> kExtrap = { "YRANGE" }; // change only the extrapolation (rapidity fit range)
const Double_t kPtLo =gSystem->Getenv("SYS_PTLO") ? atof(gSystem->Getenv("SYS_PTLO")) : 150.; // lower pt edge of the common bins
const Bool_t kBarlow = !gSystem->Getenv("SYS_BARLOW") || TString(gSystem->Getenv("SYS_BARLOW")) != "0";

Bool_t sameBinning(TH1 * a, TH1 * b) {
	return a && b && a->GetNbinsX() == b->GetNbinsX() && a->GetNbinsY() == b->GetNbinsY() &&
	       TMath::Abs(a->GetXaxis()->GetXmax() - b->GetXaxis()->GetXmax()) < 1e-6;
}

// extra: additional variations taken from the REF file itself (other flow methods)
// barlowExtra: Barlow also for the extra variations (statistical subset of the same data, e.g. the bias-corrected Boltzmann dN/dy)
void evaluate(const TString & dir, const TString & file, const TString & name, TFile * out, Bool_t absolute,
              const std::vector<TString> & extra = {}, Bool_t print = kFALSE, Bool_t barlowExtra = kFALSE)
{
	TFile * fr = TFile::Open(dir + "/REF/" + file);
	TH1 * ref = fr ? (TH1 *) fr->Get(name) : nullptr;
	if (!ref) { std::cout << "systematics: no " << name << " in REF/" << file << std::endl; return; }
	out->cd();
	TH1 * stat = (TH1 *) ref->Clone(name);
	TH1 * sys  = (TH1 *) ref->Clone(name + "_sys");
	const Int_t nb = ref->GetNcells();
	std::vector<Double_t> tot2(nb, 0.);
	auto addGroup = [&](const TString & g, const std::vector<TH1 *> & vars) {
		out->cd(); // variation files are open read-only
		TH1 * hg = (TH1 *) ref->Clone(name + "_sys_" + g);
		hg->Reset();
		Bool_t any = kFALSE;
		for (Int_t b = 0; b < nb; b++) {
			const Double_t r = ref->GetBinContent(b);
			if (r == 0 && ref->GetBinError(b) == 0) continue; // no measurement
			Double_t sum2 = 0; Int_t n = 0; // r.m.s. deviation of the variations from the reference (variations to both sides do not cancel)
			for (TH1 * v : vars) if (v->GetBinContent(b) != 0 || v->GetBinError(b) != 0) { // bin measured in the variation
				Double_t d2 = TMath::Power(v->GetBinContent(b) - r, 2);
				if (kBarlow && (g != "METHOD" || barlowExtra)) d2 =TMath::Max(d2 - TMath::Abs(TMath::Power(v->GetBinError(b), 2) - TMath::Power(ref->GetBinError(b), 2)), 0.);
				sum2 += d2; n++; }
			if (!n) continue;
			const Double_t d = TMath::Sqrt(sum2 / n);
			hg->SetBinContent(b, absolute ? d : (r != 0 ? d / TMath::Abs(r) : 0));
			tot2[b] += d * d;
			any = kTRUE;
		}
		if (any) hg->Write();
		if (print && any) printf("  %-12s %s\n", g.Data(), Form(nb <= 8 ? "%.1f%% %.1f%% %.1f%%" : "max %.3g", 100 * hg->GetBinContent(1), 100 * hg->GetBinContent(2), 100 * hg->GetBinContent(3)));
	};
	for (auto & g : groups) {
		std::vector<TH1 *> vars;
		for (auto & s : g.second) {
			TFile * fv = TFile::Open(dir + "/" + s + "/" + file);
			TH1 * v = fv ? (TH1 *) fv->Get(name) : nullptr;
			TFile * fa = file == "yields.root" && altRef(s) != "" ? TFile::Open(dir + "/" + altRef(s) + "/" + file) : nullptr;
			if (fa && sameBinning(ref, v)) { TH1 * a = (TH1 *) fa->Get(name); if (!sameBinning(ref, a)) continue; out->cd(); v = (TH1 *) v->Clone(name + "_" + s);
				for (Int_t b = 0; b < v->GetNcells(); b++) { const Double_t k = a->GetBinContent(b) != 0 ? ref->GetBinContent(b) / a->GetBinContent(b) : 0;
					v->SetBinContent(b, v->GetBinContent(b) * k); v->SetBinError(b, v->GetBinError(b) * k); } }
			if (sameBinning(ref, v)) vars.push_back(v);
		}
		if (!vars.empty()) addGroup(g.first, vars);
	}
	if (!extra.empty()) {
		std::vector<TH1 *> vars;
		for (auto & e : extra) { TH1 * v = (TH1 *) fr->Get(e); if (sameBinning(ref, v)) vars.push_back(v); }
		if (!vars.empty()) addGroup("METHOD", vars);
	}
	for (Int_t b = 0; b < nb; b++) sys->SetBinError(b, TMath::Sqrt(tot2[b]));
	out->cd();
	stat->Write(); sys->Write();
}

// N(4pi): per set N_ref x (measured yield ratio in common bins); the extrapolation separately (METHOD)
void multSys(const TString & dir, TFile * out)
{
	TFile * fr = TFile::Open(dir + "/REF/yields.root");
	TH1 * mref = (TH1 *) fr->Get("hMult");
	const TString central = gSystem->Getenv("SYS_CENTRAL") ? gSystem->Getenv("SYS_CENTRAL") : "urqmd", ex = gSystem->Getenv("SYS_EXTRAP") ? gSystem->Getenv("SYS_EXTRAP") : "spread";
	TH1 * mc = central == "charged" ? (TH1 *) fr->Get("hMultChg") : mref;
	// yield ratio to the reference fref (REF or altRef, REF binning) and its uncorrelated error in the common box (bins measured in REF, fref and
	// the variation); variation bins integrated over each REF bin by area overlap. Errors: bin errors + closure line and tag and probe
	// (correlated over bins, linear sum); Barlow: |sigma_var^2 - sigma_ref^2|
	auto common = [&](TFile * f, TFile * fref, Int_t c, Double_t & r, Double_t & e) {
		TH2 * h = (TH2 *) f->Get(Form("hYield_c%d", c)), * hr = (TH2 *) fref->Get(Form("hYield_c%d", c)), * hm = (TH2 *) fr->Get(Form("hYield_c%d", c)); r = 0; e = 0;
		if (!h || !hr || !hm || !sameBinning(hr, hm)) return kFALSE;
		TH1 * cv[2] = { (TH1 *) f->Get(Form("hCorrErrClosure_c%d", c)), (TH1 *) f->Get(Form("hCorrErrTP_c%d", c)) },
		    * cr[2] = { (TH1 *) fref->Get(Form("hCorrErrClosure_c%d", c)), (TH1 *) fref->Get(Form("hCorrErrTP_c%d", c)) };
		TAxis * ax = h->GetXaxis(), * ap = h->GetYaxis();
		std::map<Int_t, Double_t> wv; Double_t x = 0, y = 0, e2 = 0, er2 = 0, kv[2] = { 0, 0 }, kr[2] = { 0, 0 };
		for (Int_t iy = 1; iy <= hr->GetNbinsX(); iy++) { const Double_t y0 = hr->GetXaxis()->GetBinLowEdge(iy), y1 = hr->GetXaxis()->GetBinUpEdge(iy);
			if (y0 < 0.15 - 1e-6 || y1 > 0.65 + 1e-6) continue;
			for (Int_t ip = 1; ip <= hr->GetNbinsY(); ip++) { const Double_t p0 = hr->GetYaxis()->GetBinLowEdge(ip), p1 = hr->GetYaxis()->GetBinUpEdge(ip);
				if (p0 < kPtLo - 1e-6 || p1 > 800 + 1e-6 || hr->GetBinContent(iy, ip) <= 0 || hm->GetBinContent(iy, ip) <= 0) continue;
				std::vector<std::pair<Int_t, Double_t>> ov; Bool_t ok = kTRUE; Double_t xv = 0;
				for (Int_t jy = ax->FindBin(y0 + 1e-6); ok && jy <= ax->FindBin(y1 - 1e-6); jy++)
					for (Int_t jp = ap->FindBin(p0 + 1e-6); jp <= ap->FindBin(p1 - 1e-6); jp++) {
						const Double_t w = (TMath::Min(y1, ax->GetBinUpEdge(jy)) - TMath::Max(y0, ax->GetBinLowEdge(jy))) * (TMath::Min(p1, ap->GetBinUpEdge(jp)) - TMath::Max(p0, ap->GetBinLowEdge(jp)));
						if (w <= 0) continue;
						if (h->GetBinContent(jy, jp) <= 0) { ok = kFALSE; break; } // not measured in the variation
						ov.push_back({ h->GetBin(jy, jp), w }); xv += h->GetBinContent(jy, jp) * w; }
				if (!ok || ov.empty()) continue;
				const Double_t a = (y1 - y0) * (p1 - p0);
				x += xv; y += hr->GetBinContent(iy, ip) * a; er2 += TMath::Power(hr->GetBinError(iy, ip) * a, 2);
				for (Int_t k = 0; k < 2; k++) if (cr[k]) kr[k] += hr->GetBinContent(iy, ip) * a * cr[k]->GetBinContent(ip);
				for (auto & o : ov) wv[o.first] += o.second; } }
		for (auto & o : wv) { Int_t jy, jp, jz; h->GetBinXYZ(o.first, jy, jp, jz); e2 += TMath::Power(h->GetBinError(o.first) * o.second, 2);
			for (Int_t k = 0; k < 2; k++) if (cv[k]) kv[k] += h->GetBinContent(o.first) * o.second * cv[k]->GetBinContent(jp); }
		e2 += kv[0] * kv[0] + kv[1] * kv[1]; er2 += kr[0] * kr[0] + kr[1] * kr[1];
		if (y <= 0) return kFALSE; r = x / y; e = TMath::Sqrt(TMath::Abs(e2 - er2)) / y; return kTRUE; };
	out->cd(); TH1 * stat = (TH1 *) mc->Clone("hMult"); TH1 * sys = (TH1 *) mc->Clone("hMult_sys"); std::vector<Double_t> tot2(3, 0.), vis2(3, 0.);
	for (auto & g : groups) {
		const Bool_t extrap = std::find(kExtrap.begin(), kExtrap.end(), g.first) != kExtrap.end();
		out->cd(); TH1 * hg = (TH1 *) mc->Clone("hMult_sys_" + g.first); hg->Reset(); Bool_t any = kFALSE;
		for (Int_t c = 0; c < 3; c++) { Double_t s2 = 0; Int_t n = 0;
			for (auto & s : g.second) { TFile * fv = TFile::Open(dir + "/" + s + "/yields.root"); if (!fv) continue; Double_t r, e, d2;
				TFile * fa = altRef(s) != "" ? TFile::Open(dir + "/" + altRef(s) + "/yields.root") : nullptr;
				if (!extrap && (common(fv, fa ? fa : fr, c, r, e) || (fa && common(fv, fr, c, r, e)))) d2 = TMath::Power(r - 1, 2) - (kBarlow ? e * e : 0);
				else { TH1 * v = (TH1 *) fv->Get("hMult"); if (!v) { delete fv; delete fa; continue; } d2 = TMath::Power(v->GetBinContent(c + 1) / mref->GetBinContent(c + 1) - 1, 2); }
				s2 += TMath::Max(d2, 0.); n++; delete fv; delete fa; }
			if (!n) continue; hg->SetBinContent(c + 1, TMath::Sqrt(s2 / n)); tot2[c] += s2 / n; if (!extrap) vis2[c] += s2 / n; any = kTRUE; }
		if (any) { out->cd(); hg->Write(); printf("  %-12s %.1f%% %.1f%% %.1f%%\n", g.first.Data(), 100 * hg->GetBinContent(1), 100 * hg->GetBinContent(2), 100 * hg->GetBinContent(3)); }
	}
	out->cd(); TH1 * hm = (TH1 *) mc->Clone("hMult_sys_METHOD"); hm->Reset();
	// spread: Boltzmann pt extrapolation divided by its bias on the generated spectrum (hMultFitCorr, yields.C) vs the central value,
	// Barlow with both statistical errors; without the bias correction ("uncorrected") for reference only
	TH1 * mfc = (TH1 *) fr->Get("hMultFitCorr"), * mf = (TH1 *) fr->Get("hMultFit");
	out->cd(); TH1 * hmu = (TH1 *) mc->Clone("hMultMETHODuncorrected"); hmu->Reset();
	for (Int_t c = 0; c < 3; c++) { Double_t d = 0;
		if (ex == "spread") { Double_t s2 = 0; Int_t n = 0; for (const char * a : { "hMult", "hMultFit" }) /* charged-pion shape (hMultChg): cross-check only, not an input */ { TH1 * v = (TH1 *) fr->Get(a); if (!v || TString(a) == (central == "charged" ? "hMultChg" : "hMult")) continue; s2 += TMath::Power(v->GetBinContent(c + 1) / mc->GetBinContent(c + 1) - 1, 2); n++; } d = TMath::Sqrt(s2 / TMath::Max(n, 1));
			hmu->SetBinContent(c + 1, d);
			if (mfc && mfc->GetBinContent(c + 1) > 0 && central != "charged") { const Double_t m = mc->GetBinContent(c + 1), v = mfc->GetBinContent(c + 1);
				Double_t d2 = TMath::Power(v / m - 1, 2); if (kBarlow) d2 -= TMath::Abs(TMath::Power(mfc->GetBinError(c + 1), 2) - TMath::Power(mc->GetBinError(c + 1), 2)) / (m * m);
				d = TMath::Sqrt(TMath::Max(d2, 0.));
				printf("  METHOD %d0-%d0%%: Boltzmann / bias %.3f (bias %.4f), central %.3f: deviation %.1f%%, after Barlow %.1f%%; uncorrected (Boltzmann %.3f) %.1f%%\n", c, c + 1, v,
				       mf && mf->GetBinContent(c + 1) > 0 ? mf->GetBinContent(c + 1) / v : 0., m, 100 * TMath::Abs(v / m - 1), 100 * d, mf ? mf->GetBinContent(c + 1) : 0., 100 * hmu->GetBinContent(c + 1)); } }
		else d = ex.Atof();
		hm->SetBinContent(c + 1, d); tot2[c] += d * d; }
	printf("  %-12s %.1f%% %.1f%% %.1f%%   (reference only, not in the total)\n", "METHOD uncorrected", 100 * hmu->GetBinContent(1), 100 * hmu->GetBinContent(2), 100 * hmu->GetBinContent(3));
	hm->Write(); hmu->Write(); printf("  %-12s %.1f%% %.1f%% %.1f%%   (central value: %s shape below 150 MeV/c; extrapolation: %s)\n", "METHOD", 100 * hm->GetBinContent(1), 100 * hm->GetBinContent(2), 100 * hm->GetBinContent(3), central.Data(), ex.Data());
	for (Int_t c = 0; c < 3; c++) sys->SetBinError(c + 1, mc->GetBinContent(c + 1) * TMath::Sqrt(tot2[c]));
	printf("  total        %.1f%% %.1f%% %.1f%%   (analysis groups only: %.1f%% %.1f%% %.1f%%)\n", 100 * TMath::Sqrt(tot2[0]), 100 * TMath::Sqrt(tot2[1]), 100 * TMath::Sqrt(tot2[2]),
	       100 * TMath::Sqrt(vis2[0]), 100 * TMath::Sqrt(vis2[1]), 100 * TMath::Sqrt(vis2[2]));
	out->cd(); stat->Write(); sys->Write();
	// measured-range yield (main result): N_vis = sum of d2N/dpt dy dpt dy over 150 < pt < 750 MeV/c, 0.15 < y_cm < 0.65 (bins measured in
	// REF), per event; its systematic uncertainty is that of the analysis variations (no extrapolation term)
	TH1 * vis = (TH1 *) mc->Clone("hVis"); vis->SetTitle(";centBin;N_{#pi^{0}} per event, 150 < p_{t} < 750 MeV/c, 0.15 < y_{cm} < 0.65"); TH1 * visS = (TH1 *) vis->Clone("hVis_sys");
	for (Int_t c = 0; c < 3; c++) { TH2 * h = (TH2 *) fr->Get(Form("hYield_c%d", c)); Double_t v = 0, e2 = 0;
		for (Int_t iy = 1; iy <= h->GetNbinsX(); iy++) { const Double_t yc = h->GetXaxis()->GetBinCenter(iy); if (yc < 0.15 || yc > 0.65) continue;
			for (Int_t ip = 1; ip <= h->GetNbinsY(); ip++) { const Double_t pt = h->GetYaxis()->GetBinCenter(ip); if (pt < 150 || pt > 750) continue;
				const Double_t w = h->GetXaxis()->GetBinWidth(iy) * h->GetYaxis()->GetBinWidth(ip); v += h->GetBinContent(iy, ip) * w; e2 += TMath::Power(h->GetBinError(iy, ip) * w, 2); } }
		const Double_t rs = TMath::Sqrt(vis2[c]);
		vis->SetBinContent(c + 1, v); vis->SetBinError(c + 1, TMath::Sqrt(e2)); visS->SetBinContent(c + 1, v); visS->SetBinError(c + 1, v * rs);
		printf("N_pi0 (150-750 MeV/c, 0.15<y<0.65) %d0-%d0%%: %.4f +- %.4f (stat) +- %.4f (sys, %.1f%%)\n", c, c + 1, v, TMath::Sqrt(e2), v * rs, 100 * rs); }
	vis->Write(); visS->Write();
}

void systematics(TString dir)
{
	gAna = dir;
	TSystemDirectory d("ana", dir);
	TIter it(d.GetListOfFiles());
	while (TObject * o = it()) {
		TString s = o->GetName();
		if (!TPRegexp("^[A-Z]+_[0-9]+$").MatchB(s) || !inChain(s) || gSystem->AccessPathName(dir + "/" + s + "/yields.root")) continue;
		groups[TString(s(0, s.Last('_')))].push_back(s);
	}
	for (auto & g : groups) { std::cout << "group " << g.first << ":"; for (auto & s : g.second) std::cout << " " << s; std::cout << std::endl; }
	TFile * out = new TFile(dir + "/systematics.root", "RECREATE");
	printf("4pi multiplicity, relative systematic contributions (0-10, 10-20, 20-30 %%):\n");
	multSys(dir, out); // N(4pi)
	for (Int_t c = 0; c < 3; c++) {
		for (const char * n : { "hYield", "hT", "hT1", "hT2" }) evaluate(dir, "yields.root", Form("%s_c%d", n, c), out, kFALSE);
		{ // METHOD: Boltzmann pt extrapolation divided by its bias on the generated spectrum (Barlow); uncorrected deviation stored for reference
			TFile * fr = TFile::Open(dir + "/REF/yields.root");
			TH1 * hd = fr ? (TH1 *) fr->Get(Form("hdNdy_c%d", c)) : nullptr, * hb = fr ? (TH1 *) fr->Get(Form("hdNdyBoltz_c%d", c)) : nullptr;
			const Bool_t corr = fr && fr->Get(Form("hdNdyBoltzCorr_c%d", c));
			evaluate(dir, "yields.root", Form("hdNdy_c%d", c), out, kFALSE, { Form(corr ? "hdNdyBoltzCorr_c%d" : "hdNdyBoltz_c%d", c) }, kFALSE, corr); // charged-pion pt shape (hdNdyChg): cross-check only
			if (hd && hb) { out->cd(); TH1 * u = (TH1 *) hd->Clone(Form("hdNdy_c%d_METHODuncorrected", c)); u->Reset();
				for (Int_t b = 1; b <= hd->GetNbinsX(); b++) if (hd->GetBinContent(b) > 0 && hb->GetBinContent(b) > 0) u->SetBinContent(b, TMath::Abs(hb->GetBinContent(b) / hd->GetBinContent(b) - 1));
				u->Write(); }
		}
		for (Int_t h = 1; h <= 2; h++)
			evaluate(dir, "flow_exp.root", Form("hV%d_standard_c%d", h, c), out, kTRUE, { Form("hV%d_invmass_c%d", h, c), Form("hV%d_quadrants_c%d", h, c) });
	}
	TH1 * m = (TH1 *) out->Get("hMult"), * ms = (TH1 *) out->Get("hMult_sys");
	if (m) for (Int_t c = 1; c <= 3; c++) printf("N_pi0 (4pi) %d0-%d0%%: %.2f +- %.2f (stat) +- %.2f (sys)\n", c - 1, c, m->GetBinContent(c), m->GetBinError(c), ms->GetBinError(c));
	out->Close();
}
