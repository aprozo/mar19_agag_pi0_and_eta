// Ag+Ag 1.23 and 1.58A GeV with published TAPS data: production probability vs energy over threshold, eta/pi0 [%] vs beam energy.
//   root -l -b -q 'worldBoth.C+("<ana 1.23>","<ana 1.58>","<world_data.txt>","<eta_for_plots.txt of 1.23 (06_eta/etaInjected.C)>","<out dir>",
//                               "<NPART_GLAUBER 1.23>","<NPART_GLAUBER 1.58>")'      (participants 0-10, 10-20, 20-30 % of datasets/<ds>.conf)
#include "TFile.h"
#include "TH1.h"
#include "TH1D.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include "TArrow.h"
#include "TBox.h"
#include "TLine.h"
#include "TLatex.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include <fstream>
#include <sstream>
#include <vector>
#include <map>

Double_t aPartE[2][3] = {}; // participants: 1.58, 1.23
const Double_t mPi = 0.13498, mEta = 0.54786;
struct Pt { TString q, sys, cls, ref; Double_t E, A, eA, v, e, es; };
std::vector<Pt> readWorld(const TString & file)
{
	std::vector<Pt> o; std::ifstream in(file.Data()); std::string line;
	while (std::getline(in, line)) { if (line.empty() || line[0] == '#') continue; std::istringstream is(line); std::string q, s, c, r; Pt p;
		if (is >> q >> s >> p.E >> c >> p.A >> p.eA >> p.v >> p.e >> p.es >> r) { p.q = q; p.sys = s; p.cls = c; p.ref = r; o.push_back(p); } }
	return o;
}
Double_t tapsFit(Double_t E, Double_t m)
{
	const Double_t mN = 0.93827, rs = TMath::Sqrt(2 * mN * (E + 2 * mN)), x = (rs / 2 - mN) / m;
	if (x <= 0) return 0; const Double_t l = TMath::Log10(x);
	return TMath::Power(10., -2.102 + (3.25 - (1.405 + 0.785 * l) * l) * l);
}
void stg(TGraph * g, Int_t c, Int_t m, Double_t s) { g->SetMarkerColor(c); g->SetLineColor(c); g->SetMarkerStyle(m); g->SetMarkerSize(s); }
TLegend * leg(Double_t x0, Double_t y0, Double_t x1, Double_t y1, Double_t s) { TLegend * l = new TLegend(x0, y0, x1, y1); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextFont(42); l->SetTextSize(s); return l; }
TH1D * frame(const char * n, const char * t, Double_t x0, Double_t x1, Double_t y0, Double_t y1)
{
	TH1D * h = new TH1D(n, t, 10, x0, x1); h->SetMinimum(y0); h->SetMaximum(y1); h->SetStats(0);
	for (TAxis * a : { h->GetXaxis(), h->GetYaxis() }) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); a->SetTitleFont(42); a->SetLabelFont(42); }
	h->Draw(); return h;
}

void worldBoth(TString a123, TString a158, TString world, TString eta123, TString out, TString nPart123, TString nPart158)
{
	{ std::istringstream i158(nPart158.Data()), i123(nPart123.Data()); for (Int_t i = 0; i < 3; i++) { i158 >> aPartE[0][i]; i123 >> aPartE[1][i]; } }
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0); gSystem->mkdir(out, kTRUE);
	const std::vector<Pt> w = readWorld(world);
	TFile * f[2] = { TFile::Open(a158 + "/systematics.root"), TFile::Open(a123 + "/systematics.root") }, * fe = TFile::Open(a158 + "/eta_systematics.root");
	TH1 * em = (TH1 *) fe->Get("hEtaMult"), * ems = (TH1 *) fe->Get("hEtaMult_sys"), * er = (TH1 *) fe->Get("hEtaPi0"), * ers = (TH1 *) fe->Get("hEtaPi0_sys");
	Double_t eV[2][4] = {}; { std::ifstream in(eta123.Data()); for (Int_t i = 0; i < 2; i++) for (Int_t j = 0; j < 4; j++) in >> eV[i][j]; } // value, stat, sys, 90 % CL limit: N(4pi), eta/pi0
	const Double_t E[2] = { 1.58, 1.23 }, aMean = (aPartE[1][0] + aPartE[1][1] + aPartE[1][2]) / 3; const Int_t col[2] = { kRed + 1, kAzure + 2 }, cLit = kGray + 3;
	TLatex tex; tex.SetNDC(); tex.SetTextFont(42);
	// production probability per participant vs beam energy over the free NN threshold
	{
		const Double_t thrPi = 0.280, thrEta = 1.254;
		TCanvas c("cB1", "", 1200, 1000); c.SetLeftMargin(0.13); c.SetBottomMargin(0.13); c.SetRightMargin(0.03); c.SetTopMargin(0.03); c.SetLogx(); c.SetLogy(); c.SetTicks();
		TH1D * fr = frame("frB1", ";(E_{beam}/A) / E^{NN}_{thr};P = #LTM#GT / #LTA_{part}#GT", 0.5, 9.5, 2e-5, 0.6);
		fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); fr->GetXaxis()->SetTitleOffset(1.2); fr->GetYaxis()->SetTitleOffset(1.25);
		TF1 * fp = new TF1("fpB", [&](Double_t * x, Double_t *) { return tapsFit(x[0] * thrPi, mPi); }, 0.6 / thrPi, 2.2 / thrPi, 0), * fet = new TF1("feB", [&](Double_t * x, Double_t *) { return tapsFit(x[0] * thrEta, mEta); }, 0.7 / thrEta, 2.2 / thrEta, 0);
		for (TF1 * q : { fp, fet }) { q->SetLineColor(kGray + 1); q->SetLineWidth(3); q->SetNpx(300); q->Draw("same"); }
		std::map<TString, std::pair<Int_t, Int_t>> mk = { { "C+C", { 24, 20 } }, { "Ar+Ca", { 30, 29 } }, { "Ca+Ca", { 30, 29 } }, { "Kr+Zr", { 26, 22 } }, { "Au+Au", { 25, 21 } }, { "Ni+Ni", { 27, 33 } } };
		TLegend * l = leg(0.53, 0.15, 0.97, 0.33, 0.03); l->SetNColumns(2); l->SetHeader("TAPS (inclusive)");
		std::map<TString, Bool_t> seen;
		for (auto & q : w) { const Bool_t pi = q.q == "pi0A"; if ((!pi && q.q != "etaA") || q.cls != "incl" || !mk.count(q.sys)) continue;
			TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, q.E / (pi ? thrPi : thrEta), q.v); g->SetPointError(0, 0, TMath::Hypot(q.e, q.es));
			stg(g, cLit, pi ? mk[q.sys].first : mk[q.sys].second, 1.7); g->Draw("p same");
			const TString key = q.sys == "Ca+Ca" ? "Ar+Ca" : q.sys; if (pi && !seen[key]) { seen[key] = kTRUE; l->AddEntry(g, key == "Ar+Ca" ? "Ar+Ca, Ca+Ca" : key.Data(), "p"); } }
		TLegend * l2 = leg(0.16, 0.80, 0.62, 0.955, 0.03); l2->SetMargin(0.16);
		for (Int_t e = 0; e < 2; e++) {
			TGraphErrors * gP = new TGraphErrors(), * gE = new TGraphErrors();
			for (Int_t i = 0; i < 3; i++) { const Double_t o = 1 + (1 - i) * 0.05; const Double_t * aPart = aPartE[e];
				for (Int_t k = 0; k < (e ? 1 : 2); k++) { TH1 * h = k ? em : (TH1 *) f[e]->Get("hMult"), * hs = k ? ems : (TH1 *) f[e]->Get("hMult_sys");
					const Double_t x = E[e] / (k ? thrEta : thrPi) * o, v = h->GetBinContent(i + 1) / aPart[i], es = hs->GetBinError(i + 1) / aPart[i];
					TGraphErrors * g = k ? gE : gP; g->SetPoint(i, x, v); g->SetPointError(i, 0, h->GetBinError(i + 1) / aPart[i]);
					TBox * b = new TBox(x * 0.982, v - es, x * 1.018, v + es); b->SetFillStyle(0); b->SetLineColor(col[e]); b->SetLineWidth(2); b->Draw(); } }
			stg(gP, col[e], 24, 2.0); stg(gE, col[e], 20, 2.0); gP->SetLineWidth(2); gE->SetLineWidth(2); gP->Draw("p same"); if (!e) gE->Draw("p same");
			TGraph * gl = new TGraph(1); stg(gl, col[e], 20, 2.0); l2->AddEntry(gl, Form("this analysis, Ag+Ag %.2fA GeV", E[e]), "p"); }
		{ const Double_t x = E[1] / thrEta, v = eV[0][0] / aMean, es = eV[0][2] / aMean; // eta at 1.23A GeV, 0-30 %
			TBox * b = new TBox(x * 0.982, v - es, x * 1.018, v + es); b->SetFillStyle(0); b->SetLineColor(col[1]); b->SetLineWidth(2); b->Draw();
			TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, x, v); g->SetPointError(0, 0, eV[0][1] / aMean); stg(g, col[1], 20, 2.0); g->SetLineWidth(2); g->Draw("p same"); }
		l2->AddEntry(fp, "TAPS fit to all systems", "l"); l->Draw(); l2->Draw();
		tex.SetTextColor(kGray + 2); tex.SetTextSize(0.075); tex.DrawLatex(0.74, 0.90, "#pi^{0}"); tex.DrawLatex(0.24, 0.50, "#eta");
		c.SaveAs(out + "/world_threshold_both.png"); c.SaveAs(out + "/world_threshold_both.pdf");
	}
	// eta/pi0 [%] vs beam energy
	{
		const Int_t cT = kBlue + 2;
		TCanvas c("cB2", "", 1100, 750); c.SetLeftMargin(0.11); c.SetBottomMargin(0.13); c.SetRightMargin(0.03); c.SetTopMargin(0.04); c.SetTicks();
		frame("frB2", ";beam energy [A GeV];#eta / #pi^{0} [%]", 0.7, 2.25, 0, 5.5)->GetYaxis()->SetTitleOffset(0.95);
		TF1 * ft = new TF1("ftB2", [&](Double_t * x, Double_t *) { const Double_t p = tapsFit(x[0], mPi); return p > 0 ? 100 * tapsFit(x[0], mEta) / p : 0; }, 0.72, 2.25, 0); ft->SetLineColor(kBlue - 6); ft->SetLineStyle(2); ft->SetLineWidth(3); ft->Draw("same");
		TGraphErrors * gT = new TGraphErrors(); gStyle->SetEndErrorSize(3); TLatex tl; tl.SetTextFont(42); tl.SetTextColor(cT); tl.SetTextSize(0.038);
		for (auto & q : w) if (q.q == "etapi0" && q.cls == "incl" && q.ref == "Av03") { gT->SetPoint(gT->GetN(), q.E, 100 * q.v); gT->SetPointError(gT->GetN() - 1, 0, 100 * q.e);
			if (q.E > 1.4) { const Bool_t left = q.sys == "Ar+Ca" || q.sys == "Ni+Ni"; tl.SetTextAlign(left ? 31 : 11); tl.DrawLatex(q.E + (left ? -0.04 : 0.03), 100 * q.v + (q.sys == "Ca+Ca" ? -0.4 : 0.05), q.sys); } }
		stg(gT, cT, 25, 1.4); gT->Draw("p same");
		const Double_t v = 100 * er->GetBinContent(4), es = 100 * ers->GetBinError(4);
		TBox * b = new TBox(E[0] - 0.015, v - es, E[0] + 0.015, v + es); b->SetFillStyle(0); b->SetLineColor(col[0]); b->Draw();
		TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, E[0], v); g->SetPointError(0, 0, 100 * er->GetBinError(4)); stg(g, col[0], 20, 1.6); g->Draw("p same");
		const Double_t v1 = 100 * eV[1][0], s1 = 100 * eV[1][2];
		TBox * b1 = new TBox(E[1] - 0.015, v1 - s1, E[1] + 0.015, v1 + s1); b1->SetFillStyle(0); b1->SetLineColor(col[1]); b1->Draw();
		TGraphErrors * gl = new TGraphErrors(1); gl->SetPoint(0, E[1], v1); gl->SetPointError(0, 0, 100 * eV[1][1]); stg(gl, col[1], 20, 1.6); gl->Draw("p same");
		TLegend * l = leg(0.16, 0.70, 0.75, 0.93, 0.038); l->AddEntry(g, "Ag+Ag 1.58A GeV, 0-30 %", "p"); l->AddEntry(gl, "Ag+Ag 1.23A GeV, 0-30 %", "p"); l->AddEntry(gT, "TAPS (inclusive)", "p"); l->AddEntry(ft, "TAPS fit to all systems", "l"); l->Draw();
		c.SaveAs(out + "/world_eta_pi0_percent_both.png"); c.SaveAs(out + "/world_eta_pi0_percent_both.pdf");
	}
}
