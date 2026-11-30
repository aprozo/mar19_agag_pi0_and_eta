// pi0 at 1.23 and 1.58A GeV side by side, data vs transport model (sys txt: 07_systematics/binSys.C)
//   root -l -b -q 'pi0Both.C+("<ana 1.23>","<ana 1.58>","<binSys txt 1.23>","<binSys txt 1.58>","<out dir>")'
#include <map>
#include <array>
#include <vector>
#include <cmath>
#include <fstream>
#include <sstream>
#include "TFile.h"
#include "TH1.h"
#include "TH2.h"
#include "TH3.h"
#include "TCanvas.h"
#include "TGraphErrors.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TStyle.h"
#include "TColor.h"
#include "TSystem.h"
#include "TVirtualPad.h"

const Int_t kCol[2] = {kAzure + 2, kRed + 1};
const char *kE[2] = {"Ag+Ag 1.23A GeV", "Ag+Ag 1.58A GeV"}, *kModel[2] = {"SMASH", "SMASH"}, *kCent[3] = {"0-10%", "10-20%", "20-30%"};
const Double_t kAPart[2][3] = {{157.7, 111.7, 79.1}, {160.9, 114.5, 81.1}};
TFile *fY[2], *fS[2], *fSim[2];
std::map<long, double> gSys[2]; // smoothed relative sys per (class, y*100, pt)

long key(int c, double y, double pt) { return c * 100000000L + lround(y * 100) * 10000L + lround(pt); }

void readSys(int e, const char *txt) {
	std::ifstream in(txt); std::string l; int c = -1;
	while (std::getline(in, l)) {
		if (l.find("0-10 %:") == 0) c = 0; else if (l.find("10-20 %:") == 0) c = 1; else if (l.find("20-30 %:") == 0) c = 2;
		std::istringstream s(l); double y, pt, st, raw, sm;
		if (l.size() && l[0] == ' ' && (s >> y >> pt >> st >> raw >> sm) && c >= 0) gSys[e][key(c, y, pt)] = sm / 100.;
	}
}

double relSys(int e, int c, TH2 *h, int iy, int ipt) {
	auto it = gSys[e].find(key(c, h->GetXaxis()->GetBinCenter(iy), h->GetYaxis()->GetBinCenter(ipt)));
	if (it != gSys[e].end()) return it->second;
	TH2 *s = (TH2 *) fS[e]->Get(Form("hYield_c%d_sys", c)); // raw per-bin sys where no smoothed value
	return s && s->GetBinContent(iy, ipt) > 0 ? s->GetBinError(iy, ipt) / s->GetBinContent(iy, ipt) : 0;
}

double nEvSim(int e, int c) { return ((TH1 *) fY[e]->Get("hEvents_sim"))->GetBinContent(c + 1); }

void label(TVirtualPad *p, const char *t, double x = 0.2, double y = 0.86) {
	TLatex *l = new TLatex(x, y, t); l->SetNDC(); l->SetTextSize(0.05); l->SetTextFont(42); p->cd(); l->Draw();
}

void box(double x1, double x2, double v, double s, int col) {
	TBox *b = new TBox(x1, v - s, x2, v + s); b->SetFillColorAlpha(col, 0.3); b->SetLineColor(col); b->Draw();
}

TCanvas *sideBySide(const char *n) { TCanvas *cv = new TCanvas(n, n, 1400, 650); cv->Divide(2, 1, 0.002, 0.002); return cv; }

void style() {
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadLeftMargin(0.15); gStyle->SetPadBottomMargin(0.13);
	gStyle->SetPadRightMargin(0.04); gStyle->SetPadTopMargin(0.05); gStyle->SetTitleSize(0.05, "XY"); gStyle->SetLabelSize(0.045, "XY");
	gStyle->SetTitleOffset(1.4, "Y"); gStyle->SetEndErrorSize(0);
}

void save(TCanvas *cv, const char *out) { cv->SaveAs(Form("%s/%s.pdf", out, cv->GetName())); cv->SaveAs(Form("%s/%s.png", out, cv->GetName())); }

// invariant-mass signal: data vs simulation (scaled to the data peak)
void massPlot(const char *out) {
	for (int c = 0; c < 3; c++) {
		TCanvas *cv = sideBySide(Form("pi0_both_mass_c%d", c));
		for (int e = 0; e < 2; e++) {
			TH1 *d = (TH1 *) fY[e]->Get(Form("exp_sigInt_c%d", c))->Clone(), *s = (TH1 *) fY[e]->Get(Form("sim_sigInt_c%d", c))->Clone();
			const int b1 = d->FindBin(100), b2 = d->FindBin(170);
			s->Scale(d->Integral(b1, b2) / s->Integral(b1, b2));
			cv->cd(e + 1); d->GetXaxis()->SetRangeUser(0, 300); d->SetTitle(";m_{#gamma#gamma} [MeV/c^{2}];counts");
			d->SetMarkerStyle(20); d->SetMarkerSize(0.7); d->SetMarkerColor(kCol[e]); d->SetLineColor(kCol[e]);
			d->SetMaximum(1.6 * d->GetMaximum()); d->Draw("e"); s->SetLineColor(kBlack); s->SetLineWidth(2); s->Draw("hist same"); d->Draw("e same");
			TLegend *lg = new TLegend(0.45, 0.74, 0.95, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04);
			lg->SetHeader(Form("%s, %s", kE[e], kCent[c])); lg->AddEntry(d, "data", "p"); lg->AddEntry(s, kModel[e], "l"); lg->Draw();
		}
		save(cv, out);
	}
}

// pt spectra per y bin with the model; data/model ratio
void spectraPlot(const char *out) {
	for (int c = 0; c < 3; c++) {
		TCanvas *cv = sideBySide(Form("pi0_both_spectra_c%d", c)), *cr = sideBySide(Form("pi0_both_model_ratio_c%d", c));
		for (int e = 0; e < 2; e++) {
			TH2 *h = (TH2 *) fY[e]->Get(Form("hYield_c%d", c)), *g = (TH2 *) fY[e]->Get(Form("hGen_c%d", c));
			const double dpt = h->GetYaxis()->GetBinWidth(1), dy = h->GetXaxis()->GetBinWidth(1), ns = nEvSim(e, c);
			TH1 *dn = (TH1 *) fS[e]->Get(Form("hdNdy_c%d", c)); // measured y bins
			int nyMeas = 0; for (int iy = 1; iy <= dn->GetNbinsX(); iy++) nyMeas += dn->GetBinContent(iy) > 0;
			cv->cd(e + 1); gPad->SetLogy();
			TH1 *fr = gPad->DrawFrame(0, 1e-5, 1500, pow(10, nyMeas + 0.5), ";p_{t} [MeV/c];d^{2}N/dp_{t}dy_{cm} [(MeV/c)^{-1}]");
			cr->cd(e + 1); TH1 *fr2 = gPad->DrawFrame(0, 0, 1000, 2.0, Form(";p_{t} [MeV/c];data / %s", kModel[e])); (void) fr; (void) fr2;
			TLine *one = new TLine(0, 1, 1000, 1); one->SetLineStyle(2); one->Draw();
			TLegend *lg = new TLegend(0.6, 0.35, 0.97, 0.94), *lr = new TLegend(0.17, 0.72, 0.95, 0.94);
			for (TLegend *l : {lg, lr}) { l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(0.033); }
			lg->SetHeader(Form("%s, %s", kE[e], kCent[c])); lr->SetHeader(Form("%s, %s", kE[e], kCent[c])); lr->SetNColumns(3);
			int k = 0;
			for (int iy = 1; iy <= h->GetNbinsX(); iy++) {
				if (dn->GetBinContent(iy) <= 0) continue;
				TGraphErrors *gd = new TGraphErrors(), *gr = new TGraphErrors(); TGraph *gm = new TGraph();
				const double sc = pow(10, k), col = TColor::GetColorPalette(10 + 22 * iy);
				std::vector<std::array<double, 4>> boxes, rboxes;
				for (int ip = 1; ip <= h->GetNbinsY(); ip++) {
					const double v = h->GetBinContent(iy, ip), m = g->GetBinContent(iy, ip) / (ns * dpt * dy), pt = h->GetYaxis()->GetBinCenter(ip);
					if (m > 0 && pt < 1000) gm->SetPoint(gm->GetN(), pt, m * sc);
					if (v <= 0) continue;
					const double rs = relSys(e, c, h, iy, ip), w = 0.3 * dpt;
					gd->SetPoint(gd->GetN(), pt, v * sc); gd->SetPointError(gd->GetN() - 1, 0, h->GetBinError(iy, ip) * sc);
					boxes.push_back({pt - w, pt + w, v * sc, v * sc * rs});
					if (m > 0) { gr->SetPoint(gr->GetN(), pt, v / m); gr->SetPointError(gr->GetN() - 1, 0, h->GetBinError(iy, ip) / m); rboxes.push_back({pt - w, pt + w, v / m, v / m * rs}); }
				}
				if (!gd->GetN()) continue;
				cv->cd(e + 1);
				for (auto &b : boxes) box(b[0], b[1], b[2], b[3], col);
				gm->SetLineColor(col); gm->SetLineWidth(2); gm->SetLineStyle(2); gm->Draw("l");
				gd->SetMarkerStyle(20); gd->SetMarkerColor(col); gd->SetLineColor(col); gd->Draw("p");
				lg->AddEntry(gd, Form("y_{cm} %.2f-%.2f  #times10^{%d}", h->GetXaxis()->GetBinLowEdge(iy), h->GetXaxis()->GetBinUpEdge(iy), k), "p");
				cr->cd(e + 1);
				for (auto &b : rboxes) box(b[0] + 6 * (k - 2), b[1] + 6 * (k - 2), b[2], b[3], col);
				gr->SetMarkerStyle(20); gr->SetMarkerColor(col); gr->SetLineColor(col);
				for (int i = 0; i < gr->GetN(); i++) gr->SetPoint(i, gr->GetX()[i] + 6 * (k - 2), gr->GetY()[i]);
				gr->Draw("p"); lr->AddEntry(gr, Form("%.2f < y_{cm} < %.2f", h->GetXaxis()->GetBinLowEdge(iy), h->GetXaxis()->GetBinUpEdge(iy)), "p");
				k++;
			}
			TGraph *dm = new TGraph(); dm->SetLineStyle(2); dm->SetLineWidth(2); lg->AddEntry(dm, kModel[e], "l");
			cv->cd(e + 1); lg->Draw(); cr->cd(e + 1); lr->Draw();
		}
		save(cv, out); save(cr, out);
	}
}

// model dN/dy over all pt
TGraph *modelDNdy(int e, int c) {
	TH3 *g = (TH3 *) fSim[e]->Get("hGenPi0"); TH1 *p = g->ProjectionY(Form("gy%d%d", e, c), 0, -1, c + 1, c + 1); p->Rebin(5);
	TGraph *gr = new TGraph();
	for (int i = 1; i <= p->GetNbinsX(); i++) gr->SetPoint(i - 1, p->GetBinCenter(i), p->GetBinContent(i) / (nEvSim(e, c) * p->GetBinWidth(i)));
	return gr;
}

void dndyPlot(const char *out, const char *what) {
	const bool isT = !strcmp(what, "T");
	TCanvas *cv = new TCanvas(isT ? "pi0_both_teff" : "pi0_both_dNdy", "", 1500, 550); cv->Divide(3, 1, 0.002, 0.002);
	for (int c = 0; c < 3; c++) {
		cv->cd(c + 1);
		TH1 *fr = gPad->DrawFrame(isT ? 0 : -1.1, isT ? 40 : 0, isT ? 1.05 : 1.1, isT ? 110 : 11, isT ? ";y_{cm};T_{B} [MeV]" : ";y_{cm};dN/dy_{cm}"); (void) fr;
		TLegend *lg = isT ? new TLegend(0.6, 0.72, 0.95, 0.94) : new TLegend(0.5, 0.68, 0.95, 0.94); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042);
		if (isT) lg->SetHeader(Form("Ag+Ag, %s", kCent[c])); else label(gPad, Form("Ag+Ag, %s", kCent[c]), 0.2, 0.89);
		for (int e = 0; e < 2; e++) {
			TH1 *h = (TH1 *) fS[e]->Get(Form(isT ? "hT_c%d" : "hdNdy_c%d", c)), *s = (TH1 *) fS[e]->Get(Form(isT ? "hT_c%d_sys" : "hdNdy_c%d_sys", c));
			if (!isT) { TGraph *m = modelDNdy(e, c); m->SetLineColor(kCol[e]); m->SetLineStyle(2); m->SetLineWidth(2); m->Draw("l"); }
			TGraphErrors *gd = new TGraphErrors(), *gm = new TGraphErrors();
			for (int i = 1; i <= h->GetNbinsX(); i++) {
				const double v = h->GetBinContent(i), x = h->GetBinCenter(i), w = 0.3 * h->GetBinWidth(i);
				if (v <= 0) continue;
				box(x - w, x + w, v, s->GetBinError(i), kCol[e]);
				gd->SetPoint(gd->GetN(), x, v); gd->SetPointError(gd->GetN() - 1, 0, h->GetBinError(i));
				if (!isT) { box(-x - w, -x + w, v, s->GetBinError(i), kCol[e]); gm->SetPoint(gm->GetN(), -x, v); gm->SetPointError(gm->GetN() - 1, 0, h->GetBinError(i)); }
			}
			gd->SetMarkerStyle(20); gd->SetMarkerColor(kCol[e]); gd->SetLineColor(kCol[e]); gd->Draw("p");
			gm->SetMarkerStyle(24); gm->SetMarkerColor(kCol[e]); gm->SetLineColor(kCol[e]); if (gm->GetN()) gm->Draw("p");
			lg->AddEntry(gd, kE[e], "p");
		}
		if (!isT) for (int e = 0; e < 2; e++) { TGraph *d = new TGraph(); d->SetLineColor(kCol[e]); d->SetLineStyle(2); d->SetLineWidth(2); lg->AddEntry(d, kModel[e], "l"); }
		if (isT || c == 2) lg->Draw();
	}
	save(cv, out);
}

// ratio 1.23 / 1.58 vs pt (y 0.15-0.65 summed) and vs y, with the model ratio
void energyRatio(const char *out) {
	TCanvas *cv = new TCanvas("pi0_both_energy_ratio_pt", "", 1500, 550); cv->Divide(3, 1, 0.002, 0.002);
	for (int c = 0; c < 3; c++) {
		cv->cd(c + 1); TH1 *fr = gPad->DrawFrame(0, 0, 950, 1.2, ";p_{t} [MeV/c];1.23A GeV / 1.58A GeV, y_{cm} 0.15-0.65"); (void) fr;
		TH2 *h[2], *g[2];
		for (int e = 0; e < 2; e++) { h[e] = (TH2 *) fY[e]->Get(Form("hYield_c%d", c)); g[e] = (TH2 *) fY[e]->Get(Form("hGen_c%d", c)); }
		const int rb = h[1]->GetNbinsY() / h[0]->GetNbinsY(); // fine 1.58 pt bins per 1.23 bin
		TGraphErrors *gd = new TGraphErrors(); TGraph *gm = new TGraph();
		for (int ip = 1; ip <= h[0]->GetNbinsY(); ip++) {
			double v[2] = {}, ev[2] = {}, sv[2] = {}, m[2] = {}; int nb[2] = {};
			for (int iy = 1; iy <= h[0]->GetNbinsX(); iy++) {
				const double yc = h[0]->GetXaxis()->GetBinCenter(iy);
				if (yc < 0.15 || yc > 0.65) continue;
				const double a = h[0]->GetBinContent(iy, ip);
				double b = 0, eb2 = 0, sb = 0; int nf = 0;
				for (int k = 0; k < rb; k++) { const int jp = (ip - 1) * rb + k + 1; const double x = h[1]->GetBinContent(iy, jp); if (x <= 0) continue;
					b += x; eb2 += pow(h[1]->GetBinError(iy, jp), 2); sb += x * relSys(1, c, h[1], iy, jp); nf++; }
				if (a <= 0 || nf < rb) continue;
				v[0] += a; ev[0] += pow(h[0]->GetBinError(iy, ip), 2); sv[0] += a * relSys(0, c, h[0], iy, ip);
				v[1] += b / rb; ev[1] += eb2 / (rb * rb); sv[1] += sb / rb;
				m[0] += g[0]->GetBinContent(iy, ip) / nEvSim(0, c);
				for (int k = 0; k < rb; k++) m[1] += g[1]->GetBinContent(iy, (ip - 1) * rb + k + 1) / nEvSim(1, c);
				nb[0]++;
			}
			if (!nb[0]) continue;
			const double pt = h[0]->GetYaxis()->GetBinCenter(ip), r = v[0] / v[1];
			const double es = r * hypot(sqrt(ev[0]) / v[0], sqrt(ev[1]) / v[1]), ss = r * hypot(sv[0] / v[0], sv[1] / v[1]);
			box(pt - 25, pt + 25, r, ss, kBlack);
			gd->SetPoint(gd->GetN(), pt, r); gd->SetPointError(gd->GetN() - 1, 0, es);
			if (m[1] > 0) gm->SetPoint(gm->GetN(), pt, m[0] / m[1]);
		}
		gm->SetLineStyle(2); gm->SetLineWidth(2); gm->Draw("l");
		gd->SetMarkerStyle(20); gd->Draw("p");
		TLegend *lg = new TLegend(0.18, 0.16, 0.6, 0.36); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.042); lg->SetHeader(Form("Ag+Ag, %s", kCent[c]));
		lg->AddEntry(gd, "data", "p"); lg->AddEntry(gm, "SMASH", "l"); lg->Draw();
	}
	save(cv, out);
}

// multiplicity per participant: data and models
void multPlot(const char *out) {
	TCanvas *cv = new TCanvas("pi0_both_mult_apart", "", 800, 650);
	TH1 *fr = gPad->DrawFrame(60, 0, 180, 0.13, ";#LTA_{part}#GT;N_{#pi^{0}} / #LTA_{part}#GT"); (void) fr;
	TLegend *lg = new TLegend(0.2, 0.7, 0.6, 0.93); lg->SetBorderSize(0); lg->SetFillStyle(0); lg->SetTextSize(0.04); lg->SetNColumns(2);
	for (int e = 0; e < 2; e++) {
		TH1 *h = (TH1 *) fS[e]->Get("hMult"), *s = (TH1 *) fS[e]->Get("hMult_sys");
		TH3 *g = (TH3 *) fSim[e]->Get("hGenPi0");
		TGraphErrors *gd = new TGraphErrors(); TGraph *gm = new TGraph();
		for (int c = 0; c < 3; c++) {
			const double a = kAPart[e][c], v = h->GetBinContent(c + 1) / a;
			box(a - 2, a + 2, v, s->GetBinError(c + 1) / a, kCol[e]);
			gd->SetPoint(c, a, v); gd->SetPointError(c, 0, h->GetBinError(c + 1) / a);
			gm->SetPoint(c, a, g->Integral(0, -1, 0, -1, c + 1, c + 1) / nEvSim(e, c) / a);
		}
		gm->SetMarkerStyle(25); gm->SetMarkerColor(kCol[e]); gm->SetLineColor(kCol[e]); gm->SetLineStyle(2); gm->Draw("pl");
		gd->SetMarkerStyle(20); gd->SetMarkerColor(kCol[e]); gd->SetLineColor(kCol[e]); gd->Draw("p");
		lg->AddEntry(gd, kE[e], "p"); lg->AddEntry(gm, kModel[e], "pl");
	}
	lg->Draw(); save(cv, out);
}

void pi0Both(const char *a123, const char *a158, const char *s123, const char *s158, const char *out) {
	style(); gStyle->SetPalette(kBird); gSystem->mkdir(out, kTRUE);
	const char *ana[2] = {a123, a158};
	for (int e = 0; e < 2; e++) {
		fY[e] = TFile::Open(Form("%s/REF/yields.root", ana[e])); fS[e] = TFile::Open(Form("%s/systematics.root", ana[e])); fSim[e] = TFile::Open(Form("%s/REF/sim.root", ana[e]));
	}
	readSys(0, s123); readSys(1, s158);
	massPlot(out); spectraPlot(out); dndyPlot(out, "dNdy"); dndyPlot(out, "T"); energyRatio(out); multPlot(out);
}
