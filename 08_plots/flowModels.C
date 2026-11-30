// pi0 v1, v2 vs transport models (true RP) at 1.23 and 1.58A GeV: v_n(y) per pt bin, 1.23 | 1.58 for 20-30 %, integrated v2 vs centrality.
//   root -l -b -q 'flowModels.C+("<sys123.root>","<sys158.root>","<models123 dir>","<models158 dir>","<flowsys123.txt>","<flowsys158.txt>","<REF123.root>","<REF158.root>","<out dir>")'
// w<E>: REF.root of the integrated-flow step (fixed weights 1/sigma^2 of v2pt_std_c<c>, pt bins 100-300-500-700-900, 0.15 < y_cm < 0.65)
// model files: <dir>/agag_<1230|1580>_{urqmd_cascade,urqmd_eos,gibuu}.root (hV<n>_ip2_icc<c>, hV2_INT_ip2_icc<c>)
#include "PlotStyle.h"
#include <fstream>
#include <TROOT.h>

const Int_t kNM = 3;
const char * modF[kNM] = { "urqmd_cascade", "urqmd_eos", "gibuu" }, * modL[kNM] = { "UrQMD cascade", "UrQMD EoS", "GiBUU" };
const Int_t modS[kNM] = { 1, 2, 3 };
Int_t colE(Int_t e) { return e == 0 ? kAzure + 2 : kRed + 1; }
Int_t colM(Int_t m) { const Int_t c[kNM] = { kGray + 2, kOrange + 7, kGreen + 2 }; return c[m]; }
const char * eName[2] = { "1.23", "1.58" };

TFile * fD[2], * fM[2][kNM];
Double_t gYlo = -1, gYhi = 1;
// open systematic box clipped to the frame
void cbox(Double_t x, Double_t y, Double_t dx, Double_t dy, Int_t col)
{
	const Double_t y0 = TMath::Max(y - dy, gYlo), y1 = TMath::Min(y + dy, gYhi); if (y1 <= y0) return;
	TBox * b = new TBox(x - dx, y0, x + dx, y1); b->SetFillStyle(0); b->SetLineColor(col); b->Draw("l");
}

TGraph * modelY(Int_t e, Int_t m, Int_t n, Int_t c, Double_t p0, Double_t p1, const char * nm)
{
	if (!fM[e][m]) return nullptr;
	TProfile2D * pm = (TProfile2D *) fM[e][m]->Get(Form("pi0/centrclass_%d/hV%d_ip2_icc%d", c, n, c)); if (!pm) return nullptr;
	TProfile * px = pm->ProfileX(nm, pm->GetYaxis()->FindBin(p0 / 1000. + 1e-4), pm->GetYaxis()->FindBin(p1 / 1000. - 1e-4));
	TGraph * g = new TGraph();
	for (Int_t b = 1; b <= px->GetNbinsX(); b++) if (px->GetBinEntries(b) > 0 && px->GetBinCenter(b) > 0.05 && px->GetBinCenter(b) < 0.95) g->SetPoint(g->GetN(), px->GetBinCenter(b), px->GetBinContent(b));
	return g;
}

TGraphErrors * dataY(Int_t e, Int_t n, Int_t c, Int_t k, Int_t col, Double_t off = 0)
{
	TH2D * h = (TH2D *) fD[e]->Get(Form("hV%d_standard_c%d", n, c)), * hs = (TH2D *) fD[e]->Get(Form("hV%d_standard_c%d_sys", n, c));
	TGraphErrors * g = new TGraphErrors();
	for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinError(b, k) > 0) {
		const Double_t x = h->GetXaxis()->GetBinCenter(b) + off;
		g->SetPoint(g->GetN(), x, h->GetBinContent(b, k)); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b, k));
		cbox(x, h->GetBinContent(b, k), 0.02, hs->GetBinError(b, k), col); }
	stg(g, col, 20); return g;
}

// one v_n(y) panel: models (lines) and data of energy e, class c, pt bin k
void panelY(Int_t e, Int_t n, Int_t c, Int_t k, const char * id, Bool_t legend)
{
	TH2D * h = (TH2D *) fD[e]->Get(Form("hV%d_standard_c%d", n, c));
	const Double_t p0 = h->GetYaxis()->GetBinLowEdge(k), p1 = h->GetYaxis()->GetBinUpEdge(k);
	pad(0.18, 0.13, 0.04, 0.14);
	gYlo = n == 1 ? -0.35 : -0.25; gYhi = n == 1 ? 0.4 : 0.25;
	frame(Form("fr%s", id), Form(";y_{cm};v_{%d}", n), 0.1, 0.9, gYlo, gYhi);
	TLine l0; l0.SetLineStyle(3); l0.DrawLine(0.1, 0, 0.9, 0);
	TLegend * l = leg(0.22, 0.15, 0.55, 0.32, 0.04);
	for (Int_t m = 0; m < kNM; m++) { TGraph * g = modelY(e, m, n, c, p0, p1, Form("pm%s%d", id, m)); if (!g) continue;
		g->SetLineColor(colM(m)); g->SetLineWidth(3); g->SetLineStyle(modS[m]); g->Draw("l same"); l->AddEntry(g, modL[m], "l"); }
	TGraphErrors * g = dataY(e, n, c, k, colE(e)); g->Draw("p same"); l->AddEntry(g, "#pi^{0}", "p");
	if (legend) l->Draw();
	text(0.22, 0.935, Form("Ag+Ag %sA GeV, %s", eName[e], cName[c]), 0.048);
	text(0.22, 0.885, Form("%.0f < p_{t} < %.0f MeV/c", p0, p1), 0.048);
}

// integrated value from flowsys txt: block <name> ("v2fix_std"), bins 1-4 = 0-10, 10-20, 20-30, 0-30 %: value, stat, smoothed sys
void readInt(const char * fn, const char * name, Double_t v[4], Double_t s[4], Double_t y[4])
{
	std::ifstream f(fn); std::string line; Bool_t in = kFALSE; Int_t i = 0;
	while (std::getline(f, line)) {
		TString t(line.c_str());
		if (t.Contains(Form(" %s:", name))) { in = kTRUE; continue; }
		if (in && t.Contains("bin ")) { if (i < 4) sscanf(t.Data(), " bin %*d: %lf stat %lf sys noBarlow %*f Barlow %*f smooth %lf", &v[i], &s[i], &y[i]); i++; }
		else if (in) break;
	}
}

void flowModels(TString d123, TString d158, TString m123, TString m158, TString t123, TString t158, TString w123, TString w158, TString outDir)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0); gStyle->SetTextFont(42);
	gTex = new TLatex(); gTex->SetNDC(); gTex->SetTextFont(42);
	gOut = outDir; gSystem->mkdir(outDir, kTRUE);
	fD[0] = TFile::Open(d123); fD[1] = TFile::Open(d158);
	for (Int_t m = 0; m < kNM; m++) { fM[0][m] = TFile::Open(m123 + "/agag_1230_" + modF[m] + ".root"); fM[1][m] = TFile::Open(m158 + "/agag_1580_" + modF[m] + ".root"); }

	// chi2 of data vs model per (energy, class, harmonic): stat + sys in quadrature, all (y, pt) bins
	for (Int_t e = 0; e < 2; e++) for (Int_t c = 0; c < kC; c++) for (Int_t n = 1; n <= 2; n++) {
		TH2D * h = (TH2D *) fD[e]->Get(Form("hV%d_standard_c%d", n, c)), * hs = (TH2D *) fD[e]->Get(Form("hV%d_standard_c%d_sys", n, c));
		printf("chi2 %s %s v%d:", eName[e], cName[c], n);
		for (Int_t m = 0; m < kNM; m++) { TProfile2D * pm = fM[e][m] ? (TProfile2D *) fM[e][m]->Get(Form("pi0/centrclass_%d/hV%d_ip2_icc%d", c, n, c)) : nullptr; if (!pm) continue;
			Double_t chi2 = 0; Int_t nb = 0;
			for (Int_t i = 1; i <= h->GetNbinsX(); i++) for (Int_t j = 1; j <= h->GetNbinsY(); j++) { if (h->GetBinError(i, j) <= 0) continue;
				const Int_t g = pm->FindBin(h->GetXaxis()->GetBinCenter(i), h->GetYaxis()->GetBinCenter(j) / 1000.);
				const Double_t d = h->GetBinContent(i, j) - pm->GetBinContent(g), s2 = pow(h->GetBinError(i, j), 2) + pow(hs->GetBinError(i, j), 2) + pow(pm->GetBinError(g), 2);
				chi2 += d * d / s2; nb++; }
			printf("  %s %.1f/%d", modL[m], chi2, nb); }
		printf("\n");
	}
	// (a) 1.23: v1, v2 vs y per pt bin, per class
	for (Int_t c = 0; c < kC; c++) {
		TCanvas cv(Form("cA%d", c), "", 1800, 900); cv.Divide(4, 2);
		for (Int_t n = 1; n <= 2; n++) for (Int_t k = 1; k <= 4; k++) { cv.cd(k + 4 * (n - 1)); panelY(0, n, c, k, Form("A%d%d%d", c, n, k), k == 1 && n == 1); }
		save(cv, Form("pi0_flow_models_123_c%d", c));
	}
	// (b) 20-30 %: rows v1 1.23, v1 1.58, v2 1.23, v2 1.58; columns pt bins
	{
		TCanvas cv("cB", "", 1800, 1800); cv.Divide(4, 4);
		for (Int_t n = 1; n <= 2; n++) for (Int_t e = 0; e < 2; e++) for (Int_t k = 1; k <= 4; k++) {
			cv.cd(k + 4 * (2 * (n - 1) + e)); panelY(e, n, 2, k, Form("B%d%d%d", n, e, k), k == 1 && n == 1 && e == 0); }
		save(cv, "pi0_flow_models_both_c2");
	}
	// (c) fixed-weight integrated v2 vs centrality (data v2fix_std; models with the same pt-bin weights), 0-30 % at the right
	{
		TCanvas cv("cC", "", 1400, 600); cv.Divide(2, 1);
		const Double_t xc[4] = { 5, 15, 25, 35 };
		const Int_t mc[4] = { 0, 1, 2, 4 }; // model class for data class 0, 1, 2, 3 = 0-30 %
		const char * cl[4] = { "0-10%", "10-20%", "20-30%", "0-30%" };
		for (Int_t e = 0; e < 2; e++) {
			TFile * fw = TFile::Open(e == 0 ? w123 : w158);
			Double_t w[4][4]; for (Int_t c = 0; c < 4; c++) { TH1 * r = (TH1 *) fw->Get(Form("v2pt_std_c%d", c)); for (Int_t b = 0; b < 4; b++) w[c][b] = r->GetBinError(b + 1) > 0 ? 1 / TMath::Power(r->GetBinError(b + 1), 2) : 0; }
			fw->Close(); gROOT->cd();
			for (Int_t c = 0; c < 4; c++) { Double_t sw = 0; for (Int_t b = 0; b < 4; b++) sw += w[c][b]; printf("weights %s %s:", eName[e], cl[c]); for (Int_t b = 0; b < 4; b++) printf(" %.3f", w[c][b] / sw); printf("\n"); }
			Double_t v[4] = { 0 }, s[4] = { 0 }, y[4] = { 0 }; readInt(e == 0 ? t123 : t158, "v2fix_std", v, s, y);
			cv.cd(e + 1); pad(0.17, 0.13);
			gYlo = -0.16; gYhi = 0.1; TH1D * fr = frame(Form("frC%d", e), ";centrality [%];v_{2}", 0, 40, gYlo, gYhi);
			fr->GetXaxis()->SetNdivisions(0); fr->GetXaxis()->SetTitle("");
			for (Int_t c = 0; c < 4; c++) { TLatex t; t.SetTextFont(42); t.SetTextSize(0.045); t.SetTextAlign(23); t.DrawLatex(xc[c], gYlo - 0.004, cl[c]); }
			TLine l0; l0.SetLineStyle(3); l0.DrawLine(0, 0, 40, 0); TLine ls; ls.SetLineStyle(2); ls.SetLineColor(kGray); ls.DrawLine(30, gYlo, 30, gYhi);
			TLegend * l = leg(0.55, 0.16, 0.93, 0.36, 0.042);
			for (Int_t m = 0; m < kNM; m++) { if (!fM[e][m]) continue; TGraph * g = new TGraph(); TLine * l30 = nullptr;
				for (Int_t c = 0; c < 4; c++) {
					TProfile * p = (TProfile *) fM[e][m]->Get(Form("pi0/centrclass_%d/hV2_PT_ip2_icc%d", mc[c], mc[c])), * pi = (TProfile *) fM[e][m]->Get(Form("pi0/centrclass_%d/hV2_INT_ip2_icc%d", mc[c], mc[c]));
					if (!p) continue;
					Double_t sw = 0, sv = 0, se = 0; for (Int_t b = 0; b < 4; b++) { sw += w[c][b]; sv += w[c][b] * p->GetBinContent(b + 1); se += pow(w[c][b] * p->GetBinError(b + 1), 2); }
					const Double_t vm = sv / sw, em = TMath::Sqrt(se) / sw, tot = TMath::Hypot(s[c], y[c]);
					printf("%s %s %-14s v2fix %.4f +- %.4f | own spectrum %.4f +- %.4f | data %.4f +- %.4f +- %.4f | (data-model)/(stat+sys) %+.2f\n", eName[e], cl[c], modL[m], vm, em, pi ? pi->GetBinContent(1) : 0., pi ? pi->GetBinError(1) : 0., v[c], s[c], y[c], (v[c] - vm) / tot);
					if (c < 3) g->SetPoint(g->GetN(), xc[c], vm);
					else { l30 = new TLine(xc[c] - 2.5, vm, xc[c] + 2.5, vm); l30->SetLineColor(colM(m)); l30->SetLineWidth(3); l30->SetLineStyle(modS[m]); l30->Draw(); }
				}
				g->SetLineColor(colM(m)); g->SetLineWidth(3); g->SetLineStyle(modS[m]); g->Draw("l same"); l->AddEntry(g, modL[m], "l"); }
			TGraphErrors * g = new TGraphErrors();
			for (Int_t c = 0; c < 4; c++) { g->SetPoint(c, xc[c], v[c]); g->SetPointError(c, 0, s[c]); cbox(xc[c], v[c], 0.8, y[c], colE(e)); }
			stg(g, colE(e), 20, 1.3); g->Draw("p same"); l->AddEntry(g, "#pi^{0}", "p"); l->Draw();
			text(0.2, 0.88, Form("Ag+Ag %sA GeV", eName[e]), 0.048);
			text(0.2, 0.82, "100 < p_{t} < 900 MeV/c, 0.15 < y_{cm} < 0.65", 0.042);
		}
		save(cv, "pi0_v2int_models_centrality");
	}
}
