// pi0 yield vs phi - Psi_EP (N_PHI_BINS bins) with the Fourier fit, 1.23 (top row) and 1.58 (bottom row), pt columns, y-integrated 0.15-0.65;
// one canvas per class and 0-30 %; 20-30 % also split in y (one canvas per energy). Panels: resolution-corrected v1, v2 +- stat, chi2/ndf.
//   root -l -b -q 'flowBoth.C+("exp123.root","conf123","exp158.root","conf158","outdir")'
#include "../05_pi0_flow/flowInt.C"
#include "TPad.h"
#include "TLine.h"

struct Panel { TH1D * h = nullptr; TF1 * f = nullptr; Double_t v1 = 0, e1 = 0, v2 = 0, e2 = 0, chi2 = 0; Int_t ndf = 0; };

// sum of the classes in cls; fit N (1 + 2 a1 cos + 2 a2 cos 2) to the bin contents; corrected v_n = a_n / sinc / R (signal-weighted R)
Panel panel(TFile * in, const GlobalParameters & par, const std::vector<Int_t> & cls, Double_t pt1, Double_t pt2, Double_t y1, Double_t y2, const TString & name)
{
	Panel p; const Int_t nPhi = par.N_PHI_BINS;
	std::vector<Double_t> n(nPhi, 0.), e2(nPhi, 0.); Double_t sw = 0, sR[2] = { 0, 0 };
	for (Int_t c : cls) {
		Double_t r1, r2; eventPlaneResolution((TH1 *) in->Get(Form("hDeltaABcent10_%d", c)), r1, r2);
		const PhiDist d = extract((THnF *) in->Get(Form("sameFlow_c%d", c)), (THnF *) in->Get(Form("mixFlow_c%d", c)), pt1, pt2, y1, y2, nPhi, par);
		if (!d.ok) continue;
		Double_t tot = 0; for (Int_t j = 0; j < nPhi; j++) { n[j] += d.n[j]; e2[j] += d.e[j] * d.e[j]; tot += d.n[j]; }
		sw += tot; sR[0] += tot * r1; sR[1] += tot * r2;
	}
	if (sw <= 0) return p;
	p.h = new TH1D(name, ";#phi - #Psi_{EP} [deg];dN/d#phi (norm.)", nPhi, -180, 180);
	for (Int_t j = 0; j < nPhi; j++) { p.h->SetBinContent(j + 1, n[j] / sw * nPhi); p.h->SetBinError(j + 1, TMath::Sqrt(e2[j]) / sw * nPhi); }
	p.f = new TF1(name + "_f", "[0]*(1+2*[1]*cos(x*TMath::DegToRad())+2*[2]*cos(2*x*TMath::DegToRad()))", -180, 180);
	p.f->SetParameters(1, 0, 0); p.h->Fit(p.f, "QN0I");
	const Double_t d = TMath::TwoPi() / nPhi;
	for (Int_t h = 1; h <= 2; h++) { const Double_t sinc = 1; // integral fit ("I"): bin averaging included
		const Double_t R = sR[h - 1] / sw, a = p.f->GetParameter(h) / sinc / R, ea = p.f->GetParError(h) / sinc / R;
		if (h == 1) { p.v1 = a; p.e1 = ea; } else { p.v2 = a; p.e2 = ea; } }
	(void) d;
	p.chi2 = p.f->GetChisquare(); p.ndf = p.f->GetNDF();
	return p;
}

void header(const TString & h, const TString & r1, const TString & r2)
{
	TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.062); t.DrawLatex(0.20, 0.955, h);
	t.SetTextSize(0.058); t.SetTextAlign(31); t.DrawLatex(0.96, 0.875, r1); t.DrawLatex(0.96, 0.715, r2);
}

void drawPanel(Panel & p, Int_t col)
{
	if (!p.h) return;
	gPad->SetLeftMargin(0.19); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.36); gPad->SetBottomMargin(0.15);
	p.h->SetMarkerStyle(20); p.h->SetMarkerSize(0.9); p.h->SetMarkerColor(col); p.h->SetLineColor(col);
	Double_t lo = 1e9, hi = -1e9; for (Int_t b = 1; b <= p.h->GetNbinsX(); b++) { lo = TMath::Min(lo, p.h->GetBinContent(b) - p.h->GetBinError(b)); hi = TMath::Max(hi, p.h->GetBinContent(b) + p.h->GetBinError(b)); }
	p.h->SetMinimum(lo - 0.05 * (hi - lo)); p.h->SetMaximum(hi + 0.05 * (hi - lo));
	for (TAxis * a : { p.h->GetXaxis(), p.h->GetYaxis() }) { a->SetLabelSize(0.06); a->SetTitleSize(0.065); }
	p.h->GetYaxis()->SetTitleOffset(1.45); p.h->GetXaxis()->SetNdivisions(506);
	p.h->Draw("e"); p.f->SetLineColor(kBlack); p.f->SetLineWidth(2); p.f->Draw("same");
	TLatex t; t.SetNDC(); t.SetTextSize(0.058); t.SetTextFont(42);
	t.DrawLatex(0.20, 0.875, Form("v_{1} = %.3f #pm %.3f", p.v1, p.e1));
	t.DrawLatex(0.20, 0.795, Form("v_{2} = %.3f #pm %.3f", p.v2, p.e2));
	t.DrawLatex(0.20, 0.715, Form("#chi^{2}/ndf = %.1f/%d", p.chi2, p.ndf));
}

void flowBoth(TString e123, TString c123, TString e158, TString c158, TString outdir)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gSystem->mkdir(outdir, kTRUE);
	TFile * f[2] = { TFile::Open(e123), TFile::Open(e158) };
	GlobalParameters p123(c123), p158(c158); const GlobalParameters * par[2] = { &p123, &p158 };
	const char * lab[2] = { "1.23A GeV", "1.58A GeV" };
	const std::vector<std::vector<Int_t>> classes = { { 0 }, { 1 }, { 2 }, { 0, 1, 2 } };
	const char * cname[4] = { "0-10%", "10-20%", "20-30%", "0-30%" };
	FILE * txt = fopen(outdir + "/flow_panels.txt", "w");
	for (Int_t k = 0; k < 4; k++) {
		TCanvas cv(Form("cv%d", k), "", 2200, 1000); cv.Divide(4, 2, 0.002, 0.002);
		for (Int_t en = 0; en < 2; en++) for (Int_t i = 0; i < 4; i++) {
			cv.cd(en * 4 + i + 1);
			Panel p = panel(f[en], *par[en], classes[k], kPtE[i], kPtE[i + 1], kYLo, kYHi, Form("h_%d_%d_%d", k, en, i));
			drawPanel(p, en ? kRed + 1 : kAzure + 2);
			header(Form("Ag+Ag %s, %s", lab[en], cname[k]), Form("%.0f-%.0f MeV/c", kPtE[i], kPtE[i + 1]), Form("%.2f < y_{cm} < %.2f", kYLo, kYHi));
			fprintf(txt, "%s %s pt %.0f-%.0f y %.2f-%.2f: v1 %.4f +- %.4f  v2 %.4f +- %.4f  chi2/ndf %.1f/%d\n", lab[en], cname[k], kPtE[i], kPtE[i + 1], kYLo, kYHi, p.v1, p.e1, p.v2, p.e2, p.chi2, p.ndf);
		}
		const TString n = Form("%s/flow_dphi_%s", outdir.Data(), k < 3 ? Form("c%d", k) : "0-30");
		cv.SaveAs(n + ".pdf"); cv.SaveAs(n + ".png");
	}
	const Double_t yS[4] = { 0.15, 0.30, 0.45, 0.65 };
	for (Int_t en = 0; en < 2; en++) {
		TCanvas cv(Form("cy%d", en), "", 2200, 1400); cv.Divide(4, 3, 0.002, 0.002);
		for (Int_t j = 0; j < 3; j++) for (Int_t i = 0; i < 4; i++) {
			cv.cd(j * 4 + i + 1);
			Panel p = panel(f[en], *par[en], { 2 }, kPtE[i], kPtE[i + 1], yS[j], yS[j + 1], Form("hy_%d_%d_%d", en, j, i));
			drawPanel(p, en ? kRed + 1 : kAzure + 2);
			header(Form("Ag+Ag %s, 20-30%%", lab[en]), Form("%.0f-%.0f MeV/c", kPtE[i], kPtE[i + 1]), Form("%.2f < y_{cm} < %.2f", yS[j], yS[j + 1]));
			fprintf(txt, "%s 20-30%% pt %.0f-%.0f y %.2f-%.2f: v1 %.4f +- %.4f  v2 %.4f +- %.4f  chi2/ndf %.1f/%d\n", lab[en], kPtE[i], kPtE[i + 1], yS[j], yS[j + 1], p.v1, p.e1, p.v2, p.e2, p.chi2, p.ndf);
		}
		const TString n = Form("%s/flow_dphi_c2_ysplit_%s", outdir.Data(), en ? "158" : "123");
		cv.SaveAs(n + ".pdf"); cv.SaveAs(n + ".png");
	}
	for (Int_t g = 0; g < kNContrast / 4; g++) { // merged contrast bins: (a) peripheral forward, (b) low y; b: flat expectation drawn
		TCanvas cv(Form("cc%d", g), "", 2200, 1000); cv.Divide(4, 2, 0.002, 0.002);
		for (Int_t en = 0; en < 2; en++) for (Int_t i = 0; i < 4; i++) {
			const Contrast & k = kContrast[4 * g + i];
			cv.cd(en * 4 + i + 1);
			Panel p = panel(f[en], *par[en], k.cls, k.pt1, k.pt2, k.y1, k.y2, Form("hc_%d_%d_%d", g, en, i));
			drawPanel(p, en ? kRed + 1 : kAzure + 2);
			if (g >= 2 && p.h) { TLine * l = new TLine(-180, p.f->GetParameter(0), 180, p.f->GetParameter(0)); l->SetLineStyle(2); l->SetLineColor(kGray + 2); l->SetLineWidth(2); l->Draw(); }
			TString nm = k.name; nm = nm(0, nm.First(' '));
			header(Form("Ag+Ag %s, %s", lab[en], nm.Data()), Form("%.0f-%.0f MeV/c", k.pt1, k.pt2), Form("%.2f < y_{cm} < %.2f", k.y1, k.y2));
			fprintf(txt, "%s %s y %.2f-%.2f: v1 %.4f +- %.4f  v2 %.4f +- %.4f  chi2/ndf %.1f/%d\n", lab[en], k.name, k.y1, k.y2, p.v1, p.e1, p.v2, p.e2, p.chi2, p.ndf);
		}
		const char * gn[4] = { "c2_forward", "c12_forward", "c0_lowy", "c12_lowy" };
		const TString n = Form("%s/flow_dphi_contrast_%s", outdir.Data(), gn[g]);
		cv.SaveAs(n + ".pdf"); cv.SaveAs(n + ".png");
	}
	fclose(txt);
}
