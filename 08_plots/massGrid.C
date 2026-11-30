// Invariant-mass grids of all (y, pt) bins entering hYield (stored per-bin fits of yields.root), and the stored eta fits (1.58).
//   root -l -b -q 'massGrid.C+("<ana 1.23>","<ana 1.58>","<out dir>")'
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TVectorD.h"
#include "TCanvas.h"
#include "TPad.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include <vector>
#include <algorithm>
#include <cstdio>

TString kAna[2];
const char * kEn[2] = { "1.23A GeV", "1.58A GeV" }, * kTag[2] = { "123", "158" }, * kCl[4] = { "0-10%", "10-20%", "20-30%", "0-30%" };
const Int_t kCol[2] = { kAzure + 2, kRed + 1 };
const Double_t kM0 = 40, kM1 = 290; // fit window (FIT_MIN, 290) of both productions
Int_t gId = 0;
FILE * gBad;

void txt(Double_t x, Double_t y, const char * s, Double_t sz, Int_t al = 13) { TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(sz); t.SetTextAlign(al); t.DrawLatex(x, y, s); }
void axes(TH1 * h, Bool_t xt, Bool_t yt, const char * ytit)
{
	h->SetTitle(Form(";%s;%s", xt ? "M_{#gamma#gamma} [MeV/c^{2}]" : "", yt ? ytit : ""));
	for (TAxis * a : { h->GetXaxis(), h->GetYaxis() }) { a->SetLabelSize(0.075); a->SetTitleSize(0.08); a->SetLabelFont(42); a->SetTitleFont(42); }
	h->GetXaxis()->SetNdivisions(503); h->GetYaxis()->SetNdivisions(504); h->GetYaxis()->SetMaxDigits(3);
	h->GetXaxis()->SetTitleOffset(1.0); h->GetYaxis()->SetTitleOffset(1.25);
}
// page: header in the top margin, grid of nr x nc pads below
TCanvas * page(const char * head, Int_t nr, Int_t nc, std::vector<TPad *> & pads)
{
	const Double_t w = 300 * nc + 60, h = 270 * nr + 60, top = 50. / h;
	TCanvas * cv = new TCanvas(Form("cv%d", gId++), "", w, h); cv->cd();
	txt(0.01, 1 - 0.15 * top, head, 32. / TMath::Min(w, h), 13);
	pads.clear();
	for (Int_t r = 0; r < nr; r++) for (Int_t c = 0; c < nc; c++) {
		cv->cd(); TPad * p = new TPad(Form("p%d", gId++), "", Double_t(c) / nc, (1 - top) * (nr - r - 1) / nr, Double_t(c + 1) / nc, (1 - top) * (nr - r) / nr);
		p->SetLeftMargin(0.2); p->SetBottomMargin(0.17); p->SetRightMargin(0.03); p->SetTopMargin(0.09); p->SetTicks(1, 1); p->Draw(); pads.push_back(p);
	}
	return cv;
}

struct Bin { Int_t iy, ip; };
void pi0Grids(Int_t e, Int_t c, const TString & out)
{
	TFile * f = TFile::Open(Form("%s/REF/yields.root", kAna[e].Data()));
	TH2 * hy = (TH2 *) f->Get(Form("hYield_c%d", c));
	std::vector<Int_t> ys, ps; // y and pt bins (0-based) with a yield
	for (Int_t iy = 1; iy <= hy->GetNbinsX(); iy++) for (Int_t ip = 1; ip <= hy->GetNbinsY(); ip++) if (hy->GetBinContent(iy, ip) > 0) {
		if (std::find(ys.begin(), ys.end(), iy - 1) == ys.end()) ys.push_back(iy - 1); if (std::find(ps.begin(), ps.end(), ip - 1) == ps.end()) ps.push_back(ip - 1); }
	std::sort(ys.begin(), ys.end()); std::sort(ps.begin(), ps.end());
	const Int_t maxC = 7, maxR = ps.size() <= 4 ? 10 : 5; // page size limits (A4 width readability)
	const Int_t ny = ys.size(), np = ps.size(), nyp = (ny + maxR - 1) / maxR, npp = (np + maxC - 1) / maxC;
	Int_t nBins = 0;
	for (Int_t kind = 0; kind < 2; kind++) for (Int_t a = 0; a < nyp; a++) for (Int_t b = 0; b < npp; b++) {
		const Int_t r0 = a * ny / nyp, r1 = (a + 1) * ny / nyp, c0 = b * np / npp, c1 = (b + 1) * np / npp; // balanced split
		std::vector<TPad *> pads; TCanvas * cv = page(Form("Ag+Ag %s, %s", kEn[e], kCl[c]), r1 - r0, c1 - c0, pads);
		for (Int_t r = r0; r < r1; r++) for (Int_t k = c0; k < c1; k++) {
			TPad * p = pads[(r - r0) * (c1 - c0) + (k - c0)]; p->cd();
			const Int_t iy = ys[r], ip = ps[k];
			if (hy->GetBinContent(iy + 1, ip + 1) <= 0) continue; // bin not in hYield: blank
			const TString d = Form("fits/exp_c%d_y%d_p%d/", c, iy, ip);
			TH1D * hs = (TH1D *) f->Get(d + "hSame"), * hb = (TH1D *) f->Get(d + "hBkg"), * hg = (TH1D *) f->Get(d + "hSig"); TVectorD * v = (TVectorD *) f->Get(d + "fit");
			if (!hs || !hb || !hg || !v) { txt(0.5, 0.5, "missing", 0.09, 22); printf("missing fit %s %s %s\n", kTag[e], kCl[c], d.Data()); continue; }
			const Double_t chi = (*v)[3] > 0 ? (*v)[2] / (*v)[3] : 0;
			Bool_t xt = kTRUE; for (Int_t r2 = r + 1; r2 < r1; r2++) if (hy->GetBinContent(ys[r2] + 1, ip + 1) > 0) xt = kFALSE; // lowest panel of the column
			const Bool_t yt = k == c0;
			if (kind == 0) {
				TH1D * h = (TH1D *) hs->Clone(Form("d%d", gId++)); h->Add(hb, -1); h->GetXaxis()->SetRangeUser(kM0, kM1);
				Double_t lo = 0, hi = 0; for (Int_t i = h->FindBin(kM0 + 1); i <= h->FindBin(kM1 - 1); i++) { lo = TMath::Min(lo, h->GetBinContent(i) - h->GetBinError(i)); hi = TMath::Max(hi, h->GetBinContent(i) + h->GetBinError(i)); }
				h->SetMinimum(lo - 0.05 * (hi - lo)); h->SetMaximum(hi + 0.55 * (hi - lo));
				h->SetMarkerStyle(20); h->SetMarkerSize(0.45); h->SetMarkerColor(kCol[e]); h->SetLineColor(kCol[e]); h->SetStats(0);
				axes(h, xt, yt, "same - background"); h->Draw("e1 x0");
				TLine * l0 = new TLine(kM0, 0, kM1, 0); l0->SetLineStyle(3); l0->Draw();
				TH1D * g = (TH1D *) hg->Clone(Form("g%d", gId++)); g->GetXaxis()->SetRangeUser(kM0, kM1); g->SetLineColor(kBlack); g->SetLineWidth(2); g->Draw("hist c same");
				h->Draw("e1 x0 same");
				// peak position of the data (counts-weighted mean 115-155 MeV) vs the fitted shape
				Double_t sw = 0, sm = 0, gw = 0, gm = 0;
				for (Int_t i = h->FindBin(115.1); i <= h->FindBin(154.9); i++) { const Double_t x = h->GetBinCenter(i), y = h->GetBinContent(i); if (y > 0) { sw += y; sm += y * x; } }
				for (Int_t i = g->FindBin(115.1); i <= g->FindBin(154.9); i++) { gw += g->GetBinContent(i); gm += g->GetBinContent(i) * g->GetBinCenter(i); }
				const Double_t dPk = (sw > 0 && gw > 0) ? sm / sw - gm / gw : 0, sig = (*v)[1] > 0 ? (*v)[0] / (*v)[1] : 0;
				nBins++;
				if (chi > 3 || TMath::Abs(dPk) > 4 || sig < 3)
					fprintf(gBad, "%s %-6s y %.2f-%.2f pt %4.0f-%4.0f: chi2/ndf %.0f/%.0f = %.2f, N/dN %.1f, data-fit peak %+.1f MeV, S/B %.3f%s%s%s\n", kTag[e], kCl[c],
					        hy->GetXaxis()->GetBinLowEdge(iy + 1), hy->GetXaxis()->GetBinUpEdge(iy + 1), hy->GetYaxis()->GetBinLowEdge(ip + 1), hy->GetYaxis()->GetBinUpEdge(ip + 1), (*v)[2], (*v)[3], chi, sig, dPk, (*v)[4],
					        chi > 3 ? "  [chi2]" : "", TMath::Abs(dPk) > 4 ? "  [peak]" : "", sig < 3 ? "  [weak]" : "");
			} else {
				TH1D * h = (TH1D *) hs->Clone(Form("s%d", gId++)), * b = (TH1D *) hb->Clone(Form("b%d", gId++));
				h->GetXaxis()->SetRangeUser(kM0, kM1); b->GetXaxis()->SetRangeUser(kM0, kM1);
				Double_t hi = 0; for (Int_t i = h->FindBin(kM0 + 1); i <= h->FindBin(kM1 - 1); i++) hi = TMath::Max(hi, h->GetBinContent(i) + h->GetBinError(i));
				h->SetMinimum(0); h->SetMaximum(1.45 * hi); h->SetStats(0);
				h->SetMarkerStyle(20); h->SetMarkerSize(0.4); h->SetMarkerColor(kCol[e]); h->SetLineColor(kCol[e]);
				axes(h, xt, yt, "same event"); h->Draw("e1 x0");
				b->SetFillColorAlpha(kGray + 1, 0.45); b->SetLineColor(kGray + 2); b->Draw("hist same"); h->Draw("e1 x0 same");
			}
			txt(0.23, 0.88, Form("%.0f-%.0f MeV/c", hy->GetYaxis()->GetBinLowEdge(ip + 1), hy->GetYaxis()->GetBinUpEdge(ip + 1)), 0.08);
			if (k == c0) txt(0.23, 0.78, Form("%.2f < y_{cm} < %.2f", hy->GetXaxis()->GetBinLowEdge(iy + 1), hy->GetXaxis()->GetBinUpEdge(iy + 1)), 0.08);
			txt(0.95, k == c0 ? 0.68 : 0.78, Form("#chi^{2}/ndf %.1f", chi), 0.08, 33);
		}
		const TString n = Form("%s/pi0_mass_%s_%s_c%d%s", out.Data(), kind ? "bkg" : "signal", kTag[e], c, nyp * npp > 1 ? Form("_%d", a * npp + b + 1) : "");
		cv->SaveAs(n + ".pdf"); cv->SaveAs(n + ".png");
	}
	printf("%s %s: %d y x %d pt bins, %d fitted bins drawn, pages %d per kind\n", kTag[e], kCl[c], ny, np, nBins, nyp * npp);
}

// eta (1.58): stored same - background (from the same/mixed ratio fit) and the fitted signal, every selection entering the spectra
void etaGrid(const TString & out)
{
	TFile * f = TFile::Open(Form("%s/REF/eta.root", kAna[1].Data()));
	struct Row { const char * pre; const char * lab; Int_t n; };
	for (Int_t fig = 0; fig < 2; fig++) {
		std::vector<std::vector<TString>> tags; std::vector<TString> rowLab;
		if (fig == 0) { const char * pre[4] = { "", "c0_", "c1_", "c2_" }; const Int_t cls[4] = { 3, 0, 1, 2 };
			for (Int_t r = 0; r < 4; r++) { std::vector<TString> t; for (Int_t k = 1; k <= 4; k++) t.push_back(Form("%spt%d", pre[r], k)); tags.push_back(t); rowLab.push_back(kCl[cls[r]]); } }
		else { std::vector<TString> t; for (Int_t k = 1; k <= 5; k++) t.push_back(Form("y%d", k)); tags.push_back(t); rowLab.push_back(kCl[3]); }
		const Int_t nr = tags.size(), nc = tags[0].size();
		std::vector<TPad *> pads; TCanvas * cv = page("Ag+Ag 1.58A GeV", nr, nc, pads);
		for (Int_t r = 0; r < nr; r++) for (Int_t k = 0; k < nc; k++) {
			pads[r * nc + k]->cd();
			const TString t = tags[r][k];
			TH1D * d = (TH1D *) f->Get("hEtaSub_" + t), * g = (TH1D *) f->Get("hEtaSig_" + t); TVectorD * v = (TVectorD *) f->Get("etaFit_" + t);
			if (!d || !g || !v) { printf("eta: no stored fit %s (blank)\n", t.Data()); continue; }
			d = (TH1D *) d->Clone(Form("e%d", gId++)); g = (TH1D *) g->Clone(Form("eg%d", gId++));
			d->GetXaxis()->SetRangeUser(340, 860); g->GetXaxis()->SetRangeUser(340, 860);
			Double_t lo = 0, hi = 0; for (Int_t i = d->FindBin(341.); i <= d->FindBin(859.); i++) { lo = TMath::Min(lo, d->GetBinContent(i) - d->GetBinError(i)); hi = TMath::Max(hi, d->GetBinContent(i) + d->GetBinError(i)); }
			d->SetMinimum(lo - 0.05 * (hi - lo)); d->SetMaximum(hi + 0.55 * (hi - lo)); d->SetStats(0);
			d->SetMarkerStyle(20); d->SetMarkerSize(0.6); d->SetMarkerColor(kCol[1]); d->SetLineColor(kCol[1]);
			axes(d, r == nr - 1, k == 0, "same - background"); d->Draw("e1 x0");
			TLine * l0 = new TLine(340, 0, 860, 0); l0->SetLineStyle(3); l0->Draw();
			g->SetLineColor(kBlack); g->SetLineWidth(2); g->Draw("hist c same"); d->Draw("e1 x0 same");
			const TString lab = t.Contains("pt") ? Form("%d-%d MeV/c", 200 * (t(t.Length() - 1) - '1'), 200 * (t(t.Length() - 1) - '0')) : Form("%.2f < y_{cm} < %.2f", 0.05 + 0.2 * (t(1) - '1'), 0.25 + 0.2 * (t(1) - '1'));
			const Double_t chi = (*v)[3] > 0 ? (*v)[2] / (*v)[3] : 0;
			txt(0.23, 0.88, lab, 0.075); if (k == 0) txt(0.23, 0.79, rowLab[r], 0.075); txt(0.95, 0.88, Form("#chi^{2}/ndf %.1f", chi), 0.075, 33);
			const Double_t sig = (*v)[1] > 0 ? (*v)[0] / (*v)[1] : 0;
			if (chi > 3 || TMath::Abs((*v)[4] - 547.9) > 15 || sig < 3)
				fprintf(gBad, "158 eta %-6s %-16s: chi2/ndf %.0f/%.0f = %.2f, N = %.0f +- %.0f (%.1f sigma), peak %.1f MeV%s%s%s\n", rowLab[r].Data(), lab.Data(), (*v)[2], (*v)[3], chi, (*v)[0], (*v)[1], sig, (*v)[4],
				        chi > 3 ? "  [chi2]" : "", TMath::Abs((*v)[4] - 547.9) > 15 ? "  [peak]" : "", sig < 3 ? "  [weak]" : "");
		}
		const TString n = Form("%s/eta_mass_158_%s", out.Data(), fig ? "y" : "pt");
		cv->SaveAs(n + ".pdf"); cv->SaveAs(n + ".png");
	}
}

void massGrid(TString a123, TString a158, TString out)
{
	kAna[0] = a123; kAna[1] = a158;
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0); gSystem->mkdir(out, kTRUE);
	gBad = fopen(out + "/bad_bins.txt", "w");
	fprintf(gBad, "Bins with chi2/ndf > 3, |data - fitted peak| > 4 MeV (counts-weighted mean 115-155 MeV) or N/dN < 3 (pi0); eta: chi2/ndf > 3, |peak - 547.9| > 15 MeV or < 3 sigma.\n");
	for (Int_t e = 0; e < 2; e++) for (Int_t c = 0; c < 3; c++) pi0Grids(e, c, out);
	etaGrid(out);
	fclose(gBad);
}
