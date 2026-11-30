// eta -> gamma gamma yields (replaces the selection scan of the thesis, 4.7.1).
//   root -l -b -q 'eta.C+("exp.root","sim.root","outdir")'      outdir/yields.root (pi0 yields, beta-cut efficiencies) is used if present
// Input: THnF (M_gg, pt, y_cm, min photon energy) of same-event and mixed-event pairs, true eta pairs and generated eta (simulation).
// Selection: fixed before looking at the data peak. Photon threshold = the one with the largest expected significance
//   S_sim / sqrt(B_data) (signal from the simulation, background from the mixed events of the data).
// Extraction: same/mixed = polynomial(M) + N * T(M - delta) / mixed, fitted in kFit; T = line shape of true eta pairs in the
//   simulation. The true pairs have a Gaussian core and wide tails (photons with lost or added energy, 30-40 % of the pairs);
//   the tails cannot be separated from the background, so the signal is the core, in data and in the simulation alike
//   (core + tail fit of the true pairs; tail parameters from the integrated sample). The shift delta comes from the 0-30 %
//   integrated fit and is fixed in the centrality and pt bins; the width is the simulated one (free width = cross-check). The simulation is too small to give the background shape (0.3 % per 40 MeV; the
//   signal is 1 % of the background), so the same/mixed shape is a polynomial.
// Yield = N / (acc x eff) / events x beta-cut correction (tag and probe, data vs simulation, at the photon energies of eta pairs);
//   acc x eff = core of the true eta pairs / generated eta in the same pt and rapidity range.
// 4pi: with the generated (SMASH) pt-y shape; alternative: isotropic thermal source with the fitted inverse slope (TAPS convention).
#include "TFile.h"
#include "THn.h"
#include "TH1D.h"
#include "TH2.h"
#include "TH3.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TVectorD.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include "TRandom3.h"
#include "TLorentzVector.h"
#include <vector>
#include <iostream>

const Int_t kCent = 3, kRebin = 5;          // 20 MeV bins
const Double_t kMEta = 547.862;
Double_t gFit[2] = { 340, 860 };            // fit range of same/mixed [MeV]
Int_t gOrder = 3;                           // polynomial order of the same/mixed shape
Double_t kYMin = 0.05, kYMax = 1.05;        // rapidity range (bins of the input histograms)
Int_t gY1 = 1, gY2 = 5;

struct Shape { Double_t mu = kMEta, sigma = 40, ft = 0, dt = 0, rt = 2, n = 0, en = 0; }; // core + tail Gaussian; n = area of the core [pairs]
struct Sel { Int_t c1, c2, pt1, pt2; TString label; Int_t y1 = 0, y2 = 0; TString tag = ""; }; // y1, y2: rapidity bins (0: gY1, gY2)
struct Res { Double_t N = 0, eN = 0, delta = 0, eDelta = 0, w = 1, eW = 0, chi2 = 0; Int_t ndf = 0; Bool_t ok = kFALSE; TH1D * ratio = nullptr; TF1 * fit = nullptr; TH1D * mix = nullptr; };

Int_t gE = 1; // photon-threshold bin
Bool_t gFixW = kFALSE;

TH1D * project(TFile * f, const char * tag, const Sel & s, const char * name, Int_t rebin = kRebin)
{
	TH1D * sum = nullptr;
	for (Int_t c = s.c1; c <= s.c2; c++) {
		THnF * h = (THnF *) f->Get(Form("%sEta_c%d", tag, c));
		if (!h) return nullptr;
		h->GetAxis(1)->SetRange(s.pt1, s.pt2);
		h->GetAxis(2)->SetRange(s.y1 > 0 ? s.y1 : gY1, s.y2 > 0 ? s.y2 : gY2);
		h->GetAxis(3)->SetRange(gE, h->GetAxis(3)->GetNbins());
		TH1D * p = h->Projection(0, "E");
		if (!sum) { sum = p; sum->SetName(name); sum->SetDirectory(nullptr); } else { sum->Add(p); delete p; }
	}
	if (rebin > 1) sum->Rebin(rebin);
	return sum;
}

// fraction of the core of the line shape in [lo, hi] for a shift d and a width scale w
Double_t shapeFrac(const Shape & s, Double_t lo, Double_t hi, Double_t d, Double_t w)
{
	auto g = [&](Double_t mu, Double_t sg) { return 0.5 * (TMath::Erf((hi - mu) / (TMath::Sqrt2() * sg)) - TMath::Erf((lo - mu) / (TMath::Sqrt2() * sg))); };
	return g(s.mu + d, s.sigma * w); // core only: the wide tails (lost or added energy) cannot be told from the background
}

// line shape of true eta pairs: binned likelihood fit; tail parameters free (tail = nullptr) or taken from *tail
Shape trueShape(TH1D * t, const Shape * tail = nullptr)
{
	Shape s;
	if (!t || t->Integral() < 80) return s;
	const Double_t bw = t->GetBinWidth(1);
	TF1 f("fShape", [bw](Double_t * x, Double_t * p) {
		auto g = [&](Double_t mu, Double_t sg) { return TMath::Gaus(x[0], mu, sg, kTRUE); };
		return p[0] * bw * ((1 - p[3]) * g(p[1], p[2]) + p[3] * g(p[1] + p[4], p[2] * p[5])); }, 300, 900, 6);
	f.SetParameters(t->Integral(), 548, 35, 0.2, 0, 2.5);
	f.SetParLimits(1, 520, 580); f.SetParLimits(2, 15, 70); f.SetParLimits(3, 0, 0.6); f.SetParLimits(4, -60, 60); f.SetParLimits(5, 1.5, 6);
	if (tail) { f.FixParameter(3, tail->ft); f.FixParameter(4, tail->dt); f.FixParameter(5, tail->rt); }
	TFitResultPtr r = t->Fit(&f, "QNRLS0");
	if (!(r.Get() && r->IsValid())) return s;
	s.mu = f.GetParameter(1); s.sigma = f.GetParameter(2); s.ft = f.GetParameter(3); s.dt = f.GetParameter(4); s.rt = f.GetParameter(5);
	s.n = f.GetParameter(0) * (1 - s.ft); s.en = f.GetParError(0) * (1 - s.ft); // core
	if (!tail) { // error of the core area with free tail parameters
		const Double_t c00 = r->CovMatrix(0, 0), c33 = r->CovMatrix(3, 3), c03 = r->CovMatrix(0, 3), n0 = f.GetParameter(0);
		s.en = TMath::Sqrt(TMath::Max(0., (1 - s.ft) * (1 - s.ft) * c00 + n0 * n0 * c33 - 2 * n0 * (1 - s.ft) * c03));
	}
	return s;
}

// fit of same/mixed; delta and w: free if eDelta0 < 0, else fixed to (delta0, w0)
Res fitEta(TH1D * same, TH1D * mix, const Shape & sh, Double_t delta0, Double_t w0, Bool_t freeShape, const char * name)
{
	Res r;
	if (!same || !mix || sh.n <= 0) return r;
	r.mix = mix;
	r.ratio = (TH1D *) same->Clone(Form("ratio_%s", name)); r.ratio->SetDirectory(nullptr);
	r.ratio->Divide(mix);
	const Int_t n1 = same->FindBin(gFit[0] + 1), n2 = same->FindBin(gFit[1] - 1);
	const Double_t k0 = same->Integral(n1, n2) / mix->Integral(n1, n2);
	TF1 * f = new TF1(Form("fit_%s", name), [mix, sh](Double_t * x, Double_t * p) {
		const Int_t b = mix->FindBin(x[0]);
		const Double_t t = (x[0] - 550.) / 100., m = mix->GetBinContent(b);
		const Double_t pol = p[0] + t * (p[1] + t * (p[2] + t * (p[3] + t * p[4])));
		return pol + (m > 0 ? p[5] * shapeFrac(sh, mix->GetXaxis()->GetBinLowEdge(b), mix->GetXaxis()->GetBinUpEdge(b), p[6], p[7]) / m : 0.); }, gFit[0], gFit[1], 8);
	f->SetNpx(Int_t((gFit[1] - gFit[0]) / same->GetBinWidth(1)));
	f->SetParameters(k0, 0, 0, 0, 0, 0.005 * mix->Integral(mix->FindBin(sh.mu - 40), mix->FindBin(sh.mu + 40)) * k0, delta0, w0);
	for (Int_t i = gOrder + 1; i < 5; i++) f->FixParameter(i, 0);
	if (freeShape) { f->SetParLimits(6, -40, 60); if (gFixW) f->FixParameter(7, w0); else f->SetParLimits(7, 0.6, 1.6); } else { f->FixParameter(6, delta0); f->FixParameter(7, w0); }
	TFitResultPtr fr = r.ratio->Fit(f, "QNRS0");
	if (!(fr.Get() && fr->IsValid())) { fr = r.ratio->Fit(f, "QNRS0M"); }
	r.fit = f; r.ok = fr.Get() && fr->IsValid();
	r.N = f->GetParameter(5); r.eN = f->GetParError(5); r.delta = f->GetParameter(6); r.eDelta = f->GetParError(6); r.w = f->GetParameter(7); r.eW = f->GetParError(7);
	r.chi2 = f->GetChisquare(); r.ndf = f->GetNDF();
	return r;
}

void drawFit(TVirtualPad * top, TVirtualPad * bot, const Res & r, const Shape & sh, const TString & label, Double_t signifN)
{
	TLatex tex; tex.SetNDC();
	top->cd(); top->SetLeftMargin(0.19); top->SetBottomMargin(0.12); top->SetRightMargin(0.03);
	TH1D * h = r.ratio; h->SetMarkerStyle(20); h->SetMarkerSize(0.6); h->SetLineColor(kBlack);
	h->GetXaxis()->SetRangeUser(gFit[0] - 40, gFit[1]);
	Double_t lo = 1e9, hi = -1e9;
	for (Int_t b = h->FindBin(gFit[0] + 1); b <= h->FindBin(gFit[1] - 1); b++) { lo = TMath::Min(lo, h->GetBinContent(b) - h->GetBinError(b)); hi = TMath::Max(hi, h->GetBinContent(b) + h->GetBinError(b)); }
	h->GetYaxis()->SetRangeUser(lo - 0.15 * (hi - lo), hi + 0.45 * (hi - lo));
	h->GetYaxis()->SetTitle("same / mixed"); h->GetXaxis()->SetTitle("M_{#gamma#gamma} [MeV/c^{2}]"); h->GetYaxis()->SetTitleOffset(1.75); h->GetYaxis()->CenterTitle();
	for (TAxis * a : { h->GetXaxis(), h->GetYaxis() }) { a->SetTitleSize(0.055); a->SetLabelSize(0.045); }
	h->Draw("e");
	if (r.fit) {
		r.fit->SetLineColor(kRed); r.fit->SetLineWidth(2); r.fit->Draw("same");
		TF1 * bg = new TF1(Form("%s_bg", r.fit->GetName()), "pol4", gFit[0], gFit[1]);
		const Double_t * p = r.fit->GetParameters();
		// polynomial in t = (m - 550) / 100 written in m
		TF1 * bgt = new TF1(Form("%s_bgt", r.fit->GetName()), [p](Double_t * x, Double_t *) { const Double_t t = (x[0] - 550.) / 100.; return p[0] + t * (p[1] + t * (p[2] + t * (p[3] + t * p[4]))); }, gFit[0], gFit[1], 0);
		delete bg;
		bgt->SetLineColor(kGreen + 2); bgt->SetLineStyle(2); bgt->Draw("same");
	}
	tex.SetTextSize(0.05); tex.DrawLatex(0.20, 0.92, label);
	tex.SetTextSize(0.045);
	tex.DrawLatex(0.23, 0.84, Form("N_{#eta} = %.0f #pm %.0f (%.1f#sigma)", r.N, r.eN, signifN));
	tex.DrawLatex(0.23, 0.78, Form("#chi^{2}/ndf = %.0f/%d", r.chi2, r.ndf));
	bot->cd(); bot->SetLeftMargin(0.19); bot->SetBottomMargin(0.12); bot->SetRightMargin(0.03);
	TH1D * d = (TH1D *) h->Clone(Form("%s_sub", h->GetName())); d->SetDirectory(nullptr);
	TH1D * line = (TH1D *) h->Clone(Form("%s_line", h->GetName())); line->SetDirectory(nullptr); line->Reset(); line->SetMinimum(-1111); line->SetMaximum(-1111);
	for (Int_t b = 1; b <= d->GetNbinsX(); b++) {
		const Double_t x = d->GetBinCenter(b), m = r.mix->GetBinContent(b);
		if (x < gFit[0] || x > gFit[1] || !r.fit) { d->SetBinContent(b, 0); d->SetBinError(b, 0); continue; }
		const Double_t sig = m > 0 ? r.N * shapeFrac(sh, d->GetXaxis()->GetBinLowEdge(b), d->GetXaxis()->GetBinUpEdge(b), r.delta, r.w) : 0;
		d->SetBinContent(b, (h->GetBinContent(b) - r.fit->Eval(x)) * m + sig); d->SetBinError(b, h->GetBinError(b) * m);
		line->SetBinContent(b, sig);
	}
	d->GetYaxis()->SetTitle(Form("same - background  [pairs / %.0f MeV/c^{2}]", d->GetBinWidth(1))); d->SetLineColor(kBlue + 1); d->SetMarkerColor(kBlue + 1); d->GetYaxis()->SetTitleOffset(1.75); d->GetYaxis()->CenterTitle(kFALSE);
	d->GetYaxis()->UnZoom(); d->SetMinimum(-1111); d->SetMaximum(-1111);
	d->Draw("e");
	line->SetLineColor(kRed); line->SetLineWidth(2); line->Draw("hist same");
	TLine * l0 = new TLine(gFit[0] - 40, 0, gFit[1], 0); l0->SetLineStyle(3); l0->Draw();
}

void eta(TString expFile, TString simFile, TString outdir = ".", Int_t order = 3, Double_t fitLo = 340, Double_t fitHi = 860, Int_t eBin = 0, TString tag = "", Bool_t freeWidth = kFALSE, Int_t yBin1 = 1, Int_t yBin2 = 5)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0);
	gSystem->mkdir(outdir, kTRUE);
	gOrder = order; gFit[0] = fitLo; gFit[1] = fitHi;
	TFile * fe = TFile::Open(expFile), * fs = TFile::Open(simFile);
	if (!fe || !fs || !fe->Get("sameEta_c0") || !fs->Get("trueEtaEta_c0")) { std::cerr << "eta: histograms missing" << std::endl; return; }
	TFile * fy = TFile::Open(outdir + "/yields.root"); // pi0 yields and beta-cut efficiencies of the same set
	TH3 * hGen = (TH3 *) fs->Get("hGenEta");
	TH1 * hEvE = (TH1 *) fe->Get("hEvents"), * hEvS = (TH1 *) fs->Get("hEvents");
	const TAxis * axPt = ((THnF *) fe->Get("sameEta_c0"))->GetAxis(1), * axE = ((THnF *) fe->Get("sameEta_c0"))->GetAxis(3);
	const Int_t nPt = axPt->GetNbins(), nE = axE->GetNbins();
	const TAxis * axY = ((THnF *) fe->Get("sameEta_c0"))->GetAxis(2);
	gY1 = yBin1; gY2 = yBin2; kYMin = axY->GetBinLowEdge(gY1); kYMax = axY->GetBinUpEdge(gY2);
	const Sel all = { 0, kCent - 1, 1, nPt, "0-30%" };

	// ---- photon threshold from the expected significance (no data signal involved)
	printf("expected significance of the eta peak per photon threshold (simulated signal scaled to the data events, mixed-event background of the data):\n");
	Double_t nExpAll = 0, nSimAll = 0;
	for (Int_t c = 0; c < kCent; c++) { nExpAll += hEvE->GetBinContent(c + 1); nSimAll += hEvS->GetBinContent(c + 1); }
	Int_t best = 1; Double_t bestS = 0; std::vector<Double_t> sig;
	for (gE = 1; gE <= nE; gE++) {
		TH1D * t = project(fs, "trueEta", all, "tE", 1), * m = project(fe, "mix", all, "mE", 1), * s = project(fe, "same", all, "sE", 1);
		const Int_t b1 = t->FindBin(kMEta - 60), b2 = t->FindBin(kMEta + 60), n1 = m->FindBin(801), n2 = m->FindBin(899);
		const Double_t S = t->Integral(b1, b2) * nExpAll / nSimAll, B = m->Integral(b1, b2) * s->Integral(n1, n2) / m->Integral(n1, n2);
		printf("  E_gamma > %3.0f MeV: S = %.0f, B = %.3g, S/sqrt(B) = %.1f, S/B = %.2e\n", axE->GetBinLowEdge(gE), S, B, S / TMath::Sqrt(B), S / B);
		sig.push_back(S / TMath::Sqrt(B)); bestS = TMath::Max(bestS, sig.back());
		delete t; delete m; delete s;
	}
	for (Int_t e = 1; e <= nE; e++) if (sig[e - 1] > 0.99 * bestS) best = e; // highest threshold within 1 % of the best expected significance
	gE = eBin > 0 ? eBin : best;
	printf("photon threshold used: E_gamma > %.0f MeV; fit %.0f-%.0f MeV, polynomial order %d; %.2f < y_cm < %.2f\n", axE->GetBinLowEdge(gE), gFit[0], gFit[1], gOrder, kYMin, kYMax);

	// ---- line shape of true eta pairs, 0-30 % integrated; data fit with free shift and width scale
	TH1D * tAll = project(fs, "trueEta", all, "tAll", 2);
	const Shape shAll = trueShape(tAll);
	printf("simulation, true eta pairs (0-30%%): core %.0f +- %.0f pairs, peak %.1f MeV, sigma %.1f MeV; tails %.0f %% of the pairs (shift %+.0f MeV, %.1f x wider)\n", shAll.n, shAll.en, shAll.mu, shAll.sigma, 100 * shAll.ft, shAll.dt, shAll.rt);
	TH1D * sAll = project(fe, "same", all, "sAll"), * mAll = project(fe, "mix", all, "mAll");
	const Res rFree = fitEta(sAll, mAll, shAll, 0, 1, kTRUE, "allFree");
	printf("data 0-30%%, free shift and width: N_eta = %.0f +- %.0f, peak %.1f +- %.1f MeV, width scale %.2f +- %.2f, chi2/ndf = %.1f/%d\n", rFree.N, rFree.eN, shAll.mu + rFree.delta, rFree.eDelta, rFree.w, rFree.eW, rFree.chi2, rFree.ndf);
	Res rAll = rFree;
	if (!freeWidth) { // central: simulated width, free shift (two steps: shift from a free fit with w = 1)
		gFixW = kTRUE; rAll = fitEta(sAll, mAll, shAll, rFree.delta, 1, kTRUE, "all"); gFixW = kFALSE;
	}
	printf("data 0-30%%: N_eta = %.0f +- %.0f (%.1f sigma), peak %.1f +- %.1f MeV (shift %+.1f), width scale %.2f +- %.2f, chi2/ndf = %.1f/%d\n",
	       rAll.N, rAll.eN, rAll.N / rAll.eN, shAll.mu + rAll.delta, rAll.eDelta, rAll.delta, rAll.w, rAll.eW, rAll.chi2, rAll.ndf);
	Double_t delta = rAll.delta; const Double_t wScale = rAll.w;
	if (gSystem->Getenv("ETA_SHIFT")) { // fixed peak shift
		delta = atof(gSystem->Getenv("ETA_SHIFT")); rAll = fitEta(sAll, mAll, shAll, delta, wScale, kFALSE, "allFixed");
		printf("shift fixed to %+.1f MeV (ETA_SHIFT): N_eta = %.0f +- %.0f (%.1f sigma), chi2/ndf = %.1f/%d\n", delta, rAll.N, rAll.eN, rAll.N / rAll.eN, rAll.chi2, rAll.ndf);
	}
	// closure: the same fit on the simulation
	{
		TH1D * ss = project(fs, "same", all, "ssAll"), * sm = project(fs, "mix", all, "smAll");
		const Res rs = fitEta(ss, sm, shAll, 0, 1, kFALSE, "simAll");
		printf("simulation closure 0-30%%: fitted %.0f +- %.0f, true %.0f -> %.2f +- %.2f\n", rs.N, rs.eN, shAll.n, rs.N / shAll.n, rs.eN / shAll.n);
	}

	// ---- beta-cut correction at the photon energies of eta pairs: toy decay of generated eta, photons in the calorimeter
	// (polar angle 16-45 deg, both above the threshold); per-photon ratio sim/exp of the tag-and-probe efficiency
	Double_t betaCorr[kCent] = { 1, 1, 1 }, eBeta = 0;
	TH2 * hBE = fy ? (TH2 *) fy->Get("hBetaEff_exp") : nullptr, * hBS = fy ? (TH2 *) fy->Get("hBetaEff_sim") : nullptr;
	if (hBE && hBS && hGen) {
		const Double_t tpE[10] = { 0, 150, 200, 250, 300, 400, 500, 650, 800, 5000 };
		// the simulated efficiencies are statistically limited per centrality: use the centrality-averaged ratio sim/exp per energy bin
		Double_t rE[9], eR[9];
		for (Int_t e = 0; e < 9; e++) {
			Double_t sw = 0, swr = 0;
			for (Int_t c = 1; c <= kCent; c++) {
				const Double_t x = hBE->GetBinContent(e + 2, c), m = hBS->GetBinContent(e + 2, c), em = hBS->GetBinError(e + 2, c), ex = hBE->GetBinError(e + 2, c);
				if (x <= 0 || m <= 0) continue;
				const Double_t r = m / x, er = r * TMath::Sqrt(em * em / (m * m) + ex * ex / (x * x));
				sw += 1 / (er * er); swr += r / (er * er);
			}
			rE[e] = sw > 0 ? swr / sw : 1; eR[e] = sw > 0 ? 1 / TMath::Sqrt(sw) : 0;
		}
		// cluster-size cut: per-photon ratio sim/exp (hSizeEff_exp/sim of yields.root)
		Double_t rS[9], eS[9]; Bool_t haveSize = kFALSE;
		TH2 * hSE = (TH2 *) fy->Get("hSizeEff_exp"), * hSS = (TH2 *) fy->Get("hSizeEff_sim");
		for (Int_t e = 0; e < 9; e++) { rS[e] = 1; eS[e] = 0; }
		if (hSE && hSS) { haveSize = kTRUE;
			for (Int_t e = 0; e < 9; e++) { Double_t sw = 0, swr = 0;
				for (Int_t c = 1; c <= kCent; c++) { const Double_t x = hSE->GetBinContent(e + 2, c), m = hSS->GetBinContent(e + 2, c), em = hSS->GetBinError(e + 2, c), ex = hSE->GetBinError(e + 2, c);
					if (x <= 0 || m <= 0) continue; const Double_t r = m / x, er = r * TMath::Sqrt(em * em / (m * m) + ex * ex / (x * x)); sw += 1 / (er * er); swr += r / (er * er); }
				rS[e] = sw > 0 ? swr / sw : 1; eS[e] = sw > 0 ? 1 / TMath::Sqrt(sw) : 0; } }
		Double_t sumS = 0;
		TRandom3 rnd(1);
		const Double_t thr = axE->GetBinLowEdge(gE), yMid = gSystem->Getenv("MIDRAPIDITY") ? atof(gSystem->Getenv("MIDRAPIDITY")) : 0.822; // y_cm shift (paths.sh)
		TH2D * hG = (TH2D *) hGen->Project3D("yx"); // (pt, y), all centralities
		Double_t sum = 0, sumE2 = 0, n = 0;
		for (Int_t i = 0; i < 400000; i++) {
			Double_t pt, y; hG->GetRandom2(pt, y, &rnd);
			if (y < kYMin || y > kYMax) continue;
			const Double_t mt = TMath::Sqrt(pt * pt + kMEta * kMEta), phi = rnd.Uniform(TMath::TwoPi());
			TLorentzVector p(pt * TMath::Cos(phi), pt * TMath::Sin(phi), mt * TMath::SinH(y + yMid), mt * TMath::CosH(y + yMid));
			const Double_t ct = rnd.Uniform(-1, 1), ph = rnd.Uniform(TMath::TwoPi()), st = TMath::Sqrt(1 - ct * ct);
			TLorentzVector g1(0.5 * kMEta * st * TMath::Cos(ph), 0.5 * kMEta * st * TMath::Sin(ph), 0.5 * kMEta * ct, 0.5 * kMEta), g2(-g1.Px(), -g1.Py(), -g1.Pz(), 0.5 * kMEta);
			g1.Boost(p.BoostVector()); g2.Boost(p.BoostVector());
			const Double_t t1 = g1.Theta() * TMath::RadToDeg(), t2 = g2.Theta() * TMath::RadToDeg();
			if (t1 < 16 || t1 > 45 || t2 < 16 || t2 > 45 || g1.E() < thr || g2.E() < thr) continue;
			Double_t w = 1, e2 = 0, ws = 1;
			for (Double_t e : { g1.E(), g2.E() }) { Int_t b = 0; while (b < 8 && e >= tpE[b + 1]) b++; w *= rE[b] * rS[b]; ws *= rS[b]; e2 += eR[b] * eR[b] / (rE[b] * rE[b]) + eS[b] * eS[b] / (rS[b] * rS[b]); }
			sum += w; sumS += ws; sumE2 += e2; n++;
		}
		if (n > 100) { for (Int_t c = 0; c < kCent; c++) betaCorr[c] = sum / n; eBeta = TMath::Sqrt(sumE2 / n) * sum / n / TMath::Sqrt(2.); }
		if (haveSize) printf("cluster-size cut correction of the eta yield: %.3f (per-photon ratios for E > 300 MeV: %.3f %.3f %.3f %.3f %.3f)\n", sumS / TMath::Max(n, 1.), rS[4], rS[5], rS[6], rS[7], rS[8]);
		printf("beta-cut (and cluster-size) correction of the eta yield (tag and probe, sim/exp per photon, eta decay photons): %.3f +- %.3f (%.0f toy pairs; per-photon ratios for E > 300 MeV: %.3f %.3f %.3f %.3f %.3f)\n",
		       betaCorr[0], eBeta, n, rE[4], rE[5], rE[6], rE[7], rE[8]);
		delete hG;
	}

	// ---- yields: per centrality (pt integrated) and per pt bin (0-30 %)
	TFile * out = TFile::Open(outdir + "/eta" + tag + ".root", "RECREATE");
	TH1D * hMultEta = new TH1D("hEtaMult", ";centBin (3: 0-30%);N_{#eta} per event (4#pi)", 4, 0, 4);
	TH1D * hAccEta  = new TH1D("hEtaAcc", ";centBin (3: 0-30%);N_{#eta} per event in the rapidity range", 4, 0, 4);
	TH1D * hRatio   = new TH1D("hEtaPi0", ";centBin (3: 0-30%);N_{#eta} / N_{#pi^{0}} (4#pi)", 4, 0, 4);
	TH1D * hPt      = new TH1D("hEtaPt", ";p_{t} [MeV/c];d^{2}N/dp_{t}dy [(MeV/c)^{-1}], 0-30%", nPt, axPt->GetXmin(), axPt->GetXmax());
	TH1D * hPeak    = new TH1D("hEtaPeak", ";;peak position [MeV], width scale", 2, 0, 2);
	hPeak->SetBinContent(1, shAll.mu + rAll.delta); hPeak->SetBinError(1, rAll.eDelta); hPeak->SetBinContent(2, rAll.w); hPeak->SetBinError(2, rAll.eW);
	TH1 * hPi0 = fy ? (TH1 *) fy->Get("hMult") : nullptr;
	std::vector<Sel> sels;
	std::vector<TString> peakLines;
	TH1D * hPeakPt[2];
	for (Int_t i = 0; i < 2; i++) hPeakPt[i] = new TH1D(i ? "hEtaPeakPtExp" : "hEtaPeakPtSim", ";p_{t} [MeV/c];#eta peak position [MeV]", nPt, axPt->GetXmin(), axPt->GetXmax());
	for (Int_t c = 0; c < kCent; c++) sels.push_back({ c, c, 1, nPt, Form("%d-%d0%%", 10 * c, c + 1), 0, 0, Form("c%d", c) });
	sels.push_back({ 0, kCent - 1, 1, nPt, "0-30%", 0, 0, "all" });
	for (Int_t ip = 1; ip <= nPt; ip++) sels.push_back({ 0, kCent - 1, ip, ip, Form("0-30%%, %.0f < p_{t} < %.0f MeV/c", axPt->GetBinLowEdge(ip), axPt->GetBinUpEdge(ip)), 0, 0, Form("pt%d", ip) });
	// per centrality and pt bin; 0-30 % per rapidity bin (dN/dy)
	for (Int_t c = 0; c < kCent; c++) for (Int_t ip = 1; ip <= nPt; ip++) sels.push_back({ c, c, ip, ip, Form("%d-%d0%%, %.0f < p_{t} < %.0f MeV/c", 10 * c, c + 1, axPt->GetBinLowEdge(ip), axPt->GetBinUpEdge(ip)), 0, 0, Form("c%d_pt%d", c, ip) });
	for (Int_t iy = gY1; iy <= gY2; iy++) sels.push_back({ 0, kCent - 1, 1, nPt, Form("0-30%%, %.2f < y_{cm} < %.2f", axY->GetBinLowEdge(iy), axY->GetBinUpEdge(iy)), iy, iy, Form("y%d", iy) });
	TH1D * hPtC[kCent];
	for (Int_t c = 0; c < kCent; c++) hPtC[c] = new TH1D(Form("hEtaPt_c%d", c), Form(";p_{t} [MeV/c];d^{2}N/dp_{t}dy [(MeV/c)^{-1}], %d-%d0%%", 10 * c, c + 1), nPt, axPt->GetXmin(), axPt->GetXmax());
	TH1D * hdNdy = new TH1D("hEtadNdy", ";y_{cm};dN/dy, 0-30%", gY2 - gY1 + 1, axY->GetBinLowEdge(gY1), axY->GetBinUpEdge(gY2));
	TCanvas can("can", "", 1700, 1000);
	can.Divide(4, 2);
	TCanvas canPt("canPt", "", 1700, 1000);
	canPt.Divide(4, 2);
	Int_t padC = 0, padP = 0;
	printf("\n%-34s %9s %14s %8s %10s %12s %20s %20s %10s\n", "selection", "true(sim)", "N_eta", "signif.", "chi2/ndf", "acc x eff", "N/evt (y range)", "N/evt (4pi, SMASH)", "SMASH 4pi");
	Int_t id = 0;
	for (auto & s : sels) {
		id++;
		const Bool_t ptBin = s.pt1 == s.pt2, yBin = s.y1 > 0;
		const Double_t yLo = yBin ? axY->GetBinLowEdge(s.y1) : kYMin, yHi = yBin ? axY->GetBinUpEdge(s.y2) : kYMax;
		TH1D * t = project(fs, "trueEta", s, Form("t%d", id), 2);
		Shape sh = trueShape(t, &shAll); // tails as in the integrated shape, core and area of this selection
		if (sh.n < 60) { printf("%-34s too few true pairs in the simulation (%.0f)\n", TString(s.label).ReplaceAll("#", "").ReplaceAll("{", "").ReplaceAll("}", "").Data(), t ? t->Integral() : 0.); continue; }
		TH1D * sm = project(fe, "same", s, Form("s%d", id)), * mx = project(fe, "mix", s, Form("m%d", id));
		const Res r = fitEta(sm, mx, sh, delta, wScale, kFALSE, Form("f%d", id));
		Double_t gen = 0, gen4 = 0, nExp = 0, nSim = 0;
		for (Int_t c = s.c1; c <= s.c2; c++) {
			gen += hGen->Integral(hGen->GetXaxis()->FindBin(axPt->GetBinLowEdge(s.pt1) + 1e-3), hGen->GetXaxis()->FindBin(axPt->GetBinUpEdge(s.pt2) - 1e-3),
			                      hGen->GetYaxis()->FindBin(yLo + 1e-4), hGen->GetYaxis()->FindBin(yHi - 1e-4), c + 1, c + 1);
			gen4 += hGen->Integral(0, hGen->GetNbinsX() + 1, 0, hGen->GetNbinsY() + 1, c + 1, c + 1);
			nExp += hEvE->GetBinContent(c + 1); nSim += hEvS->GetBinContent(c + 1);
		}
		const Double_t eff = sh.n / gen, eEff = sh.en / gen, corr = betaCorr[s.c1];
		const Double_t y = r.N / eff / nExp * corr, ey = r.eN / eff / nExp * corr, eySim = y * eEff / eff;
		// 4pi: generated shape of the centrality classes of the selection (pt-integrated selections only)
		Double_t genAcc = 0;
		for (Int_t c = s.c1; c <= s.c2; c++) genAcc += hGen->Integral(1, hGen->GetNbinsX(), hGen->GetYaxis()->FindBin(yLo + 1e-4), hGen->GetYaxis()->FindBin(yHi - 1e-4), c + 1, c + 1);
		const Double_t f4 = gen4 / gen;
		printf("%-34s %9.0f %7.0f+-%-6.0f %8.1f %6.1f/%-3d %12.3e   %.4f+-%.4f+-%.4f   %.4f+-%.4f+-%.4f %10.4f\n", TString(s.label).ReplaceAll("#", "").ReplaceAll("{", "").ReplaceAll("}", "").Data(),
		       sh.n, r.N, r.eN, r.N / r.eN, r.chi2, r.ndf, eff, y, ey, eySim, ptBin || yBin ? 0. : y * f4, ptBin || yBin ? 0. : ey * f4, ptBin || yBin ? 0. : eySim * f4, gen4 / nSim);
		out->cd();
		if (r.fit) { // same - background and fitted signal of the selection (plots): hEtaSub_<tag>, hEtaSig_<tag>, etaFit_<tag> (N, dN, chi2, ndf, peak, sigma, S/B)
			TH1D * d = (TH1D *) r.ratio->Clone("hEtaSub_" + s.tag), * l = (TH1D *) r.ratio->Clone("hEtaSig_" + s.tag); d->Reset(); l->Reset();
			for (Int_t k = 1; k <= d->GetNbinsX(); k++) { const Double_t x = d->GetBinCenter(k), m = r.mix->GetBinContent(k);
				if (x < gFit[0] || x > gFit[1] || m <= 0) continue;
				const Double_t sig = r.N * shapeFrac(sh, d->GetXaxis()->GetBinLowEdge(k), d->GetXaxis()->GetBinUpEdge(k), r.delta, r.w);
				d->SetBinContent(k, (r.ratio->GetBinContent(k) - r.fit->Eval(x)) * m + sig); d->SetBinError(k, r.ratio->GetBinError(k) * m); l->SetBinContent(k, sig); }
			Double_t sw = 0, bw = 0; const Double_t sg = sh.sigma * r.w, mu = sh.mu + r.delta; // S/B within +- 2 sigma
			for (Int_t k = 1; k <= d->GetNbinsX(); k++) { const Double_t x = d->GetBinCenter(k); if (TMath::Abs(x - mu) > 2 * sg || x < gFit[0] || x > gFit[1]) continue; sw += l->GetBinContent(k); bw += r.fit->Eval(x) * r.mix->GetBinContent(k) - l->GetBinContent(k); }
			TVectorD v(7); v[0] = r.N; v[1] = r.eN; v[2] = r.chi2; v[3] = r.ndf; v[4] = mu; v[5] = sg; v[6] = bw > 0 ? sw / bw : 0;
			d->Write(); l->Write(); v.Write("etaFit_" + s.tag);
		}
		if (yBin) { if (r.ok && r.eN > 0) { hdNdy->SetBinContent(s.y1 - gY1 + 1, y / (yHi - yLo)); hdNdy->SetBinError(s.y1 - gY1 + 1, TMath::Hypot(ey, eySim) / (yHi - yLo)); } continue; }
		if (ptBin && s.c1 == s.c2) { const Double_t dpt = axPt->GetBinWidth(s.pt1), dy = kYMax - kYMin;
			if (r.ok && r.eN > 0) { hPtC[s.c1]->SetBinContent(s.pt1, y / dpt / dy); hPtC[s.c1]->SetBinError(s.pt1, TMath::Hypot(ey, eySim) / dpt / dy); }
			continue; }
		if (!ptBin) {
			const Int_t b = s.c1 == s.c2 ? s.c1 + 1 : 4;
			hMultEta->SetBinContent(b, y * f4); hMultEta->SetBinError(b, TMath::Hypot(ey, eySim) * f4);
			hAccEta->SetBinContent(b, y); hAccEta->SetBinError(b, TMath::Hypot(ey, eySim));
			if (hPi0) {
				Double_t pi0 = 0, ePi0 = 0, nw = 0; // event-weighted pi0 multiplicity of the classes
				for (Int_t c = s.c1; c <= s.c2; c++) { const Double_t w = hEvE->GetBinContent(c + 1); pi0 += w * hPi0->GetBinContent(c + 1); ePi0 += TMath::Power(w * hPi0->GetBinError(c + 1), 2); nw += w; }
				pi0 /= nw; ePi0 = TMath::Sqrt(ePi0) / nw;
				if (pi0 > 0) { hRatio->SetBinContent(b, y * f4 / pi0); hRatio->SetBinError(b, y * f4 / pi0 * TMath::Sqrt(TMath::Power(TMath::Hypot(ey, eySim) / y, 2) + TMath::Power(ePi0 / pi0, 2))); }
			}
			if (padC < 4) { padC++; drawFit(can.cd(padC), can.cd(padC + 4), r, sh, s.label + Form(", E_{#gamma} > %.0f MeV", axE->GetBinLowEdge(gE)), r.N / r.eN); }
		} else {
			const Double_t dpt = axPt->GetBinWidth(s.pt1), dy = kYMax - kYMin;
			if (r.ok && r.eN > 0) { hPt->SetBinContent(s.pt1, y / dpt / dy); hPt->SetBinError(s.pt1, TMath::Hypot(ey, eySim) / dpt / dy); }
			gFixW = kTRUE; const Res rf = fitEta(sm, mx, sh, delta, 1, kTRUE, Form("ff%d", id)); gFixW = kFALSE;
			peakLines.push_back(Form("  %-34s simulation %.1f MeV, data %.1f +- %.1f MeV (shift %+.1f +- %.1f)", TString(s.label).ReplaceAll("#", "").ReplaceAll("{", "").ReplaceAll("}", "").Data(), sh.mu, sh.mu + rf.delta, rf.eDelta, rf.delta, rf.eDelta));
			hPeakPt[0]->SetBinContent(s.pt1, sh.mu); hPeakPt[0]->SetBinError(s.pt1, 1e-3); hPeakPt[1]->SetBinContent(s.pt1, sh.mu + rf.delta); hPeakPt[1]->SetBinError(s.pt1, rf.eDelta);
			if (padP < 4 && s.pt1 <= 4) { padP++; drawFit(canPt.cd(padP), canPt.cd(padP + 4), r, sh, s.label, r.N / r.eN); }
		}
	}
	printf("\npeak position per pt bin (free shift, simulated width):\n"); for (auto & l : peakLines) printf("%s\n", l.Data());
	can.SaveAs(outdir + "/eta_fit" + tag + ".png"); canPt.SaveAs(outdir + "/eta_fit_pt" + tag + ".png");

	// ---- isotropic thermal source at midrapidity (TAPS convention): d2N/dpt dy = C pt mt cosh(y) exp(-mt cosh(y) / T),
	// fitted to the pt spectrum averaged over the rapidity range; its 4pi fraction is the alternative extrapolation
	auto thermal = [](Double_t pt, Double_t y, Double_t T) { const Double_t mt = TMath::Sqrt(pt * pt + kMEta * kMEta); return pt * mt * TMath::CosH(y) * TMath::Exp(-(mt * TMath::CosH(y) - kMEta) / T); };
	TF1 fB("fB", [&](Double_t * x, Double_t * p) { Double_t sum = 0; const Int_t n = 20; for (Int_t i = 0; i < n; i++) sum += thermal(x[0], kYMin + (i + 0.5) * (kYMax - kYMin) / n, p[1]); return p[0] * sum / n; }, 0, 1200, 2);
	fB.SetParameters(1e-9, 100); fB.SetParLimits(1, 30, 300);
	Int_t nPts = 0; for (Int_t b = 1; b <= nPt; b++) if (hPt->GetBinContent(b) > 0 && hPt->GetBinContent(b) > 2 * hPt->GetBinError(b)) nPts++;
	TH1D * hT = new TH1D("hEtaT", ";centBin (3: 0-30%);inverse slope T [MeV] (isotropic thermal source)", 4, 0, 4);
	for (Int_t c = 0; c < kCent; c++) { Int_t np = 0; for (Int_t b = 1; b <= nPt; b++) if (hPtC[c]->GetBinContent(b) > 0 && hPtC[c]->GetBinContent(b) > hPtC[c]->GetBinError(b)) np++;
		if (np < 3) continue; fB.SetParameters(1e-9, 100); TFitResultPtr rc = hPtC[c]->Fit(&fB, "QNSI0");
		if (rc.Get() && rc->IsValid()) { hT->SetBinContent(c + 1, fB.GetParameter(1)); hT->SetBinError(c + 1, fB.GetParError(1)); printf("inverse slope of the eta pt spectrum (%d-%d0%%): T = %.0f +- %.0f MeV (chi2/ndf = %.1f/%d)\n", 10 * c, c + 1, fB.GetParameter(1), fB.GetParError(1), fB.GetChisquare(), fB.GetNDF()); } }
	TH1D * hMultTh = new TH1D("hEtaMultThermal", ";centBin (3: 0-30%);N_{#eta} per event (4#pi, thermal source)", 4, 0, 4);
	if (nPts >= 3) {
		TFitResultPtr rb = hPt->Fit(&fB, "QNSI0");
		if (rb.Get() && rb->IsValid()) {
			const Double_t T = fB.GetParameter(1);
			hT->SetBinContent(4, T); hT->SetBinError(4, fB.GetParError(1));
			auto frac = [&](Double_t Tx) { Double_t in = 0, tot = 0; // fraction of the thermal source in the rapidity range (pt integrated)
				for (Int_t iy = 0; iy < 600; iy++) { const Double_t y = -3 + (iy + 0.5) * 0.01; Double_t v = 0; for (Int_t ip = 0; ip < 300; ip++) v += thermal((ip + 0.5) * 10., y, Tx); tot += v; if (y > kYMin && y < kYMax) in += v; }
				return in / tot; };
			const Double_t fT = frac(T);
			Double_t genIn = 0, genAll = 0;
			for (Int_t c = 1; c <= kCent; c++) { genIn += hGen->Integral(1, hGen->GetNbinsX(), hGen->GetYaxis()->FindBin(kYMin + 1e-4), hGen->GetYaxis()->FindBin(kYMax - 1e-4), c, c); genAll += hGen->Integral(0, hGen->GetNbinsX() + 1, 0, hGen->GetNbinsY() + 1, c, c); }
			printf("\ninverse slope of the eta pt spectrum (0-30%%, isotropic thermal source): T = %.0f +- %.0f MeV (chi2/ndf = %.1f/%d)\n", T, fB.GetParError(1), fB.GetChisquare(), fB.GetNDF());
			printf("fraction of all eta in %.2f < y_cm < %.2f: generated (SMASH) %.3f, thermal source %.3f (T - error: %.3f, T + error: %.3f)\n", kYMin, kYMax, genIn / genAll, fT, frac(T - fB.GetParError(1)), frac(T + fB.GetParError(1)));
			printf("N_eta(4pi) with the thermal source:");
			for (Int_t b = 1; b <= 4; b++) { hMultTh->SetBinContent(b, hAccEta->GetBinContent(b) / fT); hMultTh->SetBinError(b, hAccEta->GetBinError(b) / fT); printf("  %.4f +- %.4f", hMultTh->GetBinContent(b), hMultTh->GetBinError(b)); }
			printf("\n");
		}
	}
	printf("\neta/pi0 (4pi, SMASH shapes):");
	for (Int_t b = 1; b <= 4; b++) printf("  %s %.4f +- %.4f", b < 4 ? Form("%d-%d0%%:", 10 * (b - 1), b) : "0-30%:", hRatio->GetBinContent(b), hRatio->GetBinError(b));
	printf("\n");
	out->cd();
	hMultEta->Write(); hMultTh->Write(); hAccEta->Write(); hRatio->Write(); hPt->Write(); hPeak->Write(); hT->Write(); hPeakPt[0]->Write(); hPeakPt[1]->Write();
	for (Int_t c = 0; c < kCent; c++) hPtC[c]->Write();
	hdNdy->Write();
	printf("eta dN/dy (0-30%%):"); for (Int_t b = 1; b <= hdNdy->GetNbinsX(); b++) printf("  %.2f: %.4f +- %.4f", hdNdy->GetBinCenter(b), hdNdy->GetBinContent(b), hdNdy->GetBinError(b)); printf("\n");
	out->Close();
}
