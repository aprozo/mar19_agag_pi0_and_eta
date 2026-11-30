// pi0 yields from diphoton histograms (thesis 4.7, 5.1). Identical procedure for experiment and simulation.
//   root -l -b -q 'yields.C+("exp_hists.root","sim_hists.root","parameters.conf","outdir")'
// 1. per (pt, y) bin the same-event spectrum is fitted with  N*T(m - shift) (x) Gauss(smear) + k*mixed*(1 + b*(m-135)/100):
//    T = mass distribution of true pi0 pairs in the simulation (core + wings + low-mass tail), per pt bin
//    (SIGNAL_SHAPE 1, 2: Crystal Ball, alpha and n from the true pairs of the pt bin, mean and sigma in place of shift and smearing);
//    mixed = event-mixing template, corrected by the background/mixed ratio of the simulation (BKG_MODEL), with scale
//    and slope free in every bin
// 2. shift and smearing are then fixed to a straight line in pt (per rapidity bin) and the fit is repeated: smooth yields
//    (TEMPLATE_NARROW 1, data: pt bins whose y-integrated core is narrower than the simulated one get the template scaled
//    by sigma_data/sigma_sim and no smearing; 2: the same per (y, pt) bin, data/sim core width of the bin below 1 by > 2 sigma)
// 3. acc x eff = all truth-matched simulated pairs / generated pi0 (BR included); the same fit on
//    the simulated spectra gives the closure of the extraction; times the data-driven exp/sim ratio of the
//    beta-cut efficiency (tag and probe with pi0 photons); d2N/dpt dy per event
// 4. dN/dy and 4pi multiplicity: measured bins extrapolated with the generated (SMASH) shape [default]; the Boltzmann fit
//    in pt and the Gaussian in y give the second estimate (systematic group EXTRAP) and the inverse slope; two-slope Boltzmann fit
//    per rapidity bin for the slopes T1, T2 (hT1, hT2, hFrac2); bias of the one-slope extrapolation on the generated spectrum
//    (hBoltzBias_c, hBoltzBiasMult) and the Boltzmann estimates divided by it (hdNdyBoltzCorr_c, hMultFitCorr)
#include "../common/GlobalParameters.h"
#include "../common/Binning.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TH3F.h"
#include "THn.h"
#include "TF1.h"
#include "TGraphErrors.h"
#include <vector>
#include "TFitResult.h"
#include "TVectorD.h"
#include "TDirectory.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include "Math/PdfFuncMathCore.h"
#include "Math/ProbFuncMathCore.h"
#include <iostream>

const Double_t kMPi0 = 134.977;
Double_t kFitMin = 40, kFitMax = 400;        // signal template + mixed-event template fit
Int_t gBkgPol = 2;                           // order of the polynomial that multiplies the mixed template (1-3)
Bool_t gCB = kFALSE;                         // SIGNAL_SHAPE >= 1: Crystal Ball signal instead of the template
const Double_t kCBFit[2] = { 40, 170 };      // alpha, n fit to the true pairs (no high-mass wing in the Crystal Ball)
Double_t gP1[2] = { -8, 8 }, gP2[2] = { 0, 14 }; // limits of par 1 (template shift / CB mean) and 2 (extra smearing / CB sigma)
const Double_t kRsimPt[4] = { 0, 250, 400, 600 }; // pt ranges of the background/mixed ratio [MeV/c]
TH1 * gMixCorr = nullptr;                    // optional mass-dependent correction of the mixed template (simulation)
const Double_t kMinSignificance = 4;
const Double_t kMinExpTrue = 200;            // true pi0 pairs in the simulated bin needed to quote a yield
const Int_t kMinTrue = 2000;                 // true pairs needed for a signal template

struct Peak { Double_t mean = 135, sigma = 16, k = 1; };

Double_t sidebandNorm(TH1 * same, TH1 * mix, Double_t lo, Double_t hi)
{
	const Int_t b1 = same->FindBin(lo + 1e-3), b2 = same->FindBin(hi - 1e-3);
	const Double_t m = mix->Integral(b1, b2);
	return m > 0 ? same->Integral(b1, b2) / m : 0;
}

// Signal template: mass distribution of true pi0 pairs in the simulation (density per MeV, normalised to ALL true pairs).
// The pi0 peak is a narrow core on broad wings and a low-mass tail (leakage, conversions, cluster overlaps); a function
// with a free width follows the core and gives the wings to the background (20 % loss in the simulation).
const Int_t kNT = 100;         // 4 MeV bins, 0-400 MeV
const Double_t kTBin = 4;
struct Template {
	Double_t d[kNT];
	Bool_t ok = kFALSE, own = kFALSE; // own: made from the true pairs of this pt bin (not borrowed from a neighbour)
	Double_t alpha = 1.2, n = 3;      // Crystal Ball tail (alpha varies with pt: 0.8 at 250, 1.7 at 750 MeV/c)
	void set(TH1D * h) { // h: true pairs, 4 MeV bins from 0
		if (gCB) {
			TF1 f("fCBtrue", "[0]*ROOT::Math::crystalball_function(x, [1], [2], [3], [4])", kCBFit[0], kCBFit[1]);
			f.SetParameters(h->GetMaximum(), 1.2, 3, 15, 135); f.SetParLimits(1, 0.3, 5); f.SetParLimits(2, 1.05, 30);
			if (!Int_t(h->Fit(&f, "QNR0"))) { alpha = f.GetParameter(1); n = f.GetParameter(2); }
		}
		TH1D * c = (TH1D *) h->Clone("tmplSmooth");
		c->Smooth(1);
		const Double_t all = h->Integral(0, h->GetNbinsX() + 1);
		for (Int_t j = 0; j < kNT; j++) d[j] = all > 0 ? c->GetBinContent(j + 1) / all / kTBin : 0;
		ok = own = all >= kMinTrue;
		delete c;
	}
	// width scale w < 1 around the core position: T_w(m) = T(m0 + (m - m0)/w) / w (TEMPLATE_NARROW)
	void narrow(Double_t w) {
		Int_t jm = 25; for (Int_t j = 25; j < 45; j++) if (d[j] > d[jm]) jm = j; // 100-180 MeV
		const Double_t m0 = (jm + 0.5) * kTBin; Double_t o[kNT];
		for (Int_t j = 0; j < kNT; j++) { const Double_t x = (m0 + ((j + 0.5) * kTBin - m0) / w) / kTBin - 0.5; const Int_t i = (Int_t) TMath::Floor(x);
			o[j] = i < 0 || i >= kNT - 1 ? 0 : (d[i] + (x - i) * (d[i + 1] - d[i])) / w; }
		for (Int_t j = 0; j < kNT; j++) d[j] = o[j];
	}
	TH1D * hist(const char * name) const { TH1D * h = new TH1D(name, "", kNT, 0, kNT * kTBin); h->SetDirectory(0); for (Int_t j = 0; j < kNT; j++) h->SetBinContent(j + 1, d[j]); return h; }
};

// Gaussian core of a peak (iterated over mean +- 1.5 sigma)
Bool_t coreWidth(TH1D * h, Double_t & mu, Double_t & s, Double_t * es = nullptr)
{
	TF1 g("gCoreW", "gaus", 60, 220); mu = 135; s = 15;
	for (Int_t i = 0; i < 4; i++) {
		g.SetParameters(h->GetBinContent(h->FindBin(mu)), mu, s);
		if (Int_t(h->Fit(&g, "QN0", "", mu - 1.5 * s, mu + 1.5 * s))) return kFALSE;
		mu = g.GetParameter(1); s = TMath::Abs(g.GetParameter(2)); if (es) *es = g.GetParError(2);
		if (s < 5 || s > 40) return kFALSE;
	}
	return kTRUE;
}

// Fit model of a same-event spectrum:
//   N * T(m - shift) (x) Gauss(smear)  +  k * mixed(m) * C(m) * [1 + b*x + c*x^2 + d*x^3],  x = (m - 135)/100
// par: 0 N (pi0 pairs, all masses), 1 shift [MeV], 2 extra smearing [MeV], 3 k, 4 b, 5 c, 6 d; C: gMixCorr or 1
// Crystal Ball: T(m - shift) (x) Gauss(smear) -> CB(m; mean = par 1, sigma = par 2)
struct Model {
	TH1 * mix = nullptr;
	const Template * t = nullptr;
	Double_t bw = 4;
	mutable Double_t cached = -1, sm[kNT];
	void smear(Double_t s) const {
		if (s < 0.3) { for (Int_t j = 0; j < kNT; j++) sm[j] = t->d[j]; }
		else for (Int_t j = 0; j < kNT; j++) {
			Double_t sum = 0, norm = 0;
			const Int_t r = (Int_t) (4 * s / kTBin) + 1;
			for (Int_t i = TMath::Max(j - r, 0); i <= TMath::Min(j + r, kNT - 1); i++) { const Double_t g = TMath::Gaus((i - j) * kTBin, 0, s); sum += g * t->d[i]; norm += g; }
			sm[j] = norm > 0 ? sum / norm : 0;
		}
		cached = s;
	}
	Double_t crystalBall(Double_t m, Double_t mean, Double_t s) const { // normalised over 0-400 MeV
		const Double_t norm = ROOT::Math::crystalball_cdf(400, t->alpha, t->n, s, mean) - ROOT::Math::crystalball_cdf(0, t->alpha, t->n, s, mean);
		return norm > 0 ? ROOT::Math::crystalball_pdf(m, t->alpha, t->n, s, mean) / norm : 0;
	}
	Double_t signal(Double_t m, Double_t shift, Double_t s) const {
		if (gCB) return crystalBall(m, shift, s);
		if (s != cached) smear(s);
		const Double_t x = (m - shift) / kTBin - 0.5; // bin centres at (j + 0.5) * kTBin
		const Int_t j = (Int_t) TMath::Floor(x);
		if (j < 0 || j >= kNT - 1) return 0;
		return sm[j] + (x - j) * (sm[j + 1] - sm[j]);
	}
	static Double_t bkgShape(Double_t m, const Double_t * p, const TH1 * corr = gMixCorr) {
		const Double_t x = (m - 135.) / 100., c = corr ? corr->Interpolate(m) : 1.;
		return p[3] * c * (1 + x * (p[4] + x * (p[5] + x * p[6])));
	}
	Double_t operator()(Double_t * x, Double_t * p) const {
		const Double_t bkg = mix ? mix->GetBinContent(mix->FindBin(x[0])) * bkgShape(x[0], p) : 0;
		return p[0] * bw * signal(x[0], p[1], p[2]) + bkg;
	}
};

struct FitOut { Bool_t ok = kFALSE; Double_t n = 0, en = 0, shift = 0, eshift = 0, smear = 0, esmear = 0, k = 0, b = 0, c = 0, d = 0, sOverB = 0, fcn = 0, chi2 = 0; Int_t ndf = 0;
	const TH1 * corr = nullptr; // mixed-template correction used in this fit
	Double_t bkg(Double_t m) const { Double_t p[7] = { 0, 0, 0, k, b, c, d }; return Model::bkgShape(m, p, corr); } }; // multiplies mixed(m)

// fixShift > -900, fixSmear >= 0: shape fixed (second pass with values smoothed in pt)
FitOut fitSpectrum(TH1D * same, TH1D * mix, const Template & tmpl, const Peak & ref, Double_t fixShift = -999, Double_t fixSmear = -1)
{
	FitOut o; o.corr = gMixCorr;
	if (!tmpl.ok) return o;
	static Model model;
	model.mix = mix; model.t = &tmpl; model.bw = same->GetBinWidth(1); model.cached = -1;
	static TF1 * f = nullptr;
	if (!f) f = new TF1("fModel", &model, kFitMin, kFitMax, 7);
	f->SetRange(kFitMin, kFitMax);
	const Double_t k0 = sidebandNorm(same, mix, 220, 280);
	const Int_t w1 = same->FindBin(ref.mean - 2 * ref.sigma), w2 = same->FindBin(ref.mean + 2 * ref.sigma);
	const Double_t n0 = same->Integral(w1, w2) - k0 * mix->Integral(w1, w2);
	if (k0 <= 0 || same->Integral(w1, w2) < 30) return o;
	TFitResultPtr r; Int_t nFree = 0;
	for (Int_t attempt = 0; attempt < 3; attempt++) { // start values differ per attempt; the last one uses chi2 instead of likelihood
		f->SetParameters(TMath::Max((1.3 + 0.4 * attempt) * n0, 10.), fixShift > -900 ? fixShift : gCB ? kMPi0 : 0, fixSmear >= 0 ? fixSmear : gCB ? 13 + 3 * attempt : 1 + 2 * attempt, k0, 0, 0);
		f->SetParLimits(0, 0, 15 * TMath::Abs(n0) + 10 * TMath::Sqrt(same->Integral(w1, w2)) + 100);
		if (fixShift > -900) f->FixParameter(1, fixShift); else f->SetParLimits(1, gP1[0], gP1[1]);
		if (fixSmear >= 0) f->FixParameter(2, fixSmear); else f->SetParLimits(2, gP2[0], gP2[1]);
		f->SetParLimits(3, 0.7 * k0, 1.3 * k0);
		f->SetParLimits(4, -0.6, 0.6);
		if (gBkgPol >= 2) f->SetParLimits(5, -0.3, 0.3); else f->FixParameter(5, 0);
		if (gBkgPol >= 3) { f->SetParameter(6, 0); f->SetParLimits(6, -0.3, 0.3); } else f->FixParameter(6, 0);
		{ // step sizes: the function is static, so without this they would be the errors of the previous fit
			const Double_t e[7] = { 0.1 * TMath::Abs(n0) + 10, 0.5, 0.5, 0.01 * k0, 0.01, 0.01, 0.01 };
			f->SetParErrors(e);
		}
		r = same->Fit(f, attempt < 2 ? "QNRS0WL" : "QNRS0"); // weighted likelihood: same-event counts carry the photon weights
		nFree = f->GetNumberFreeParameters();
		f->ReleaseParameter(1); f->ReleaseParameter(2); f->ReleaseParameter(5); f->ReleaseParameter(6);
		if (r.Get() && r->IsValid() && f->GetParError(0) > 0) break;
	}
	if (!(r.Get() && r->IsValid()) || f->GetParError(0) <= 0) return o;
	o.ok = kTRUE;
	o.n = f->GetParameter(0); o.en = f->GetParError(0);
	o.shift = f->GetParameter(1); o.eshift = f->GetParError(1); o.smear = f->GetParameter(2); o.esmear = f->GetParError(2);
	o.k = f->GetParameter(3); o.b = f->GetParameter(4); o.c = f->GetParameter(5); o.d = f->GetParameter(6); o.fcn = r->MinFcnValue();
	for (Int_t b = same->FindBin(kFitMin + 1e-3); b <= same->FindBin(kFitMax - 1e-3); b++) { // Pearson chi2 of the fit range
		const Double_t e = same->GetBinError(b);
		if (e > 0) { o.chi2 += TMath::Power((same->GetBinContent(b) - f->Eval(same->GetBinCenter(b))) / e, 2); o.ndf++; }
	}
	o.ndf -= nFree;
	Double_t bsum = 0, ssum = 0;
	for (Int_t b = w1; b <= w2; b++) { bsum += mix->GetBinContent(b) * o.bkg(mix->GetBinCenter(b)); ssum += o.n * model.bw * model.signal(mix->GetBinCenter(b), o.shift, o.smear); }
	o.sOverB = bsum > 0 ? ssum / bsum : 0;
	return o;
}

// signal curve of a fit result, for drawing
TF1 * signalCurve(const char * name, const Template & tmpl, const FitOut & o, Double_t bw)
{
	Model * m = new Model; m->t = &tmpl; m->bw = bw;
	TF1 * f = new TF1(name, [m](Double_t * x, Double_t * p) { return p[0] * m->bw * m->signal(x[0], p[1], p[2]); }, 10, 390, 3);
	f->SetParameters(o.n, o.shift, o.smear); f->SetLineColor(kRed); f->SetNpx(300);
	return f;
}

struct Sample {
	TString name;
	TFile * file;
	TH1D * hEvents;
	Peak peak[kCent];
	TH2D * hRaw[kCent], * hMean[kCent], * hSigma[kCent], * hSB[kCent], * hChi2[kCent];
	TFile * simFile = nullptr; // simulation histograms (true-pair templates of the data: TEMPLATE_Y, TEMPLATE_NARROW 2)
	TH2D * hTrue[kCent];   // simulation: all true pi0 pairs (efficiency numerator)
	TH2D ** hTrueSim = nullptr; // true pairs of the simulation, used by both samples to decide which bins are measurable
	TH1D * hSigInt[kCent];
	Template tInt[kCent], tPt[kCent][kPtBins]; // signal templates: integrated, and per pt bin (rapidity-integrated)
	TH1D * mixCorr[kCent] = { nullptr, nullptr, nullptr }; // background/mixed ratio of the simulation (BKG_MODEL 0)
	TH1D * mixCorrPt[kCent][4] = {};                        // same in pt ranges (RSIM_PT): the low-mass correlation falls with pt
};

// Background/mixed ratio of the simulation as a smooth function of mass: 4th-order polynomial over 24-400 MeV
// (the 20 MeV bins scatter by 0.1-0.3 %); 1 above 400 MeV and where the fit fails
void smoothRatio(TH1D * h)
{
	for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) <= 0 || h->GetBinCenter(b) > 400) { h->SetBinContent(b, 1.); h->SetBinError(b, 0.); }
	TF1 f("fRsim", "pol4", 24, 400);
	if (Int_t(h->Fit(&f, "QN0", "", 24, 400))) return;
	for (Int_t b = 1; b <= h->GetNbinsX(); b++) { const Double_t m = h->GetBinCenter(b); if (m > 24 && m < 400) h->SetBinContent(b, f.Eval(m)); }
}

// Signal templates per centrality and pt bin from the true pairs of the simulation (rapidity-integrated;
// pt bins with too few true pairs take the nearest good one)
void templates(Sample & sim, Sample & exp, const GlobalParameters & par)
{
	const Int_t rPt = kPtBins / par.N_PT_BINS, rY = kYBins / par.N_Y_BINS;
	static TH2D * expected[kCent];
	sim.hTrueSim = exp.hTrueSim = expected;
	for (Int_t c = 0; c < kCent; c++) {
		TH3F * truth = (TH3F *) sim.file->Get(Form("true_c%d", c));
		expected[c] = new TH2D(Form("hExpectedTrue_c%d", c), ";y_{cm};p_{t} [MeV/c]", par.N_Y_BINS, kYMin, kYMax, par.N_PT_BINS, kPtMin, kPtMax);
		expected[c]->SetDirectory(0);
		for (Int_t iy = 0; iy < par.N_Y_BINS; iy++) for (Int_t ipt = 0; ipt < par.N_PT_BINS; ipt++)
			expected[c]->SetBinContent(iy + 1, ipt + 1, truth->Integral(0, truth->GetNbinsX() + 1, ipt * rPt + 1, (ipt + 1) * rPt, iy * rY + 1, (iy + 1) * rY));
		TH1D * all = truth->ProjectionX("tall");
		sim.tInt[c].set(all); exp.tInt[c] = sim.tInt[c];
		{ // mixed-event background does not reproduce the same-event background by ~0.7 % below 220 MeV (simulation truth):
		  // R(m) = (same - true pi0 pairs)/mixed, normalised at 220-400 MeV, 20 MeV bins
			TH1D * rs = ((TH3F *) sim.file->Get(Form("same_c%d", c)))->ProjectionX(Form("rs%d", c));
			TH1D * rm = ((TH3F *) sim.file->Get(Form("mix_c%d", c)))->ProjectionX(Form("rm%d", c));
			rs->Add(all, -1); rs->Rebin(5); rm->Rebin(5);
			const Double_t kn = rs->Integral(rs->FindBin(221.), rs->FindBin(399.)) / rm->Integral(rm->FindBin(221.), rm->FindBin(399.));
			rs->Divide(rm); rs->Scale(1. / kn); rs->SetDirectory(0); rs->SetName(Form("hMixCorr_c%d", c));
			smoothRatio(rs);
			sim.mixCorr[c] = exp.mixCorr[c] = rs;
			if (par.RSIM_PT) for (Int_t r = 0; r < 4; r++) { // pt ranges [0,250), [250,400), [400,600), [600,...) MeV/c
				TH3F * hS = (TH3F *) sim.file->Get(Form("same_c%d", c)), * hM = (TH3F *) sim.file->Get(Form("mix_c%d", c));
				const Int_t b1 = hS->GetYaxis()->FindBin(kRsimPt[r] + 1e-3), b2 = r < 3 ? hS->GetYaxis()->FindBin(kRsimPt[r + 1] - 1e-3) : hS->GetNbinsY() + 1;
				TH1D * ps = hS->ProjectionX(Form("rsp%d%d", c, r), b1, b2), * pm = hM->ProjectionX(Form("rmp%d%d", c, r), b1, b2), * pt = truth->ProjectionX(Form("rtp%d%d", c, r), b1, b2);
				ps->Add(pt, -1); ps->Rebin(5); pm->Rebin(5);
				const Double_t im = pm->Integral(pm->FindBin(221.), pm->FindBin(399.));
				if (im < 1e4) { delete ps; delete pm; delete pt; continue; }  // too few pairs: pt-integrated ratio
				ps->Scale(im / ps->Integral(ps->FindBin(221.), ps->FindBin(399.))); ps->Divide(pm); ps->SetDirectory(0); ps->SetName(Form("hMixCorr_c%d_pt%d", c, r));
				smoothRatio(ps);
				sim.mixCorrPt[c][r] = exp.mixCorrPt[c][r] = ps; delete pm; delete pt;
				printf("background/mixed (simulation), cent %d, pt range %d:", c, r);
				for (Int_t b = 2; b <= 12; b += 2) printf(" %.0f:%.4f", ps->GetBinCenter(b), ps->GetBinContent(b));
				printf("\n");
			}
			printf("background/mixed (simulation), cent %d:", c);
			for (Int_t b = 2; b <= 12; b += 2) printf(" %.0f:%.4f", rs->GetBinCenter(b), rs->GetBinContent(b));
			printf("\n");
			delete rm;
		}
		delete all;
		Int_t nOk = 0;
		for (Int_t ipt = 0; ipt < par.N_PT_BINS; ipt++) {
			TH1D * t = truth->ProjectionX("tpt", ipt * rPt + 1, (ipt + 1) * rPt, 1, kYBins);
			sim.tPt[c][ipt].set(t);
			if (sim.tPt[c][ipt].ok) nOk++;
			delete t;
		}
		for (Int_t ipt = 0; ipt < par.N_PT_BINS; ipt++) if (!sim.tPt[c][ipt].ok) {
			for (Int_t d = 1; d < par.N_PT_BINS; d++) {
				if (ipt - d >= 0 && sim.tPt[c][ipt - d].own) { sim.tPt[c][ipt] = sim.tPt[c][ipt - d]; sim.tPt[c][ipt].own = kFALSE; break; }
				if (ipt + d < par.N_PT_BINS && sim.tPt[c][ipt + d].own) { sim.tPt[c][ipt] = sim.tPt[c][ipt + d]; sim.tPt[c][ipt].own = kFALSE; break; }
			}
		}
		for (Int_t ipt = 0; ipt < par.N_PT_BINS; ipt++) exp.tPt[c][ipt] = sim.tPt[c][ipt];
		printf("signal templates, cent %d: %d of %d pt bins with their own template\n", c, nOk, par.N_PT_BINS);
		if (gCB) { printf("Crystal Ball, cent %d, alpha/n vs pt:", c); for (Int_t ipt = 3; ipt < 17; ipt++) printf(" %.0f:%.2f/%.1f", kPtMin + (ipt + 0.5) * (kPtMax - kPtMin) / par.N_PT_BINS, sim.tPt[c][ipt].alpha, sim.tPt[c][ipt].n); printf("\n"); }
	}
}

// (y, pt) raw yields of one sample
void extract(Sample & s, const GlobalParameters & par, const TString & outdir, TFile * out)
{
	const Int_t rPt = kPtBins / par.N_PT_BINS, rY = kYBins / par.N_Y_BINS, nPt = par.N_PT_BINS;
	s.hEvents = (TH1D *) s.file->Get("hEvents");
	TCanvas can("can", "", 1200, 900);
	const TString pdf = outdir + "/" + s.name + "_peaks.pdf";
	can.SaveAs(pdf + "[");
	TLatex tex; tex.SetNDC(); tex.SetTextSize(0.06);
	out->cd();
	for (Int_t c = 0; c < kCent; c++) {
		// background model: 0 mixed*R_sim*pol1, 1 mixed*pol1 (FIT_MIN-290 MeV), 2 mixed*pol2 (FIT_MIN-400 MeV)
		gMixCorr = par.BKG_MODEL == 0 ? s.mixCorr[c] : nullptr;
		gBkgPol = par.BKG_POL > 0 ? TMath::Min(par.BKG_POL, 3) : par.BKG_MODEL == 2 ? 2 : 1;
		kFitMin = par.BKG_MODEL == 2 ? 40 : 70; kFitMax = par.BKG_MODEL == 2 ? 400 : 290;
		if (par.FIT_MIN > 0) kFitMin = par.FIT_MIN;
		if (gCB) { gP1[0] = 115; gP1[1] = 155; gP2[0] = 6; gP2[1] = 30; } // CB mean, sigma [MeV]
		TH3F * same = (TH3F *) s.file->Get(Form("same_c%d", c));
		TH3F * mix  = (TH3F *) s.file->Get(Form("mix_c%d", c));
		TH3F * truth = (TH3F *) s.file->Get(Form("true_c%d", c));       // simulation: pairs from the same pi0
		TH3F * sameNoW = (TH3F *) s.file->Get(Form("sameNoW_c%d", c)), * mixNoW = (TH3F *) s.file->Get(Form("mixNoW_c%d", c));
		TH1D * sAll = same->ProjectionX(Form("%s_sameInt_c%d", s.name.Data(), c), 0, -1, 0, -1, "e");
		TH1D * mAll = mix->ProjectionX(Form("%s_mixInt_c%d", s.name.Data(), c), 0, -1, 0, -1, "e");
		Peak & pk = s.peak[c];
		out->cd();
		// integrated spectrum
		Peak start;
		FitOut fi = fitSpectrum(sAll, mAll, s.tInt[c], start);
		if (!fi.ok) { fi.k = sidebandNorm(sAll, mAll, par.NORM_MIN, par.NORM_MAX); std::cout << "WARNING: integrated fit failed for " << s.name << " cent " << c << std::endl; }
		pk.k = fi.k;
		s.hSigInt[c] = (TH1D *) sAll->Clone(Form("%s_sigInt_c%d", s.name.Data(), c));
		TH1D * bAll = (TH1D *) mAll->Clone(Form("%s_bkgInt_c%d", s.name.Data(), c)); // fitted background
		for (Int_t b = 1; b <= bAll->GetNbinsX(); b++) { const Double_t w = fi.ok ? fi.bkg(bAll->GetBinCenter(b)) : fi.k; bAll->SetBinContent(b, w * mAll->GetBinContent(b)); bAll->SetBinError(b, w * mAll->GetBinError(b)); }
		s.hSigInt[c]->Add(bAll, -1);
		{ // position and width of the core (for windows of the tag-and-probe and flow analyses)
			TF1 g("gCore", "gaus", 100, 170);
			g.SetParameters(s.hSigInt[c]->GetBinContent(s.hSigInt[c]->FindBin(135.)), 135, 16);
			if (!Int_t(s.hSigInt[c]->Fit(&g, "QN", "", 115, 155))) { pk.mean = g.GetParameter(1); pk.sigma = TMath::Abs(g.GetParameter(2)); }
		}
		printf("%s cent %d: core %.2f MeV, sigma %.2f MeV; template shift %.2f +- %.2f, extra smearing %.2f +- %.2f MeV, mixed norm %.5f, slope %.3f, N = %.0f +- %.0f\n",
		       s.name.Data(), c, pk.mean, pk.sigma, fi.shift, fi.eshift, fi.smear, fi.esmear, fi.k, fi.b, fi.n, fi.en);
		can.Clear(); can.Divide(2, 1);
		can.cd(1); sAll->GetXaxis()->SetRangeUser(0, 400); sAll->Draw("e"); bAll->SetLineColor(kGreen + 2); bAll->Draw("hist same");
		can.cd(2); s.hSigInt[c]->GetXaxis()->SetRangeUser(0, 400); s.hSigInt[c]->Draw("e");
		TF1 * fInt = fi.ok ? signalCurve(Form("%s_fitInt_c%d", s.name.Data(), c), s.tInt[c], fi, sAll->GetBinWidth(1)) : nullptr;
		if (fInt) fInt->Draw("same");
		tex.DrawLatex(0.5, 0.85, Form("%s %d0-%d0%%: #mu=%.1f #sigma=%.1f", s.name.Data(), c, c + 1, pk.mean, pk.sigma));
		can.SaveAs(pdf);
		s.hSigInt[c]->Write(); sAll->Write(); bAll->Write(Form("%s_mixInt_c%d", s.name.Data(), c));
		if (fi.ok) { TVectorD v(5); v[0] = fi.n; v[1] = fi.en; v[2] = fi.chi2; v[3] = fi.ndf; v[4] = fi.sOverB; v.Write(Form("%s_fitIntPar_c%d", s.name.Data(), c)); } // N, dN, chi2, ndf, S/B
		if (fInt) { TH1D * hc = (TH1D *) s.hSigInt[c]->Clone(Form("%s_fitInt_c%d", s.name.Data(), c)); hc->Reset(); for (Int_t b = 1; b <= hc->GetNbinsX(); b++) hc->SetBinContent(b, fInt->Eval(hc->GetBinCenter(b))); hc->Write(); }

		const TString tag = Form("%s_c%d", s.name.Data(), c);
		s.hRaw[c]   = new TH2D("hRaw_" + tag, ";y_{cm};p_{t} [MeV/c]", par.N_Y_BINS, kYMin, kYMax, nPt, kPtMin, kPtMax);
		s.hMean[c]  = (TH2D *) s.hRaw[c]->Clone("hShift_" + tag);
		s.hSigma[c] = (TH2D *) s.hRaw[c]->Clone("hSmear_" + tag);
		s.hSB[c]    = (TH2D *) s.hRaw[c]->Clone("hSB_" + tag);
		s.hTrue[c]  = (TH2D *) s.hRaw[c]->Clone("hTrue_" + tag);
		s.hChi2[c]  = (TH2D *) s.hRaw[c]->Clone("hChi2ndf_" + tag);
		// sums over the used bins: same - background, fitted signal, background (residuals of the extraction)
		TH1D * hSub = new TH1D("hSubSum_" + tag, ";M_{#gamma#gamma} [MeV/c^{2}];same - background", 100, 0, 400), * hSig = (TH1D *) hSub->Clone("hSigSum_" + tag), * hBkg = (TH1D *) hSub->Clone("hBkgSum_" + tag);
		Double_t sumS = 0, sumTrue = 0; Int_t nUsable = 0, nFailed = 0;
		auto useRsim = [&](Double_t pt) { // pt-dependent background/mixed ratio of the simulation (BKG_MODEL 0, RSIM_PT)
			if (par.BKG_MODEL != 0) return;
			const Int_t r = pt < kRsimPt[1] ? 0 : pt < kRsimPt[2] ? 1 : pt < kRsimPt[3] ? 2 : 3;
			gMixCorr = s.mixCorrPt[c][r] ? s.mixCorrPt[c][r] : s.mixCorr[c];
		};
		// pass 1: shift and smearing of the template free, rapidity-integrated spectrum of every pt bin;
		// then a straight line in pt, used in all rapidity bins (pass 2), so that the yields do not jump with them
		TGraphErrors gSh, gSm;
		std::vector<FitOut> f1(nPt); // pass 1 per pt bin (Crystal Ball: used directly, its mean is not linear in pt)
		// TEMPLATE_NARROW (data): where the y-integrated data core is narrower than the simulated one, template x sigma_data/sigma_sim, no smearing
		std::vector<Template> tUse(s.tPt[c], s.tPt[c] + nPt); std::vector<Double_t> wNarrow(nPt, 1.);
		for (Int_t ipt = 0; ipt < nPt; ipt++) {
			TH1D * a = same->ProjectionX("hsAllY", ipt * rPt + 1, (ipt + 1) * rPt, 1, kYBins, "e"), * m = mix->ProjectionX("hmAllY", ipt * rPt + 1, (ipt + 1) * rPt, 1, kYBins, "e");
			const Double_t pt = kPtMin + (ipt + 0.5) * (kPtMax - kPtMin) / nPt;
			useRsim(pt);
			FitOut t = fitSpectrum(a, m, s.tPt[c][ipt], pk, -999, -1);
			if (par.TEMPLATE_NARROW == 1 && !gCB && s.name == "exp" && t.ok && s.tPt[c][ipt].own && pt >= par.PT_MIN) {
				TH1D * sub = (TH1D *) a->Clone("hNarrowSub"), * ht = s.tPt[c][ipt].hist("hNarrowT");
				for (Int_t k = 1; k <= sub->GetNbinsX(); k++) sub->SetBinContent(k, a->GetBinContent(k) - m->GetBinContent(k) * t.bkg(a->GetBinCenter(k)));
				Double_t muD, sD, muS, sS;
				if (coreWidth(sub, muD, sD) && coreWidth(ht, muS, sS) && sD < sS) {
					tUse[ipt].narrow(sD / sS); wNarrow[ipt] = sD / sS;
					const FitOut tn = fitSpectrum(a, m, tUse[ipt], pk, -999, 0);
					printf("%s cent %d pt %.0f: core sigma data %.2f / sim %.2f -> template x %.3f; shift %.2f -> %.2f MeV, N %.0f -> %.0f\n", s.name.Data(), c, pt, sD, sS, sD / sS, t.shift, tn.shift, t.n, tn.n);
					if (tn.ok) { t = tn; t.esmear = 0; } else { tUse[ipt] = s.tPt[c][ipt]; wNarrow[ipt] = 1; }
				}
				delete sub; delete ht;
			}
			// only bins that are used (pt >= PT_MIN): the unused low-pt bins pulled the smearing line in 0-10 % (8 MeV at 175 MeV/c against 1-5 MeV in the used bins)
			const Bool_t narrowed = wNarrow[ipt] < 1;
			if (pt >= par.PT_MIN && t.ok && s.tPt[c][ipt].own && t.n > 10 * t.en && t.eshift > 0 && (t.esmear > 0 || narrowed) && t.shift > gP1[0] + 0.5 && t.shift < gP1[1] - 0.5 && t.smear < gP2[1] - 0.5) {
				gSh.SetPoint(gSh.GetN(), pt, t.shift); gSh.SetPointError(gSh.GetN() - 1, 0, t.eshift);
				if (!narrowed) { gSm.SetPoint(gSm.GetN(), pt, t.smear); gSm.SetPointError(gSm.GetN() - 1, 0, TMath::Max(t.esmear, 0.3)); }
				f1[ipt] = t;
			}
			delete a; delete m;
		}
		// simulation (template = its own true pairs, extra smearing ~0): constant smearing; a line was unstable (20-30 %: 0.5 or 6 MeV at 700 MeV/c)
		TF1 fSh("fSh", "pol1", kPtMin, kPtMax), fSm("fSm", s.name == "sim" ? "pol0" : "pol1", kPtMin, kPtMax);
		const Bool_t smooth = gSh.GetN() >= 4 && !Int_t(gSh.Fit(&fSh, "QN")) && (gSm.GetN() == 0 ? (fSm.SetParameters(0., 0.), kTRUE) : !Int_t(gSm.Fit(&fSm, "QN")));
		if (smooth) { printf("%s cent %d: template shift vs pt:", s.name.Data(), c); for (Int_t i = 0; i < gSh.GetN(); i++) printf(" %.0f:%.1f", gSh.GetX()[i], gSh.GetY()[i]);
			printf(" -> %.2f at 200, %.2f at 700 MeV/c; smearing %.1f at 200, %.1f at 700\n", fSh.Eval(200), fSh.Eval(700), fSm.Eval(200), fSm.Eval(700)); }
		if (par.TEMPLATE_NARROW && s.name == "exp") { TH1D * hw = new TH1D(Form("hNarrow_c%d", c), ";p_{t} [MeV/c];template width scale", nPt, kPtMin, kPtMax);
			for (Int_t ipt = 0; ipt < nPt; ipt++) hw->SetBinContent(ipt + 1, wNarrow[ipt]); out->cd(); hw->Write(); }
		for (Int_t iy = 0; iy < par.N_Y_BINS; iy++) {
			std::vector<TH1D *> hs(nPt), hm(nPt);
			std::vector<FitOut> fo(nPt);
			for (Int_t ipt = 0; ipt < nPt; ipt++) {
				hs[ipt] = same->ProjectionX(Form("hs%d", ipt), ipt * rPt + 1, (ipt + 1) * rPt, iy * rY + 1, (iy + 1) * rY, "e");
				hm[ipt] = mix->ProjectionX(Form("hm%d", ipt), ipt * rPt + 1, (ipt + 1) * rPt, iy * rY + 1, (iy + 1) * rY, "e");
			}
			const Double_t ptLo = smooth ? gSh.GetX()[0] : 0, ptHi = smooth ? gSh.GetX()[gSh.GetN() - 1] : 0;
			std::vector<Template> tUseY = tUse; // TEMPLATE_Y: true-pair template of this rapidity bin (widened by up to two bins on each side to 3000 pairs)
			if (par.TEMPLATE_Y) { TFile * tf = s.name == "exp" ? s.simFile : s.file; TH3F * tr = tf ? (TH3F *) tf->Get(Form("true_c%d", c)) : nullptr;
				for (Int_t ipt = 0; tr && ipt < nPt; ipt++) for (Int_t w = 0; w <= 2; w++) {
					const Int_t y1 = TMath::Max(1, iy * rY + 1 - w * rY), y2 = TMath::Min(tr->GetNbinsZ(), (iy + 1) * rY + w * rY);
					TH1D * h = tr->ProjectionX("hTY", ipt * rPt + 1, (ipt + 1) * rPt, y1, y2);
					if (h->Integral() >= 3000) { Template t; t.set(h); t.ok = kTRUE; t.alpha = tUse[ipt].alpha; t.n = tUse[ipt].n; if (wNarrow[ipt] < 1) t.narrow(wNarrow[ipt]); tUseY[ipt] = t; delete h; break; }
					delete h; } }
			std::vector<Template> tUse = tUseY; // shadows the rapidity-integrated templates in this bin
			std::vector<Template> tY = tUse; // TEMPLATE_NARROW 2: narrowed per (y, pt) bin
			can.Clear(); can.Divide(6, 4, 0, 0);
			for (Int_t ipt = 0; ipt < nPt; ipt++) {
				const Double_t pt = kPtMin + (ipt + 0.5) * (kPtMax - kPtMin) / nPt;
				useRsim(pt);
				if (gCB && f1[ipt].ok) fo[ipt] = fitSpectrum(hs[ipt], hm[ipt], tUse[ipt], pk, f1[ipt].shift, f1[ipt].smear);
				else if (smooth) {
					const Double_t x = TMath::Min(TMath::Max(pt, ptLo), ptHi); // constant outside the fitted pt range
					fo[ipt] = fitSpectrum(hs[ipt], hm[ipt], tUse[ipt], pk, TMath::Min(TMath::Max(fSh.Eval(x), gP1[0]), gP1[1]), wNarrow[ipt] < 1 ? 0. : TMath::Min(TMath::Max(fSm.Eval(x), gP2[0]), gP2[1]));
				} else if (fi.ok) fo[ipt] = fitSpectrum(hs[ipt], hm[ipt], tUse[ipt], pk, fi.shift, fi.smear); // too few bins: integrated values
				TH3F * trueSim = par.TEMPLATE_NARROW == 2 && s.name == "exp" && s.simFile ? (TH3F *) s.simFile->Get(Form("true_c%d", c)) : nullptr;
				if (trueSim && !gCB && fo[ipt].ok && pt >= par.PT_MIN && s.tPt[c][ipt].own) { // data/sim core width of this (y, pt) bin, narrowed if below 1 by > 2 sigma
					TH1D * sub = (TH1D *) hs[ipt]->Clone("hNarrowSub"), * ts = trueSim->ProjectionX("hNarrowTrue", ipt * rPt + 1, (ipt + 1) * rPt, iy * rY + 1, (iy + 1) * rY);
					for (Int_t k = 1; k <= sub->GetNbinsX(); k++) sub->SetBinContent(k, hs[ipt]->GetBinContent(k) - hm[ipt]->GetBinContent(k) * fo[ipt].bkg(sub->GetBinCenter(k)));
					Double_t muD, sD, eD, muS, sS, eS;
					if (ts->Integral() > 500 && coreWidth(sub, muD, sD, &eD) && coreWidth(ts, muS, sS, &eS)) {
						const Double_t r = sD / sS, er = r * TMath::Hypot(eD / sD, eS / sS);
						if (r < 1 - 2 * er) { tY[ipt].narrow(r); const FitOut tn = fitSpectrum(hs[ipt], hm[ipt], tY[ipt], pk, fo[ipt].shift, 0);
							printf("%s cent %d y %d pt %.0f: core sigma data/sim %.3f +- %.3f -> N %.0f -> %.0f\n", s.name.Data(), c, iy, pt, r, er, fo[ipt].n, tn.n);
							if (tn.ok) fo[ipt] = tn; else tY[ipt] = tUse[ipt]; }
					}
					delete sub; delete ts;
				}
				const FitOut & o = fo[ipt];
				// accept on expected statistics only: selecting on the measured significance biases low-statistics bins upward
				const Double_t expTrue = s.hTrueSim ? s.hTrueSim[c]->GetBinContent(iy + 1, ipt + 1) : 0;
				const Bool_t good = o.ok && expTrue >= kMinExpTrue && s.tPt[c][ipt].own && kPtMin + ipt * (kPtMax - kPtMin) / nPt >= par.PT_MIN - 1e-3; // borrowed templates do not close (low pt)
				if (expTrue >= kMinExpTrue && s.tPt[c][ipt].own && pt >= par.PT_MIN) { nUsable++; if (!o.ok) nFailed++; }
				if (good) {
					s.hChi2[c]->SetBinContent(iy + 1, ipt + 1, o.ndf > 0 ? o.chi2 / o.ndf : 0);
					Model sm; sm.t = &tY[ipt];
					for (Int_t b = 1; b <= 100; b++) {
						const Double_t m = hSub->GetBinCenter(b), bk = hm[ipt]->GetBinContent(hm[ipt]->FindBin(m)) * o.bkg(m);
						const Int_t bs = hs[ipt]->FindBin(m);
						hSub->SetBinContent(b, hSub->GetBinContent(b) + hs[ipt]->GetBinContent(bs) - bk); hSub->SetBinError(b, TMath::Hypot(hSub->GetBinError(b), hs[ipt]->GetBinError(bs)));
						hBkg->AddBinContent(b, bk);
						hSig->AddBinContent(b, o.n * hs[ipt]->GetBinWidth(1) * sm.signal(m, o.shift, o.smear));
					}
					s.hRaw[c]->SetBinContent(iy + 1, ipt + 1, o.n); s.hRaw[c]->SetBinError(iy + 1, ipt + 1, o.en);
					s.hMean[c]->SetBinContent(iy + 1, ipt + 1, o.shift); s.hSigma[c]->SetBinContent(iy + 1, ipt + 1, o.smear);
					s.hSB[c]->SetBinContent(iy + 1, ipt + 1, o.sOverB);
				}
				if (truth) { // all true pairs of the bin: efficiency numerator and closure of the extraction
					const Double_t n = truth->Integral(0, truth->GetNbinsX() + 1, ipt * rPt + 1, (ipt + 1) * rPt, iy * rY + 1, (iy + 1) * rY);
					if (n >= 50) {
						s.hTrue[c]->SetBinContent(iy + 1, ipt + 1, n); s.hTrue[c]->SetBinError(iy + 1, ipt + 1, TMath::Sqrt(n));
						if (good) { sumS += o.n; sumTrue += n; }
					}
				}
				if (o.ok) { // fit of the bin: fits/<sample>_c<c>_y<iy>_p<ipt>
					TDirectory * d = out->GetDirectory("fits") ? out->GetDirectory("fits") : out->mkdir("fits");
					d = d->mkdir(Form("%s_c%d_y%d_p%d", s.name.Data(), c, iy, ipt)); d->cd();
					Model sm; sm.t = &tY[ipt];
					const Double_t bw = hs[ipt]->GetBinWidth(1);
					TH1D * hb = (TH1D *) hs[ipt]->Clone("hBkg"), * ht = (TH1D *) hs[ipt]->Clone("hFit"), * hf = new TH1D("hSig", ";M_{#gamma#gamma} [MeV/c^{2}];fitted signal per bin", 400, 0, 400);
					hb->Reset(); ht->Reset();
					for (Int_t b = 1; b <= hb->GetNbinsX(); b++) { const Double_t m = hb->GetBinCenter(b), bk = hm[ipt]->GetBinContent(b) * o.bkg(m);
						hb->SetBinContent(b, bk); ht->SetBinContent(b, bk + o.n * bw * sm.signal(m, o.shift, o.smear)); }
					for (Int_t b = 1; b <= 400; b++) hf->SetBinContent(b, o.n * bw * sm.signal(hf->GetBinCenter(b), o.shift, o.smear));
					hs[ipt]->Write("hSame"); hb->Write(); ht->Write(); hf->Write();
					TVectorD v(9); v[0] = o.n; v[1] = o.en; v[2] = o.chi2; v[3] = o.ndf; v[4] = o.sOverB; v[5] = good; v[6] = o.shift; v[7] = o.smear; v[8] = 0; // v[8]: unused (layout kept)
					v.Write("fit"); // N, dN, chi2, ndf, S/B, used, shift (CB mean), smearing (CB sigma), unused
					delete hb; delete ht; delete hf;
					out->cd();
				}
				if (ipt < 24) { // same-event minus fitted background, with the signal template
					can.cd(ipt + 1);
					TH1D * sig = (TH1D *) hs[ipt]->Clone(Form("sig_%s_pt%d_y%d", tag.Data(), ipt, iy));
					if (o.ok) for (Int_t b = 1; b <= sig->GetNbinsX(); b++)
						sig->SetBinContent(b, sig->GetBinContent(b) - hm[ipt]->GetBinContent(b) * o.bkg(sig->GetBinCenter(b)));
					else sig->Add(hm[ipt], -pk.k);
					sig->GetXaxis()->SetRangeUser(0, 300); sig->SetStats(0); sig->SetTitle("");
					sig->SetLineColor(good ? kBlue + 1 : kGray + 1);
					sig->SetMaximum(1.45 * sig->GetBinContent(sig->FindBin(135.))); sig->DrawCopy("e"); // headroom for the text
					if (o.ok) signalCurve(Form("fs_%s_%d_%d", tag.Data(), ipt, iy), tY[ipt], o, sig->GetBinWidth(1))->Draw("same");
					tex.SetTextSize(0.06); tex.SetTextAlign(13);
					tex.DrawLatex(0.08, 0.96, Form("%.0f-%.0f MeV/c", kPtMin + ipt * (kPtMax - kPtMin) / nPt, kPtMin + (ipt + 1) * (kPtMax - kPtMin) / nPt));
					tex.SetTextAlign(33);
					if (o.ok) tex.DrawLatex(0.97, 0.96, Form("#splitline{N = %.0f #pm %.0f}{#splitline{#chi^{2}/ndf = %.2f}{S/B = %.3f}}", o.n, o.en, o.ndf > 0 ? o.chi2 / o.ndf : 0., o.sOverB));
					tex.SetTextAlign(11);
					TLine l; l.SetLineStyle(3); l.SetLineColor(kGray + 2); l.DrawLine(0, 0, 300, 0);
					delete sig;
				}
			}
			tex.SetTextSize(0.06);
			can.SaveAs(pdf);
			if (s.name == "exp") can.SaveAs(outdir + Form("/peaks_c%d_y%d.png", c, iy));
			// same-event spectra with the fitted background (what is subtracted)
			if (s.name == "exp") {
				can.Clear(); can.Divide(6, 4, 0, 0);
				for (Int_t ipt = 0; ipt < nPt && ipt < 24; ipt++) {
					can.cd(ipt + 1);
					hs[ipt]->GetXaxis()->SetRangeUser(40, 300); hs[ipt]->SetStats(0); hs[ipt]->SetTitle(""); hs[ipt]->SetLineColor(kBlack); hs[ipt]->SetMinimum(0); hs[ipt]->DrawCopy("e");
					if (fo[ipt].ok) {
						TH1D * bk = (TH1D *) hm[ipt]->Clone("bk");
						for (Int_t b = 1; b <= bk->GetNbinsX(); b++) bk->SetBinContent(b, bk->GetBinContent(b) * fo[ipt].bkg(bk->GetBinCenter(b)));
						bk->SetLineColor(kGreen + 2); bk->SetFillColorAlpha(kGreen + 2, 0.3); bk->DrawCopy("hist same"); delete bk;
					}
					tex.SetTextSize(0.075);
					tex.DrawLatex(0.4, 0.9, Form("%.0f < p_{t} < %.0f", kPtMin + ipt * (kPtMax - kPtMin) / nPt, kPtMin + (ipt + 1) * (kPtMax - kPtMin) / nPt));
				}
				tex.SetTextSize(0.06);
				can.SaveAs(pdf);
				can.SaveAs(outdir + Form("/bkg_c%d_y%d.png", c, iy));
			}
			for (Int_t ipt = 0; ipt < nPt; ipt++) { delete hs[ipt]; delete hm[ipt]; }
		}
		gMixCorr = par.BKG_MODEL == 0 ? s.mixCorr[c] : nullptr;
		if (truth && sumTrue > 0) {
			printf("%s cent %d: extraction closure, fitted / true pi0 pairs = %.3f; per pt bin (y summed):", s.name.Data(), c, sumS / sumTrue);
			for (Int_t ipt = 1; ipt <= nPt; ipt++) {
				Double_t a = 0, t = 0;
				for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) if (s.hRaw[c]->GetBinContent(iy, ipt) > 0 && s.hTrue[c]->GetBinContent(iy, ipt) > 0) { a += s.hRaw[c]->GetBinContent(iy, ipt); t += s.hTrue[c]->GetBinContent(iy, ipt); }
				if (t > 0) printf(" %.2f", a / t);
			}
			printf("\n");
		}
		if (sameNoW && mixNoW && s.name == "exp" && fi.ok) { // size of the embedding (occupancy) correction: weighted / unweighted integrated signal
			TH1D * a = sameNoW->ProjectionX("anow", 0, -1, 0, -1, "e"), * m = mixNoW->ProjectionX("mnow", 0, -1, 0, -1, "e");
			FitOut fn = fitSpectrum(a, m, s.tInt[c], pk, fi.shift, fi.smear);
			if (fn.ok && fn.n > 0) printf("%s cent %d: embedding efficiency correction on the yield = x %.3f\n", s.name.Data(), c, fi.n / fn.n);
			delete a; delete m;
		}
		printf("%s cent %d: %d of %d usable (y, pt) fits failed\n", s.name.Data(), c, nFailed, nUsable);
		s.hRaw[c]->Write(); s.hMean[c]->Write(); s.hSigma[c]->Write(); s.hSB[c]->Write(); if (truth) s.hTrue[c]->Write();
		s.hChi2[c]->Write(); hSub->Write(); hSig->Write(); hBkg->Write();
	}
	can.SaveAs(pdf + "]");
}

// Tag-and-probe efficiency of the beta cut for pi0 photons (tag passes the cut, probe only the loose window):
// eff = N_pi0(probe passes) / N_pi0(all probes), per centrality and probe energy bin (bin 0: all energies).
// The exp/sim ratio corrects the simulated efficiency for the different shape of the beta distribution in data.
// tag-and-probe efficiency of the beta cut (prefix hTP, from file f if given)
TH2D * betaEfficiency(Sample & s, const GlobalParameters & par, TFile * out, const char * prefix = "hTP", const char * pass = "pass", TFile * f = nullptr)
{
	TH3F * h[2][2]; if (!f) f = s.file;
	for (Int_t i = 0; i < 2; i++) for (Int_t j = 0; j < 2; j++) h[i][j] = (TH3F *) f->Get(Form("%s_%s_%s", prefix, i ? "mix" : "same", j ? pass : "all"));
	if (!h[0][0] || !h[1][1]) return nullptr;
	const Int_t nE = h[0][0]->GetNbinsY(), nZ = h[0][0]->GetNbinsZ(), perCent = nZ / kCent; // hTPsec: z = 6 centBin + sector
	out->cd();
	TH2D * eff = new TH2D(TString(prefix == TString("hTP") ? "hBetaEff_" : prefix == TString("hTPsec") ? "hBetaEffSec_" : "hSizeEff_") + s.name, ";probe energy bin (0: all);centBin (x 6 + sector);efficiency of the cut", nE + 1, 0, nE + 1, nZ, 0, nZ);
	for (Int_t z = 0; z < nZ; z++) for (Int_t e = 0; e <= nE; e++) {
		const Int_t c = z / perCent;
		const Int_t e1 = e ? e : h[0][0]->GetYaxis()->FindBin(par.ENERGY_CUT + 1e-3), e2 = e ? e : nE;
		Double_t n[2], err[2];
		for (Int_t j = 0; j < 2; j++) {
			TH1D * a = h[0][j]->ProjectionX("tpa", e1, e2, z + 1, z + 1, "e"), * m = h[1][j]->ProjectionX("tpm", e1, e2, z + 1, z + 1, "e");
			a->Add(m, -sidebandNorm(a, m, par.NORM_MIN, par.NORM_MAX));
			const Peak & pk = s.peak[c];
			const Int_t w1 = a->FindBin(pk.mean - par.WINDOW_SIGMA * pk.sigma), w2 = a->FindBin(pk.mean + par.WINDOW_SIGMA * pk.sigma);
			const Int_t l1 = a->FindBin(pk.mean - 5 * pk.sigma), l2 = TMath::Min(a->FindBin(pk.mean - 3 * pk.sigma), w1 - 1);
			const Int_t u1 = TMath::Max(a->FindBin(pk.mean + 3 * pk.sigma), w2 + 1), u2 = a->FindBin(pk.mean + 5 * pk.sigma);
			Double_t eW, eL, eU;
			const Double_t W = a->IntegralAndError(w1, w2, eW), L = a->IntegralAndError(l1, l2, eL), U = a->IntegralAndError(u1, u2, eU);
			const Double_t fL = 0.5 * (w2 - w1 + 1) / (l2 - l1 + 1), fU = 0.5 * (w2 - w1 + 1) / (u2 - u1 + 1);
			n[j] = W - fL * L - fU * U; err[j] = TMath::Sqrt(eW * eW + fL * fL * eL * eL + fU * fU * eU * eU);
			delete a; delete m;
		}
		if (n[0] <= 0 || n[0] < 5 * err[0]) continue;
		eff->SetBinContent(e + 1, z + 1, n[1] / n[0]);
		const Double_t r = n[1] / n[0];
		eff->SetBinError(e + 1, z + 1, TMath::Sqrt(TMath::Abs((1 - 2 * r) * err[1] * err[1] + r * r * err[0] * err[0])) / n[0]); // pass is a subset of all
	}
	eff->Write();
	return eff;
}

// simulated tag-and-probe efficiency: weighted mean over centrality per energy bin (statistically limited per class)
void centAverage(TH2D * h)
{
	if (!h) return;
	for (Int_t e = 1; e <= h->GetNbinsX(); e++) {
		Double_t sw = 0, swx = 0;
		for (Int_t c = 1; c <= h->GetNbinsY(); c++) { const Double_t x = h->GetBinContent(e, c), ex = h->GetBinError(e, c); if (x > 0 && ex > 0) { sw += 1 / (ex * ex); swx += x / (ex * ex); } }
		if (sw > 0) for (Int_t c = 1; c <= h->GetNbinsY(); c++) { h->SetBinContent(e, c, swx / sw); h->SetBinError(e, c, 1 / TMath::Sqrt(sw)); }
	}
}

// d2N/dpt dy = dN/dy * pt*mt*exp(-mt/T) / [T*exp(-m/T)*(m^2 + 2mT + 2T^2)]   (normalised: par[0] = dN/dy)
Double_t boltzmann(Double_t * x, Double_t * p)
{
	const Double_t m = kMPi0, T = p[1], mt = TMath::Sqrt(x[0] * x[0] + m * m);
	return p[0] * x[0] * mt * TMath::Exp(-(mt - m) / T) / (T * (m * m + 2 * m * T + 2 * T * T));
}
// two slopes: dN/dy * [(1 - f) B(T1) + f B(T2)], par: dN/dy, T1, T2/T1, f
Double_t boltzmann2(Double_t * x, Double_t * p)
{
	Double_t q1[2] = { 1 - p[3], p[1] }, q2[2] = { p[3], p[1] * p[2] };
	return p[0] * (boltzmann(x, q1) + boltzmann(x, q2));
}

void yields(TString expFile, TString simFile, TString confFile, TString outdir = ".")
{
	gStyle->SetOptStat(0);
	gSystem->mkdir(outdir, kTRUE);
	GlobalParameters par(confFile);
	if (kPtBins % par.N_PT_BINS || kYBins % par.N_Y_BINS) { std::cerr << "N_PT_BINS / N_Y_BINS must divide " << kPtBins << " / " << kYBins << std::endl; return; }
	TFile * out = new TFile(outdir + "/yields.root", "RECREATE");
	Sample exp, sim;
	gCB = par.SIGNAL_SHAPE >= 1;
	exp.name = "exp"; exp.file = TFile::Open(expFile);
	sim.name = "sim"; sim.file = TFile::Open(simFile); exp.simFile = sim.file;
	templates(sim, exp, par);
	extract(exp, par, outdir, out);
	extract(sim, par, outdir, out);

	// beta-cut efficiency ratio exp/sim per photon -> pair correction 1/ratio^2
	TH2D * effB[2] = { betaEfficiency(exp, par, out), betaEfficiency(sim, par, out) };
	centAverage(effB[1]);
	Double_t betaCorr[kCent] = { 1, 1, 1 };
	for (Int_t c = 0; c < kCent && effB[0] && effB[1]; c++) {
		const Double_t e = effB[0]->GetBinContent(1, c + 1), m = effB[1]->GetBinContent(1, c + 1);
		if (e > 0 && m > 0) betaCorr[c] = m * m / (e * e);
		printf("cent %d: beta-cut efficiency per photon: exp %.3f +- %.3f, sim %.3f +- %.3f -> yield x %.3f\n", c, e, effB[0]->GetBinError(1, c + 1), m, effB[1]->GetBinError(1, c + 1), betaCorr[c]);
	}
	// the efficiency ratio depends on the photon energy: per pt bin, average of r(E1) * r(E2) over the true pi0 pairs of the
	// simulation (truePairE_c), r(E) = eff_sim / eff_exp of the probe-energy bin (energy-integrated ratio where a bin is missing)
	std::vector<std::vector<Double_t>> betaPt(kCent, std::vector<Double_t>(par.N_PT_BINS, 1.));
	std::vector<std::vector<Double_t>> betaErr(kCent, std::vector<Double_t>(par.N_PT_BINS, 0.)); // relative stat. error, correlated over the bins
	for (Int_t c = 0; c < kCent; c++) {
		TH3F * hp = (TH3F *) sim.file->Get(Form("truePairE_c%d", c));
		const Int_t rPt = kPtBins / par.N_PT_BINS;
		for (Int_t ipt = 0; ipt < par.N_PT_BINS; ipt++) {
			betaPt[c][ipt] = betaCorr[c];
			if (!hp || !effB[0] || !effB[1]) continue;
			const Int_t nE = hp->GetNbinsY();
			auto rel = [&](Int_t e) { const Double_t x = effB[0]->GetBinContent(e + 1, c + 1), m = effB[1]->GetBinContent(e + 1, c + 1);
				return x > 0 && m > 0 ? TMath::Hypot(effB[0]->GetBinError(e + 1, c + 1) / x, effB[1]->GetBinError(e + 1, c + 1) / m) : 0.; };
			auto ok = [&](Int_t e) { return effB[0]->GetBinContent(e + 1, c + 1) > 0 && effB[1]->GetBinContent(e + 1, c + 1) > 0 && effB[1]->GetBinError(e + 1, c + 1) < 0.05; };
			auto r = [&](Int_t e) { return ok(e) ? effB[1]->GetBinContent(e + 1, c + 1) / effB[0]->GetBinContent(e + 1, c + 1) : TMath::Sqrt(betaCorr[c]); };
			auto dr = [&](Int_t e) { return ok(e) ? rel(e) : rel(0); };
			Double_t sum = 0, norm = 0; std::vector<Double_t> d(nE + 1, 0.); // d: d(sum)/d(ln r_e), energy bins independent
			for (Int_t i = 1; i <= nE; i++) for (Int_t j = i; j <= nE; j++) { const Double_t n = hp->Integral(ipt * rPt + 1, (ipt + 1) * rPt, i, i, j, j); sum += n * r(i) * r(j); d[i] += n * r(i) * r(j); d[j] += n * r(i) * r(j); norm += n; }
			betaErr[c][ipt] = 2 * rel(0);
			if (norm > 200) { betaPt[c][ipt] = sum / norm; Double_t v = 0; for (Int_t e = 1; e <= nE; e++) v += TMath::Power(d[e] * dr(e), 2); betaErr[c][ipt] = TMath::Sqrt(v) / sum; }
		}
		printf("cent %d: beta-cut correction of the yield vs pt:", c); for (Int_t ipt = 3; ipt < par.N_PT_BINS && ipt < 16; ipt += 2) printf(" %.0f:%.3f", kPtMin + (ipt + 0.5) * (kPtMax - kPtMin) / par.N_PT_BINS, betaPt[c][ipt]); printf("\n");
	}
	const Double_t dPt = (kPtMax - kPtMin) / par.N_PT_BINS, dY = (kYMax - kYMin) / par.N_Y_BINS;
	TH3F * hGen = (TH3F *) sim.file->Get("hGenPi0");
	TF1 fB("fB", boltzmann, 0, 2000, 2), fB2("fB2", boltzmann2, 0, 3000, 4);
	TF1 fG("fG", "[0]*exp(-0.5*x*x/([1]*[1]))", -1.5, 1.5);
	TH1D * hMult = new TH1D("hMult", ";centBin;N_{#pi^{0}} per event (4#pi)", kCent, 0, kCent);
	TH1D * hMultFit = new TH1D("hMultFit", ";centBin;N_{#pi^{0}} per event (4#pi), Boltzmann extrapolation in p_{t}", kCent, 0, kCent);
	TH1D * hBiasMult = new TH1D("hBoltzBiasMult", ";centBin;one-slope extrapolated / true (generated #pi^{0}, rapidity range used)", kCent, 0, kCent);
	TH1D * hMultFitCorr = new TH1D("hMultFitCorr", ";centBin;N_{#pi^{0}} per event (4#pi), Boltzmann extrapolation / model bias", kCent, 0, kCent);
	// third estimate: unmeasured pt with the shape of the charged pions (pi+ + pi-)/2 measured in the same data (CHARGED_DIR)
	TH1D * hMultChg = new TH1D("hMultChg", ";centBin;N_{#pi^{0}} per event (4#pi), charged-pion p_{t} shape", kCent, 0, kCent);
	TFile * fChgY = par.CHARGED_DIR[0] && TMath::Abs(dY - 0.1) < 1e-6 ? TFile::Open(TString(par.CHARGED_DIR) + "/pi0_from_pip_pim.root") : nullptr;
	out->cd();
	TCanvas can("can2", "", 1200, 900);
	const TString pdf = outdir + "/spectra.pdf";
	can.SaveAs(pdf + "[");
	TLatex tex; tex.SetNDC(); tex.SetTextSize(0.05);
	out->cd();
	for (Int_t c = 0; c < kCent; c++) {
		// acc x eff
		TH2D * hGen2 = (TH2D *) exp.hRaw[c]->Clone(Form("hGen_c%d", c));
		hGen2->Reset();
		for (Int_t iy = 0; iy < par.N_Y_BINS; iy++) for (Int_t ipt = 0; ipt < par.N_PT_BINS; ipt++) {
			const Double_t e = 1e-6;
			hGen2->SetBinContent(iy + 1, ipt + 1, hGen->Integral(hGen->GetXaxis()->FindBin(kPtMin + ipt * dPt + e), hGen->GetXaxis()->FindBin(kPtMin + (ipt + 1) * dPt - e),
			                                                    hGen->GetYaxis()->FindBin(kYMin + iy * dY + e), hGen->GetYaxis()->FindBin(kYMin + (iy + 1) * dY - e), c + 1, c + 1));
		}
		// numerator: all truth-matched pairs (no background-subtraction noise in the efficiency), times the closure of the
		// extraction (fitted / true pairs in the simulation, summed over rapidity so that it is smooth in pt).
		// Bins whose closure is outside 0.8-1.25 are not used.
		TH2D * hAccEff = (TH2D *) sim.hTrue[c]->Clone(Form("hAccEff_c%d", c));
		hAccEff->Divide(hGen2); // generated counts: no error
		TH1D * hClos = new TH1D(Form("hClosure_c%d", c), ";p_{t} [MeV/c];fitted / true #pi^{0} pairs (simulation)", par.N_PT_BINS, kPtMin, kPtMax);
		for (Int_t ipt = 1; ipt <= par.N_PT_BINS; ipt++) {
			Double_t a = 0, ea2 = 0, t = 0;
			for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) if (sim.hRaw[c]->GetBinContent(iy, ipt) != 0 && sim.hTrue[c]->GetBinContent(iy, ipt) > 0) {
				a += sim.hRaw[c]->GetBinContent(iy, ipt); ea2 += TMath::Power(sim.hRaw[c]->GetBinError(iy, ipt), 2); t += sim.hTrue[c]->GetBinContent(iy, ipt); }
			if (t > 0) { hClos->SetBinContent(ipt, a / t); hClos->SetBinError(ipt, TMath::Sqrt(ea2) / t); }
		}
		// CLOSURE_SMOOTH 1: closure as a straight line in pt
		TF1 * fClos = nullptr; TFitResultPtr rClos;
		if (par.CLOSURE_SMOOTH) { fClos = new TF1(Form("fClos_c%d", c), "pol1", par.PT_MIN, 800);
			TH1D * hClosFit = (TH1D *) hClos->Clone("hClosFit"); // bins outside 0.8-1.25 are not used: not in the line either
			for (Int_t b = 1; b <= hClosFit->GetNbinsX(); b++) if (hClosFit->GetBinContent(b) < 0.8 || hClosFit->GetBinContent(b) > 1.25) { hClosFit->SetBinContent(b, 0); hClosFit->SetBinError(b, 0); }
			rClos = hClosFit->Fit(fClos, "QN0S", "", par.PT_MIN, 800); delete hClosFit;
			printf("cent %d: closure line %.3f + %.2e pt (chi2/ndf %.1f/%d)\n", c, fClos->GetParameter(0), fClos->GetParameter(1), fClos->GetChisquare(), fClos->GetNDF()); }
		// CLOSURE_SMOOTH 2: times a straight line in rapidity of the pt-summed closure, relative to the overall closure
		std::vector<Double_t> closY(par.N_Y_BINS + 1, 1.);
		if (par.CLOSURE_SMOOTH == 2) {
			TH1D * hClosY = new TH1D(Form("hClosureY_c%d", c), ";y_{cm};fitted / true #pi^{0} pairs (simulation)", par.N_Y_BINS, kYMin, kYMax);
			Double_t A = 0, T = 0;
			for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) { Double_t a = 0, ea2 = 0, t = 0;
				for (Int_t ipt = 1; ipt <= par.N_PT_BINS; ipt++) if (hClos->GetBinContent(ipt) >= 0.8 && hClos->GetBinContent(ipt) <= 1.25 && sim.hRaw[c]->GetBinContent(iy, ipt) != 0 && sim.hTrue[c]->GetBinContent(iy, ipt) > 0) {
					a += sim.hRaw[c]->GetBinContent(iy, ipt); ea2 += TMath::Power(sim.hRaw[c]->GetBinError(iy, ipt), 2); t += sim.hTrue[c]->GetBinContent(iy, ipt); }
				if (t > 0) { hClosY->SetBinContent(iy, a / t); hClosY->SetBinError(iy, TMath::Sqrt(ea2) / t); A += a; T += t; } }
			TF1 fY(Form("fClosY_c%d", c), "pol1", kYMin, kYMax);
			if (T > 0 && hClosY->Fit(&fY, "QN0") == 0) {
				printf("cent %d: closure vs y:", c);
				for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) { closY[iy] = fY.Eval(hClosY->GetBinCenter(iy)) / (A / T); printf(" %.2f:%.3f", hClosY->GetBinCenter(iy), closY[iy]); }
				printf("\n"); }
			hClosY->Write();
		}
		std::vector<Double_t> closErr(par.N_PT_BINS + 1, 0.); // relative error of the closure line: correlated over the bins
		for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) for (Int_t ipt = 1; ipt <= par.N_PT_BINS; ipt++) {
			Double_t cl = hClos->GetBinContent(ipt), ecl = hClos->GetBinError(ipt);
			if (cl < 0.8 || cl > 1.25) { hAccEff->SetBinContent(iy, ipt, 0); hAccEff->SetBinError(iy, ipt, 0); continue; }
			if (fClos && rClos.Get() && rClos->IsValid()) { const Double_t x = hClos->GetBinCenter(ipt); cl = fClos->Eval(x);
				closErr[ipt] = TMath::Sqrt(rClos->CovMatrix(0, 0) + x * x * rClos->CovMatrix(1, 1) + 2 * x * rClos->CovMatrix(0, 1)) / cl; ecl = 0; }
			cl *= closY[iy];
			const Double_t a = hAccEff->GetBinContent(iy, ipt), rt = a > 0 ? hAccEff->GetBinError(iy, ipt) / a : 0;
			hAccEff->SetBinContent(iy, ipt, a * cl);
			hAccEff->SetBinError(iy, ipt, a * cl * TMath::Hypot(rt, ecl / cl));
		}
		hClos->Write();
		TH2D * hCorr = (TH2D *) exp.hRaw[c]->Clone(Form("hYield_c%d", c));
		hCorr->SetTitle(";y_{cm};p_{t} [MeV/c];d^{2}N/dp_{t}dy [1/(MeV/c)]");
		hCorr->Reset();
		const Double_t nEv = exp.hEvents->GetBinContent(c + 1);
		for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) for (Int_t ipt = 1; ipt <= par.N_PT_BINS; ipt++) {
			const Double_t n = exp.hRaw[c]->GetBinContent(iy, ipt), en = exp.hRaw[c]->GetBinError(iy, ipt);
			const Double_t a = hAccEff->GetBinContent(iy, ipt), ea = hAccEff->GetBinError(iy, ipt);
			if (n <= 0 || a <= 0) continue; // needs a significant peak in data and in simulation
			const Double_t v = n / a / (nEv * dPt * dY) * betaPt[c][ipt - 1];
			hCorr->SetBinContent(iy, ipt, v);
			hCorr->SetBinError(iy, ipt, v * TMath::Sqrt(en * en / (n * n) + ea * ea / (a * a)));
		}
		TH2D * hFull = (TH2D *) hCorr->Clone(Form("hYieldFull_c%d", c)); // + closure-line error per bin (Barlow per bin)
		for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) for (Int_t ipt = 1; ipt <= par.N_PT_BINS; ipt++)
			hFull->SetBinError(iy, ipt, TMath::Hypot(hCorr->GetBinError(iy, ipt), hCorr->GetBinContent(iy, ipt) * closErr[ipt]));
		hGen2->Write(); hAccEff->Write(); hCorr->Write(); hFull->Write();
		// correlated relative errors per pt bin (closure line, tag-and-probe statistics): summed linearly over bins
		TH1D * hErrClos = new TH1D(Form("hCorrErrClosure_c%d", c), ";p_{t} [MeV/c];relative error, correlated (closure line)", par.N_PT_BINS, kPtMin, kPtMax);
		TH1D * hErrTP = new TH1D(Form("hCorrErrTP_c%d", c), ";p_{t} [MeV/c];relative error, correlated (tag and probe)", par.N_PT_BINS, kPtMin, kPtMax);
		for (Int_t ipt = 1; ipt <= par.N_PT_BINS; ipt++) { hErrClos->SetBinContent(ipt, closErr[ipt]); hErrTP->SetBinContent(ipt, betaErr[c][ipt - 1]); }
		hErrClos->Write(); hErrTP->Write();
		Double_t corrY[2][64] = {}; // per rapidity bin: correlated error of dN/dy (closure, tag and probe)

		// pt spectra per rapidity bin
		// two extrapolations to unmeasured pt: shape of the generated (SMASH) spectrum [default] and the Boltzmann fit
		TH1D * hdNdy = new TH1D(Form("hdNdy_c%d", c), ";y_{cm};dN/dy", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hdNdyB = new TH1D(Form("hdNdyBoltz_c%d", c), ";y_{cm};dN/dy (Boltzmann extrapolation)", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hdNdyC = new TH1D(Form("hdNdyChg_c%d", c), ";y_{cm};dN/dy (charged-pion p_{t} shape)", par.N_Y_BINS, kYMin, kYMax);
		TFile * fChg = fChgY ? TFile::Open(Form("%s/pions_pt_%d0_%d0.root", par.CHARGED_DIR, c, c + 1)) : nullptr;
		TH1 * hChgY = fChg ? (TH1 *) fChgY->Get(Form("dNdy_%d0_%d0", c, c + 1)) : nullptr;
		out->cd();
		TH1D * hT    = new TH1D(Form("hT_c%d", c), ";y_{cm};T_{B} [MeV]", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hBN   = new TH1D(Form("hBoltzN_c%d", c), ";y_{cm};dN/dy parameter (one slope)", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hBChi = new TH1D(Form("hBoltzChi2_c%d", c), ";y_{cm};#chi^{2}/ndf (one slope)", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hT1   = new TH1D(Form("hT1_c%d", c), ";y_{cm};T_{1} [MeV]", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hT2   = new TH1D(Form("hT2_c%d", c), ";y_{cm};T_{2} [MeV]", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hF2   = new TH1D(Form("hFrac2_c%d", c), ";y_{cm};fraction of the T_{2} component", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hB2N  = new TH1D(Form("hBoltz2N_c%d", c), ";y_{cm};dN/dy parameter (two slopes)", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hB2Chi = new TH1D(Form("hBoltz2Chi2_c%d", c), ";y_{cm};#chi^{2}/ndf (two slopes)", par.N_Y_BINS, kYMin, kYMax);
		TH1D * hBias = new TH1D(Form("hBoltzBias_c%d", c), ";y_{cm};one-slope extrapolated / true dN/dy (generated #pi^{0})", par.N_Y_BINS, kYMin, kYMax);
		std::vector<Double_t> biasNum(par.N_Y_BINS + 1, 0.), biasDen(par.N_Y_BINS + 1, 0.); // model: extrapolated and true counts per y bin
		TH1D * hExtr = new TH1D(Form("hExtrapolated_c%d", c), ";y_{cm};extrapolated fraction of dN/dy", par.N_Y_BINS, kYMin, kYMax);
		can.Clear(); can.Divide(4, 3);
		for (Int_t iy = 1; iy <= par.N_Y_BINS; iy++) {
			TH1D * hPt = hCorr->ProjectionY(Form("hPt_c%d_y%d", c, iy - 1), iy, iy, "e");
			Int_t nPoints = 0; Double_t sum = 0, sumErr2 = 0, guess = 0, sumC[2] = { 0, 0 };
			for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) > 0) {
				nPoints++; sum += hPt->GetBinContent(b) * dPt; sumErr2 += TMath::Power(hPt->GetBinError(b) * dPt, 2);
				sumC[0] += hPt->GetBinContent(b) * dPt * closErr[b]; sumC[1] += hPt->GetBinContent(b) * dPt * betaErr[c][b - 1];
			}
			if (iy <= 12) { can.cd(iy)->SetLogy(); hPt->SetTitle(Form("%.2f < y_{cm} < %.2f", kYMin + (iy - 1) * dY, kYMin + iy * dY)); hPt->DrawCopy("e"); }
			hPt->Write();
			if (nPoints < 4) continue;
			{ // generated pi0 in the measured pt bins of this rapidity bin / all generated pi0 in the rapidity bin
				const Double_t e = 1e-6;
				const Int_t gy1 = hGen->GetYaxis()->FindBin(kYMin + (iy - 1) * dY + e), gy2 = hGen->GetYaxis()->FindBin(kYMin + iy * dY - e);
				Double_t gMeas = 0;
				for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) > 0) gMeas += hGen2->GetBinContent(iy, b);
				const Double_t gAll = hGen->Integral(0, hGen->GetNbinsX() + 1, gy1, gy2, c + 1, c + 1);
				if (gMeas > 0) { hdNdy->SetBinContent(iy, sum * gAll / gMeas); hdNdy->SetBinError(iy, TMath::Sqrt(sumErr2 + sumC[0] * sumC[0] + sumC[1] * sumC[1]) * gAll / gMeas); hExtr->SetBinContent(iy, 1 - gMeas / gAll);
				                 for (Int_t k = 0; k < 2; k++) corrY[k][iy] = sumC[k] * gAll / gMeas; }
			}
			if (hChgY) { // charged pions in the pt bins measured for the pi0 / charged dN/dy of the same rapidity bin (y_cm bins of 0.1 from 0.05)
				TH1 * ch = (TH1 *) fChg->Get(Form("hPtSpectra_CorrectedExpPi0_YBin%d", 8 + iy));
				const Double_t all = hChgY->GetBinContent(hChgY->FindBin(kYMin + (iy - 0.5) * dY));
				Double_t cMeas = 0, sC = 0, eC2 = 0;
				if (ch) for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) > 0) {
					const Int_t b1 = ch->FindBin(hPt->GetBinLowEdge(b) + 1e-3), b2 = ch->FindBin(hPt->GetBinLowEdge(b + 1) - 1e-3);
					Bool_t ok = kTRUE;
					for (Int_t k = b1; k <= b2; k++) if (ch->GetBinContent(k) <= 0) ok = kFALSE;
					if (!ok) continue; // charged pions not measured there
					cMeas += ch->Integral(b1, b2, "width"); sC += hPt->GetBinContent(b) * dPt; eC2 += TMath::Power(hPt->GetBinError(b) * dPt, 2);
				}
				if (cMeas > 0 && all > 0) { hdNdyC->SetBinContent(iy, sC * all / cMeas); hdNdyC->SetBinError(iy, TMath::Sqrt(eC2) * all / cMeas); }
			}
			guess = 2 * sum;
			fB.SetParameters(guess, 80); fB.SetParErrors(std::vector<Double_t>{ 0.1 * guess, 10 }.data());
			fB.SetParLimits(0, 0.1 * sum, 100 * sum);
			fB.SetParLimits(1, 30, 200);
			// empty bins carry no information: fit only where a yield was extracted
			Double_t lo = 1e9, hi = 0;
			for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) > 0) { lo = TMath::Min(lo, hPt->GetBinLowEdge(b)); hi = TMath::Max(hi, hPt->GetXaxis()->GetBinUpEdge(b)); }
			TH1D * hFit = (TH1D *) hPt->Clone("hFit");
			for (Int_t b = 1; b <= hFit->GetNbinsX(); b++) if (hFit->GetBinContent(b) <= 0) hFit->SetBinError(b, 0); // ignored by chi2
			TFitResultPtr r;
			for (Double_t t0 : { 80., 60., 110., 45. }) { // retry from other start temperatures
				fB.SetParameters(guess, t0); fB.SetParErrors(std::vector<Double_t>{ 0.1 * guess, 10 }.data());
				r = hFit->Fit(&fB, "QNIS0", "", lo, hi);
				if (r.Get() && r->IsValid()) break;
			}
			// two slopes (the spectra are concave; one slope: chi2/ndf 4-40): T2/T1 and f free with >= 6 points, else fixed (BOLTZ2_R, BOLTZ2_F).
			// Slopes and description only: fitted to the generated spectrum in the measured bins, its extrapolation below PT_MIN
			// overshoots the generated dN/dy by 5-35 %, the one slope undershoots by 3-8 %
			const Bool_t fix2 = nPoints < 6;
			if (!fix2 || par.BOLTZ2_R > 1) {
				TFitResultPtr r2; Double_t best = 1e30; std::vector<Double_t> bp;
				fB2.SetParLimits(0, 0.1 * sum, 100 * sum); fB2.SetParLimits(1, 15, 150);
				if (fix2) { fB2.FixParameter(2, par.BOLTZ2_R); fB2.FixParameter(3, par.BOLTZ2_F); }
				else { fB2.ReleaseParameter(2); fB2.ReleaseParameter(3); fB2.SetParLimits(2, 1.05, 6); fB2.SetParLimits(3, 0, 1); }
				for (Double_t t1 : { 40., 55., 70. }) for (Double_t q : { 1.6, 2.2 }) for (Double_t fr : { 0.3, 0.6 }) { // several starts: keep the lowest chi2
					if (fix2 && (q != 1.6 || fr != 0.3)) continue;
					fB2.SetParameters(guess, t1, fix2 ? par.BOLTZ2_R : q, fix2 ? par.BOLTZ2_F : fr);
					fB2.SetParErrors(std::vector<Double_t>{ 0.1 * guess, 5, fix2 ? 0 : 0.1, fix2 ? 0 : 0.1 }.data());
					TFitResultPtr rr = hFit->Fit(&fB2, "QNIS0", "", lo, hi);
					if (rr.Get() && rr->IsValid() && rr->Chi2() < best) { best = rr->Chi2(); bp.assign(fB2.GetParameters(), fB2.GetParameters() + 4); }
				}
				if (!bp.empty()) { fB2.SetParameters(bp.data()); r2 = hFit->Fit(&fB2, "QNIS0", "", lo, hi); }
				if (r2.Get() && r2->IsValid()) {
					hT1->SetBinContent(iy, fB2.GetParameter(1)); hT1->SetBinError(iy, fB2.GetParError(1));
					hT2->SetBinContent(iy, fB2.GetParameter(1) * fB2.GetParameter(2));
					hT2->SetBinError(iy, fix2 ? fB2.GetParError(1) * fB2.GetParameter(2) : TMath::Sqrt(TMath::Power(fB2.GetParameter(2) * fB2.GetParError(1), 2) + TMath::Power(fB2.GetParameter(1) * fB2.GetParError(2), 2)
					                                                                       + 2 * fB2.GetParameter(1) * fB2.GetParameter(2) * r2->CovMatrix(1, 2)));
					hF2->SetBinContent(iy, fB2.GetParameter(3)); hF2->SetBinError(iy, fB2.GetParError(3));
					hB2N->SetBinContent(iy, fB2.GetParameter(0)); hB2N->SetBinError(iy, fB2.GetParError(0));
					if (r2->Ndf() > 0) hB2Chi->SetBinContent(iy, r2->Chi2() / r2->Ndf());
					if (iy <= 12) { fB2.SetLineColor(kBlue); fB2.DrawCopy("same"); }
				} else std::cout << "WARNING: two-slope Boltzmann fit failed, cent " << c << " y bin " << iy - 1 << std::endl;
			}
			delete hFit;
			if (!(r.Get() && r->IsValid())) { // keep the bin in the 4pi sum: generated-shape value
				std::cout << "WARNING: Boltzmann fit failed, cent " << c << " y bin " << iy - 1 << ", generated-shape value used" << std::endl;
				hdNdyB->SetBinContent(iy, hdNdy->GetBinContent(iy)); hdNdyB->SetBinError(iy, hdNdy->GetBinError(iy));
				continue;
			}
			// measured bins + fit integral over bins without a measurement
			Double_t extra = 0;
			for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) <= 0) extra += fB.Integral(hPt->GetBinLowEdge(b), hPt->GetXaxis()->GetBinUpEdge(b));
			extra += fB.Integral(kPtMax, 3000);
			const Double_t total = sum + extra;
			const Double_t relFit = fB.GetParameter(0) > 0 ? fB.GetParError(0) / fB.GetParameter(0) : 0;
			hdNdyB->SetBinContent(iy, total); hdNdyB->SetBinError(iy, TMath::Sqrt(sumErr2 + TMath::Power(extra * relFit, 2)));
			hT->SetBinContent(iy, fB.GetParameter(1)); hT->SetBinError(iy, fB.GetParError(1));
			hBN->SetBinContent(iy, fB.GetParameter(0)); hBN->SetBinError(iy, fB.GetParError(0)); if (r->Ndf() > 0) hBChi->SetBinContent(iy, r->Chi2() / r->Ndf());
			if (iy <= 12) { fB.DrawCopy("same"); tex.DrawLatex(0.4, 0.8, Form("T=%.0f#pm%.0f MeV", fB.GetParameter(1), fB.GetParError(1))); }
			{ // bias of the one-slope extrapolation on the model: generated pi0 in the measured bins with the relative data errors, the same fit
			  // and extrapolation; b = (M + E) / T (M measured, E extrapolated, T all generated). Error from the generated statistics
			  // (E from a fit with the generated errors, extrapolated ranges summed linearly)
				const Int_t gy1 = hGen->GetYaxis()->FindBin(kYMin + (iy - 1) * dY + 1e-6), gy2 = hGen->GetYaxis()->FindBin(kYMin + iy * dY - 1e-6);
				TH1D * g = (TH1D *) hPt->Clone("hGenFit"), * gp = (TH1D *) hPt->Clone("hGenFitP"); g->Reset(); gp->Reset();
				Double_t M = 0, eM2 = 0, eT = 0;
				const Double_t T = hGen->IntegralAndError(0, hGen->GetNbinsX() + 1, gy1, gy2, c + 1, c + 1, eT);
				for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) > 0) {
					Double_t e; const Double_t n = hGen->IntegralAndError(hGen->GetXaxis()->FindBin(hPt->GetBinLowEdge(b) + 1e-6), hGen->GetXaxis()->FindBin(hPt->GetXaxis()->GetBinUpEdge(b) - 1e-6), gy1, gy2, c + 1, c + 1, e);
					g->SetBinContent(b, n / dPt); g->SetBinError(b, n / dPt * hPt->GetBinError(b) / hPt->GetBinContent(b));
					gp->SetBinContent(b, n / dPt); gp->SetBinError(b, e / dPt); M += n; eM2 += e * e; }
				auto extrap = [&](TH1D * h, Double_t & err, TFitResultPtr & rf) { // fit as for the data; extrapolated counts
					rf = TFitResultPtr();
					fB.SetParLimits(0, 0.1 * M, 100 * M);
					for (Double_t t0 : { 80., 60., 110., 45. }) { fB.SetParameters(2 * M, t0); fB.SetParErrors(std::vector<Double_t>{ 0.1 * 2 * M, 10 }.data());
						rf = h->Fit(&fB, "QNIS0", "", lo, hi); if (rf.Get() && rf->IsValid()) break; }
					if (!(rf.Get() && rf->IsValid())) return -1.;
					Double_t E = 0; err = 0;
					for (Int_t b = 1; b <= hPt->GetNbinsX(); b++) if (hPt->GetBinContent(b) <= 0) {
						E += fB.Integral(hPt->GetBinLowEdge(b), hPt->GetXaxis()->GetBinUpEdge(b));
						err += fB.IntegralError(hPt->GetBinLowEdge(b), hPt->GetXaxis()->GetBinUpEdge(b), rf->GetParams(), rf->GetCovarianceMatrix().GetMatrixArray()); }
					E += fB.Integral(kPtMax, 3000); err += fB.IntegralError(kPtMax, 3000, rf->GetParams(), rf->GetCovarianceMatrix().GetMatrixArray());
					return E; };
				Double_t eE = 0, dummy; TFitResultPtr rg, rp;
				const Double_t E = M > 0 && T > 0 ? extrap(g, dummy, rg) : -1.;
				if (E >= 0 && extrap(gp, eE, rp) >= 0) {
					const Double_t U = T - M, eU2 = TMath::Max(eT * eT - eM2, 0.), b = (M + E) / T;
					const Double_t eb = TMath::Sqrt(TMath::Power((U - E) / (T * T), 2) * eM2 + TMath::Power(eE / T, 2) + TMath::Power((M + E) / (T * T), 2) * eU2);
					hBias->SetBinContent(iy, b); hBias->SetBinError(iy, eb); biasNum[iy] = M + E; biasDen[iy] = T;
				} else std::cout << "WARNING: Boltzmann fit to the generated spectrum failed, cent " << c << " y bin " << iy - 1 << std::endl;
				delete g; delete gp;
			}
		}
		tex.DrawLatex(0.1, 0.95, "");
		can.SaveAs(pdf);

		// rapidity distribution, symmetric around midrapidity
		can.Clear(); can.Divide(2, 2);
		can.cd(1); hdNdy->SetMinimum(0); hdNdy->DrawCopy("e"); hdNdyB->SetLineColor(kRed); hdNdyB->DrawCopy("e same");
		auto inYRange = [&](Double_t y) { return y > par.Y_FIT_MIN && y < par.Y_FIT_MAX; };
		{ // 4pi: rapidity bins inside Y_FIT_MIN..Y_FIT_MAX scaled by the generated rapidity distribution [default]
			Double_t sumY = 0, err2 = 0, gMeas = 0, sumB = 0, errB2 = 0, sumC = 0, errC2 = 0, cor[2] = { 0, 0 }; Bool_t allC = kTRUE;
			for (Int_t b = 1; b <= hdNdy->GetNbinsX(); b++) if (hdNdy->GetBinContent(b) > 0 && inYRange(hdNdy->GetBinCenter(b))) {
				sumY += hdNdy->GetBinContent(b) * dY; for (Int_t k = 0; k < 2; k++) cor[k] += corrY[k][b] * dY;
				err2 += TMath::Power(hdNdy->GetBinError(b) * dY, 2) - TMath::Power(corrY[0][b] * dY, 2) - TMath::Power(corrY[1][b] * dY, 2);
				sumB += hdNdyB->GetBinContent(b) * dY; errB2 += TMath::Power(hdNdyB->GetBinError(b) * dY, 2);
				sumC += hdNdyC->GetBinContent(b) * dY; errC2 += TMath::Power(hdNdyC->GetBinError(b) * dY, 2); if (hdNdyC->GetBinContent(b) <= 0) allC = kFALSE;
				gMeas += hGen->Integral(0, hGen->GetNbinsX() + 1, hGen->GetYaxis()->FindBin(kYMin + (b - 1) * dY + 1e-6), hGen->GetYaxis()->FindBin(kYMin + b * dY - 1e-6), c + 1, c + 1);
			}
			const Double_t gAll = hGen->Integral(0, hGen->GetNbinsX() + 1, 0, hGen->GetNbinsY() + 1, c + 1, c + 1);
			if (gMeas > 0) {
				hMult->SetBinContent(c + 1, sumY * gAll / gMeas); hMult->SetBinError(c + 1, TMath::Sqrt(err2 + cor[0] * cor[0] + cor[1] * cor[1]) * gAll / gMeas);
				// second estimate: Boltzmann extrapolation in pt (same rapidity extrapolation)
				hMultFit->SetBinContent(c + 1, sumB * gAll / gMeas); hMultFit->SetBinError(c + 1, TMath::Sqrt(errB2) * gAll / gMeas);
				printf("cent %d: N(4pi) = %.3f with the Boltzmann pt extrapolation\n", c, sumB * gAll / gMeas);
				{ // the same with the model bias of the one-slope extrapolation removed (same rapidity bins)
					Double_t bn = 0, bd = 0, eb2 = 0;
					for (Int_t b = 1; b <= hdNdy->GetNbinsX(); b++) if (hdNdy->GetBinContent(b) > 0 && inYRange(hdNdy->GetBinCenter(b)) && biasDen[b] > 0) {
						bn += biasNum[b]; bd += biasDen[b]; eb2 += TMath::Power(hBias->GetBinError(b) * biasDen[b], 2); }
					if (bd > 0 && hMultFit->GetBinContent(c + 1) > 0) { const Double_t bm = bn / bd, ebm = TMath::Sqrt(eb2) / bd, v = hMultFit->GetBinContent(c + 1) / bm;
						hBiasMult->SetBinContent(c + 1, bm); hBiasMult->SetBinError(c + 1, ebm);
						hMultFitCorr->SetBinContent(c + 1, v); hMultFitCorr->SetBinError(c + 1, v * TMath::Hypot(hMultFit->GetBinError(c + 1) / hMultFit->GetBinContent(c + 1), ebm / bm));
						printf("cent %d: one-slope extrapolation on the generated spectrum: extrapolated / true = %.4f +- %.4f; N(4pi) Boltzmann / bias = %.3f\n", c, bm, ebm, v); }
				}
				if (allC && sumC > 0) { hMultChg->SetBinContent(c + 1, sumC * gAll / gMeas); hMultChg->SetBinError(c + 1, TMath::Sqrt(errC2) * gAll / gMeas);
					printf("cent %d: N(4pi) = %.3f with the charged-pion pt shape\n", c, sumC * gAll / gMeas); }
				printf("cent %d: N(4pi) = %.3f +- %.3f (generated-shape extrapolation, %.0f%% of 4pi in the rapidity range used)\n", c, sumY * gAll / gMeas, hMult->GetBinError(c + 1), 100 * gMeas / gAll);
				printf("cent %d: N(4pi) stat. error: uncorrelated %.3f, closure line %.3f, tag and probe %.3f (correlated over bins)\n", c, TMath::Sqrt(err2) * gAll / gMeas, cor[0] * gAll / gMeas, cor[1] * gAll / gMeas);
			}
		}
		Int_t nY = 0;
		for (Int_t b = 1; b <= hdNdyB->GetNbinsX(); b++) if (hdNdyB->GetBinContent(b) > 0 && inYRange(hdNdyB->GetBinCenter(b))) nY++;
		if (nY >= 3) {
			fG.SetParameters(hdNdyB->GetMaximum(), 0.6); fG.SetParErrors(std::vector<Double_t>{ 0.1 * hdNdyB->GetMaximum(), 0.05 }.data());
			fG.SetParLimits(0, 0, 10 * hdNdyB->GetMaximum());
			fG.SetParLimits(1, 0.2, 2);
			TH1D * hFit = (TH1D *) hdNdyB->Clone("hFitY");
			TFitResultPtr r = hFit->Fit(&fG, "QNIS0", "", par.Y_FIT_MIN, par.Y_FIT_MAX);
			delete hFit;
			if (r.Get() && r->IsValid()) {
				const Double_t n4pi = fG.GetParameter(0) * fG.GetParameter(1) * TMath::Sqrt(TMath::TwoPi());
				const Double_t rel = TMath::Sqrt(TMath::Power(fG.GetParError(0) / fG.GetParameter(0), 2) + TMath::Power(fG.GetParError(1) / fG.GetParameter(1), 2)
				                                 + 2 * r->Correlation(0, 1) * fG.GetParError(0) * fG.GetParError(1) / (fG.GetParameter(0) * fG.GetParameter(1)));
				fG.DrawCopy("same");
				tex.DrawLatex(0.15, 0.2, Form("%d0-%d0%%: N_{#pi^{0}} = %.2f #pm %.2f (stat)", c, c + 1, n4pi, n4pi * rel));
				printf("cent %d: Boltzmann + Gaussian: dN/dy(0) = %.3f +- %.3f, sigma_y = %.3f +- %.3f, N(4pi) = %.3f +- %.3f\n", c, fG.GetParameter(0), fG.GetParError(0), fG.GetParameter(1), fG.GetParError(1), n4pi, n4pi * rel);
			} else std::cout << "WARNING: rapidity fit failed, cent " << c << std::endl;
		}
		can.cd(2); hT->SetMinimum(0); hT->SetMaximum(150); hT->DrawCopy("e");
		can.cd(3)->SetLogz(); hAccEff->DrawCopy("colz");
		can.cd(4); hExtr->SetMinimum(0); hExtr->SetMaximum(1); hExtr->DrawCopy("hist");
		can.SaveAs(pdf);
		TH1D * hdNdyBC = (TH1D *) hdNdyB->Clone(Form("hdNdyBoltzCorr_c%d", c)); hdNdyBC->SetTitle(";y_{cm};dN/dy (Boltzmann extrapolation / model bias)");
		for (Int_t b = 1; b <= hdNdyBC->GetNbinsX(); b++) { const Double_t k = hBias->GetBinContent(b); if (k <= 0 || hdNdyB->GetBinContent(b) <= 0) continue;
			hdNdyBC->SetBinContent(b, hdNdyB->GetBinContent(b) / k);
			hdNdyBC->SetBinError(b, hdNdyBC->GetBinContent(b) * TMath::Hypot(hdNdyB->GetBinError(b) / hdNdyB->GetBinContent(b), hBias->GetBinError(b) / k)); }
		hdNdy->Write(); hdNdyB->Write(); hdNdyBC->Write(); hT->Write(); hExtr->Write(); for (TH1D * x : { hBN, hBChi, hT1, hT2, hF2, hB2N, hB2Chi, hBias }) x->Write(); if (hChgY) hdNdyC->Write();
	}
	can.SaveAs(pdf + "]");
	hMult->Write(); hMultFit->Write(); hBiasMult->Write(); hMultFitCorr->Write(); if (fChgY) hMultChg->Write();
	exp.hEvents->Write("hEvents_exp"); sim.hEvents->Write("hEvents_sim");
	for (Int_t c = 0; c < kCent; c++) if (exp.mixCorr[c]) exp.mixCorr[c]->Write();
	out->Close();
}
