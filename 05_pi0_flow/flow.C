// pi0 directed and elliptic flow from diphoton histograms (thesis 4.8). No minimiser is needed for v_n: all estimators are linear.
//   root -l -b -q 'flow.C+("hists.root","parameters.conf","outdir")'      (file name containing "sim": true reaction plane, R_n = 1)
// Per centrality, pt and y bin, signal(dphi) = same - k(dphi)*mixed in the pi0 window, minus the residual background
// interpolated from the two sidebands of the subtracted spectrum. k(dphi): sideband NORM_MIN..NORM_MAX in each dphi bin,
// because the combinatorial background itself has flow (thesis 4.8.4).
//  method 0 "standard":  v_n = sum_j N_j cos(n phi_j) / sum_j N_j / sinc(n*dPhi/2)   (= fit of eq. 4.16, bin width included)
//  method 1 "inv. mass": <cos n dphi>(m) = v_S*f_S(m) + [1 - f_S(m)]*(p0 + p1*m'),   f_S = Gaussian/same from the dphi-integrated fit
//  method 2 "quadrants": exact relations for 90 deg bins, v2 = pi/4*(1-R)/(1+R), v1 = (N0-N180)/(N0+N180)*(pi+4*v2)/(4*sqrt(2))
// Event-plane resolution from the sub-event correlation stored in the input (thesis eq. 4.13-4.15).
#include "../common/GlobalParameters.h"
#include "../common/Binning.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "THn.h"
#include "TProfile2D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TLinearFitter.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLegend.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include "Math/SpecFuncMathMore.h"
#include <iostream>

const Int_t kMethods = 3;
const char * kMethodName[kMethods] = { "standard", "invmass", "quadrants" };
const Double_t kMinSignif = 5;

// R_n(chi) = sqrt(pi)/(2 sqrt2) chi exp(-chi^2/4) [I_{(n-1)/2}(chi^2/4) + I_{(n+1)/2}(chi^2/4)]
Double_t resolution(Double_t chi, Int_t n)
{
	const Double_t x = chi * chi / 4;
	return TMath::Sqrt(TMath::Pi()) / (2 * TMath::Sqrt2()) * chi * TMath::Exp(-x) *
	       (ROOT::Math::cyl_bessel_i(0.5 * (n - 1), x) + ROOT::Math::cyl_bessel_i(0.5 * (n + 1), x));
}

// full-event R_1, R_2 from the distribution of |Psi_A - Psi_B|: R_1^sub = sqrt(<cos dPsi>), chi = sqrt2 * chi_sub
void eventPlaneResolution(TH1 * hDeltaAB, Double_t & r1, Double_t & r2)
{
	r1 = r2 = 1;
	if (!hDeltaAB || hDeltaAB->Integral() <= 0) return;
	Double_t sum = 0;
	for (Int_t b = 1; b <= hDeltaAB->GetNbinsX(); b++) sum += hDeltaAB->GetBinContent(b) * TMath::Cos(hDeltaAB->GetBinCenter(b) * TMath::DegToRad());
	const Double_t rSub = TMath::Sqrt(TMath::Max(sum / hDeltaAB->Integral(), 0.));
	Double_t lo = 0, hi = 5; // bisection: resolution(chi, 1) is monotonic
	for (Int_t i = 0; i < 60; i++) { const Double_t mid = 0.5 * (lo + hi); (resolution(mid, 1) < rSub ? lo : hi) = mid; }
	const Double_t chi = TMath::Sqrt2() * 0.5 * (lo + hi);
	r1 = resolution(chi, 1); r2 = resolution(chi, 2);
}

struct Vn { Double_t v[2] = { 0, 0 }, e[2] = { 0, 0 }; Bool_t ok = kFALSE; };

// linear Fourier estimator on equal-width bins covering 2pi
Vn fourier(const std::vector<Double_t> & n, const std::vector<Double_t> & err)
{
	Vn r;
	const Int_t nb = n.size();
	const Double_t d = TMath::TwoPi() / nb;
	Double_t tot = 0, tot2 = 0;
	for (Int_t j = 0; j < nb; j++) { tot += n[j]; tot2 += err[j] * err[j]; }
	if (tot <= 0 || tot / TMath::Sqrt(tot2) < kMinSignif) return r;
	for (Int_t h = 1; h <= 2; h++) {
		const Double_t sinc = TMath::Sin(0.5 * h * d) / (0.5 * h * d);
		Double_t c = 0;
		for (Int_t j = 0; j < nb; j++) c += n[j] * TMath::Cos(h * (-TMath::Pi() + (j + 0.5) * d));
		c /= tot;
		Double_t var = 0;
		for (Int_t j = 0; j < nb; j++) var += TMath::Power(err[j] * (TMath::Cos(h * (-TMath::Pi() + (j + 0.5) * d)) - c) / tot, 2);
		r.v[h - 1] = c / sinc; r.e[h - 1] = TMath::Sqrt(var) / sinc;
	}
	r.ok = kTRUE;
	return r;
}

void flow(TString inFile, TString confFile, TString outdir = ".")
{
	gStyle->SetOptStat(0);
	gSystem->mkdir(outdir, kTRUE);
	GlobalParameters par(confFile);
	const Bool_t isSim = TString(gSystem->BaseName(inFile)).Contains("sim");
	const Int_t nPt = par.N_PT_FLOW_BINS, nY = par.N_Y_FLOW_BINS, nPhi = par.N_PHI_BINS;
	const Int_t rPt = kFlowBins[2] / nPt, rY = kFlowBins[3] / nY, rPhi = kFlowBins[1] / nPhi, rQuad = kFlowBins[1] / 4;
	if (kFlowBins[2] % nPt || kFlowBins[3] % nY || kFlowBins[1] % nPhi) { std::cerr << "flow bins must divide the fine binning" << std::endl; return; }
	TFile * in  = TFile::Open(inFile);
	const TString tag = isSim ? "sim" : "exp";
	TFile * out = new TFile(outdir + "/flow_" + tag + ".root", "RECREATE");
	TH2D * hV[kMethods][2][kCent];
	TH1D * hRes = new TH1D("hResolution", ";centBin + 0.5*(n-1);R_{n}", 2 * kCent, 0, kCent);
	TF1 fPeak("fPeak", "gaus(0)+pol1(3)", 70, 210);
	TCanvas can("can", "", 1400, 1000);
	const TString pdf = outdir + "/flow_" + tag + "_dphi.pdf";
	can.SaveAs(pdf + "[");
	TLatex tex; tex.SetNDC(); tex.SetTextSize(0.07);

	for (Int_t c = 0; c < kCent; c++) {
		Double_t res[2] = { 1, 1 };
		if (!isSim) eventPlaneResolution((TH1 *) in->Get(Form("hDeltaABcent10_%d", c)), res[0], res[1]);
		hRes->SetBinContent(2 * c + 1, res[0]); hRes->SetBinContent(2 * c + 2, res[1]);
		printf("%s cent %d: R1 = %.3f, R2 = %.3f\n", tag.Data(), c, res[0], res[1]);
		for (Int_t m = 0; m < kMethods; m++) for (Int_t h = 0; h < 2; h++) {
			hV[m][h][c] = new TH2D(Form("hV%d_%s_c%d", h + 1, kMethodName[m], c), Form(";y_{cm};p_{t} [MeV/c];v_{%d}", h + 1),
			                       nY, kFlowMin[3], kFlowMax[3], nPt, kFlowMin[2], kFlowMax[2]);
		}
		THnF * same = (THnF *) in->Get(Form("sameFlow_c%d", c));
		THnF * mix  = (THnF *) in->Get(Form("mixFlow_c%d", c));
		can.Clear(); can.Divide(nPt, nY);
		for (Int_t iy = 0; iy < nY; iy++) for (Int_t ipt = 0; ipt < nPt; ipt++) {
			for (THnF * h : { same, mix }) { h->GetAxis(2)->SetRange(ipt * rPt + 1, (ipt + 1) * rPt); h->GetAxis(3)->SetRange(iy * rY + 1, (iy + 1) * rY); }
			TH2D * s2 = same->Projection(1, 0, "E"); s2->SetName("s2"); // x: mass, y: dphi (fine bins)
			TH2D * m2 = mix->Projection(1, 0, "E");  m2->SetName("m2");
			const Int_t nMass = s2->GetNbinsX(), nFine = s2->GetNbinsY();
			const Int_t n1 = s2->GetXaxis()->FindBin(par.NORM_MIN + 1e-3), n2 = s2->GetXaxis()->FindBin(par.NORM_MAX - 1e-3);
			// signal(m, dphi): mixed background normalised per fine dphi bin
			TH2D * sig = (TH2D *) s2->Clone("sig");
			for (Int_t j = 1; j <= nFine; j++) {
				const Double_t im = m2->Integral(n1, n2, j, j), k = im > 0 ? s2->Integral(n1, n2, j, j) / im : 0;
				for (Int_t b = 1; b <= nMass; b++) {
					sig->SetBinContent(b, j, s2->GetBinContent(b, j) - k * m2->GetBinContent(b, j));
					sig->SetBinError(b, j, TMath::Sqrt(TMath::Power(s2->GetBinError(b, j), 2) + TMath::Power(k * m2->GetBinError(b, j), 2)));
				}
			}
			// peak position and width from the dphi-integrated signal
			TH1D * sigM = sig->ProjectionX("sigM", 1, nFine, "e");
			TH1D * sameM = s2->ProjectionX("sameM", 1, nFine, "e");
			const Double_t side = 0.5 * (sigM->GetBinContent(sigM->FindBin(75.)) + sigM->GetBinContent(sigM->FindBin(205.)));
			const Double_t amp = sigM->GetBinContent(sigM->FindBin(135.)) - side;
			Bool_t fitOk = kFALSE;
			if (amp > 0) {
				fPeak.SetParameters(amp, 135, 16, side, 0); fPeak.SetParErrors(std::vector<Double_t>{ 0.1 * amp, 1, 1, 0.1 * TMath::Abs(side) + 1e-3, 1e-3 }.data());
				fPeak.SetParLimits(0, 0, 5 * amp); fPeak.SetParLimits(1, 122, 148); fPeak.SetParLimits(2, 9, 28);
				TFitResultPtr r = sigM->Fit(&fPeak, "QNRS0");
				fitOk = r.Get() && r->IsValid();
			}
			if (fitOk) {
				const Double_t mean = fPeak.GetParameter(1), sigma = fPeak.GetParameter(2);
				const Int_t w1 = sigM->FindBin(mean - par.WINDOW_SIGMA * sigma), w2 = sigM->FindBin(mean + par.WINDOW_SIGMA * sigma);
				const Int_t l1 = sigM->FindBin(mean - 5 * sigma), l2 = TMath::Min(sigM->FindBin(mean - 3 * sigma), w1 - 1);
				const Int_t u1 = TMath::Max(sigM->FindBin(mean + 3 * sigma), w2 + 1), u2 = sigM->FindBin(mean + 5 * sigma);
				// yield in a range of fine dphi bins: window - sideband interpolation (exact for a linear residual)
				auto yield = [&](Int_t j1, Int_t j2, Double_t & n, Double_t & e) {
					Double_t eW, eL, eU;
					const Double_t W = sig->IntegralAndError(w1, w2, j1, j2, eW), L = sig->IntegralAndError(l1, l2, j1, j2, eL), U = sig->IntegralAndError(u1, u2, j1, j2, eU);
					const Double_t fL = 0.5 * (w2 - w1 + 1) / (l2 - l1 + 1), fU = 0.5 * (w2 - w1 + 1) / (u2 - u1 + 1);
					n = W - fL * L - fU * U;
					e = TMath::Sqrt(eW * eW + fL * fL * eL * eL + fU * fU * eU * eU);
				};
				// --- method 0: Fourier estimator on nPhi bins
				std::vector<Double_t> n(nPhi), e(nPhi);
				for (Int_t j = 0; j < nPhi; j++) yield(j * rPhi + 1, (j + 1) * rPhi, n[j], e[j]);
				Vn v0 = fourier(n, e);
				// --- method 2: quadrants centred at -180(=180), -90, 0, 90 deg; fine bin 1 starts at -180
				Vn v2;
				{
					Double_t q[4], eq[4]; // 0: around 0, 1: around 90, 2: around 180, 3: around 270
					const Int_t half = rQuad / 2;
					for (Int_t k = 0; k < 4; k++) {
						// centre of quadrant k in fine bins from -180: 0 deg -> nFine/2
						Int_t j1 = (nFine / 2 + k * rQuad - half) % nFine + 1, j2 = j1 + rQuad - 1;
						if (j2 <= nFine) yield(j1, j2, q[k], eq[k]);
						else { Double_t a, ea, b, eb; yield(j1, nFine, a, ea); yield(1, j2 - nFine, b, eb); q[k] = a + b; eq[k] = TMath::Hypot(ea, eb); }
					}
					const Double_t in = q[0] + q[2], outp = q[1] + q[3], tot = in + outp;
					if (tot > 0 && in > 0 && tot / TMath::Sqrt(eq[0] * eq[0] + eq[1] * eq[1] + eq[2] * eq[2] + eq[3] * eq[3]) > kMinSignif) {
						const Double_t eIn = TMath::Hypot(eq[0], eq[2]), eOut = TMath::Hypot(eq[1], eq[3]);
						v2.v[1] = TMath::PiOver4() * (in - outp) / tot;
						v2.e[1] = TMath::PiOver4() * 2 * TMath::Sqrt(outp * outp * eIn * eIn + in * in * eOut * eOut) / (tot * tot);
						// N0 - N180 = 4 sqrt2 v1 * c, N_total = 2 pi * c
						v2.v[0] = TMath::Pi() / (2 * TMath::Sqrt2()) * (q[0] - q[2]) / tot;
						v2.e[0] = TMath::Pi() / (2 * TMath::Sqrt2()) * TMath::Hypot(eq[0], eq[2]) / tot;
						v2.ok = kTRUE;
					}
				}
				// --- method 1: <cos n dphi>(m) of same-event pairs, signal fraction from the Gaussian
				Vn v1;
				{
					const Int_t rb = 2; // 8 MeV
					const Int_t b1 = sigM->FindBin(70. + 1e-3), b2 = sigM->FindBin(210. - 1e-3);
					const Double_t d = TMath::TwoPi() / nFine;
					Bool_t ok = v0.ok;
					for (Int_t h = 1; h <= 2 && ok; h++) {
						const Double_t sinc = TMath::Sin(0.5 * h * d) / (0.5 * h * d);
						TLinearFitter lf(3, "hyp3", "");
						lf.StoreData(kFALSE);
						Int_t np = 0;
						for (Int_t b = b1; b + rb - 1 <= b2; b += rb) {
							Double_t N = 0, C = 0, C2 = 0, S = 0;
							for (Int_t bb = b; bb < b + rb; bb++) {
								S += fPeak.GetParameter(0) * TMath::Gaus(sameM->GetBinCenter(bb), mean, sigma);
								for (Int_t j = 1; j <= nFine; j++) {
									const Double_t w = s2->GetBinContent(bb, j), cs = TMath::Cos(h * (-TMath::Pi() + (j - 0.5) * d));
									N += w; C += w * cs; C2 += w * cs * cs;
								}
							}
							if (N < 20) continue;
							const Double_t mcos = C / N, var = (C2 / N - mcos * mcos) / N;
							const Double_t fS = TMath::Min(TMath::Max(S / N, 0.), 1.), mm = (sameM->GetBinCenter(b) + 0.5 * (rb - 1) * sameM->GetBinWidth(b) - 135.) / 100.;
							Double_t x[3] = { fS, 1 - fS, (1 - fS) * mm };
							lf.AddPoint(x, mcos / sinc, TMath::Sqrt(var) / sinc);
							np++;
						}
						// hyp3: p0 + p1*x0 + p2*x1 + p3*x2 -> fix the constant to 0
						lf.FixParameter(0, 0);
						if (np < 6 || lf.Eval() != 0) { ok = kFALSE; break; }
						v1.v[h - 1] = lf.GetParameter(1); v1.e[h - 1] = lf.GetParError(1);
					}
					v1.ok = ok;
				}
				Vn * all[kMethods] = { &v0, &v1, &v2 };
				for (Int_t m = 0; m < kMethods; m++) if (all[m]->ok) for (Int_t h = 0; h < 2; h++) {
					hV[m][h][c]->SetBinContent(iy + 1, ipt + 1, all[m]->v[h] / res[h]);
					hV[m][h][c]->SetBinError(iy + 1, ipt + 1, all[m]->e[h] / res[h]);
				}
				// normalised dN/dphi with the Fourier curve
				can.cd(iy * nPt + ipt + 1);
				TH1D * hPhi = new TH1D(Form("hPhi_c%d_pt%d_y%d", c, ipt, iy), ";#phi-#Psi_{EP} [deg];1/N dN/d#phi", nPhi, -180, 180);
				Double_t tot = 0;
				for (Int_t j = 0; j < nPhi; j++) tot += n[j];
				if (tot > 0 && v0.ok) {
					for (Int_t j = 0; j < nPhi; j++) { hPhi->SetBinContent(j + 1, n[j] / tot * nPhi); hPhi->SetBinError(j + 1, e[j] / tot * nPhi); }
					hPhi->SetMinimum(0.5); hPhi->SetMaximum(1.5); hPhi->Draw("e");
					TF1 * fc = new TF1(Form("fc_c%d_pt%d_y%d", c, ipt, iy), "1+2*[0]*cos(x*TMath::DegToRad())+2*[1]*cos(2*x*TMath::DegToRad())", -180, 180);
					fc->SetParameters(v0.v[0], v0.v[1]); fc->Draw("same");
					tex.DrawLatex(0.15, 0.85, Form("p_{t}%d y%d: v_{1}^{obs}=%.3f#pm%.3f v_{2}^{obs}=%.3f#pm%.3f", ipt, iy, v0.v[0], v0.e[0], v0.v[1], v0.e[1]));
					out->cd(); hPhi->Write();
				}
			}
			delete s2; delete m2; delete sig; delete sigM; delete sameM;
		}
		can.SaveAs(pdf);
		out->cd();
		for (Int_t m = 0; m < kMethods; m++) for (Int_t h = 0; h < 2; h++) hV[m][h][c]->Write();
		// generated flow (simulation closure)
		for (Int_t h = 1; h <= 2; h++) {
			TProfile2D * g = (TProfile2D *) in->Get(Form("hGenV%d_cent%d", h, c));
			if (!g) continue;
			TProfile2D * gr = g->Rebin2D(kFlowBins[2] / nPt, kFlowBins[3] / nY, Form("hGenV%d_c%d", h, c)); // x: pt, y: y_cm
			out->cd(); gr->Write();
		}
	}
	can.SaveAs(pdf + "]");

	// summary: v1(y) and v2(y) in pt bins, three methods
	const TString pdf2 = outdir + "/flow_" + tag + "_summary.pdf";
	can.SaveAs(pdf2 + "[");
	const Int_t col[kMethods] = { kBlack, kRed + 1, kBlue + 1 }, mk[kMethods] = { 20, 21, 22 };
	for (Int_t c = 0; c < kCent; c++) for (Int_t h = 0; h < 2; h++) {
		can.Clear(); can.Divide(nPt / 2 + nPt % 2, 2);
		for (Int_t ipt = 0; ipt < nPt; ipt++) {
			can.cd(ipt + 1);
			for (Int_t m = 0; m < kMethods; m++) {
				TH1D * p = hV[m][h][c]->ProjectionX(Form("pV%d_%s_c%d_pt%d", h + 1, kMethodName[m], c, ipt), ipt + 1, ipt + 1, "e");
				p->SetLineColor(col[m]); p->SetMarkerColor(col[m]); p->SetMarkerStyle(mk[m]);
				p->SetMinimum(h == 0 ? -0.4 : -0.3); p->SetMaximum(h == 0 ? 0.4 : 0.3);
				p->SetTitle(Form("%d0-%d0%%, %.0f < p_{t} < %.0f MeV/c;y_{cm};v_{%d}", c, c + 1, kFlowMin[2] + ipt * (kFlowMax[2] - kFlowMin[2]) / nPt,
				                 kFlowMin[2] + (ipt + 1) * (kFlowMax[2] - kFlowMin[2]) / nPt, h + 1));
				p->Draw(m ? "e1 same" : "e1");
			}
			TProfile2D * g = (TProfile2D *) out->Get(Form("hGenV%d_c%d", h + 1, c));
			if (g && isSim) { TH1D * pg = g->ProjectionY(Form("pg%d_%d_%d", h, c, ipt), ipt + 1, ipt + 1); pg->SetLineColor(kGreen + 2); pg->SetLineWidth(2); pg->Draw("hist same"); }
		}
		can.SaveAs(pdf2);
	}
	can.SaveAs(pdf2 + "]");
	out->cd(); hRes->Write();
	out->Close();
}
