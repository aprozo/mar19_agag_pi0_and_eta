// eta (and pi0 as a check) v1, v2 with the invariant-mass method, both photons > 200 MeV (sameEtaFlow_c, mixEtaFlow_c).
//   root -l -b -q 'etaFlow.C+("exp.root","sim.root","eta.root","outdir")'
// Per selection: N(m) = same-event pairs, C_n(m) = sum of cos n(phi - Psi_EP) / R_n (bin-width corrected), v_n(m) = C_n/N;
// v_n(m) = f_S(m) v_n^S + [1 - f_S(m)] (a + b m' + c m'^2), f_S = signal fraction from the fit of N(m) with mixed x pol3 + core Gaussian
// (peak from eta.root, width from the true eta pairs of the simulation); R_n per centrality from the sub-events (as 05_pi0_flow/flow.C).
// Systematic error: r.m.s. deviation for a background polynomial of order 1 and 3 and a fit range narrower by 20 %.
#include "TFile.h"
#include "THn.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TLinearFitter.h"
#include "TVectorD.h"
#include "TCanvas.h"
#include "TLatex.h"
#include "TLine.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include "Math/SpecFuncMathMore.h"
#include <vector>
#include <cstdio>

const Int_t kCent = 3;
Double_t resolution(Double_t chi, Int_t n) { const Double_t x = chi * chi / 4; return TMath::Sqrt(TMath::Pi()) / (2 * TMath::Sqrt2()) * chi * TMath::Exp(-x) * (ROOT::Math::cyl_bessel_i(0.5 * (n - 1), x) + ROOT::Math::cyl_bessel_i(0.5 * (n + 1), x)); }
void epResolution(TH1 * h, Double_t & r1, Double_t & r2)
{
	r1 = r2 = 1; if (!h || h->Integral() <= 0) return;
	Double_t sum = 0; for (Int_t b = 1; b <= h->GetNbinsX(); b++) sum += h->GetBinContent(b) * TMath::Cos(h->GetBinCenter(b) * TMath::DegToRad());
	const Double_t rSub = TMath::Sqrt(TMath::Max(sum / h->Integral(), 0.)); Double_t lo = 0, hi = 5;
	for (Int_t i = 0; i < 60; i++) { const Double_t mid = 0.5 * (lo + hi); (resolution(mid, 1) < rSub ? lo : hi) = mid; }
	const Double_t chi = TMath::Sqrt2() * 0.5 * (lo + hi); r1 = resolution(chi, 1); r2 = resolution(chi, 2);
}

struct Peak { Double_t mu, sigma, lo, hi; };
struct Sel { Int_t c1, c2; Double_t pt1, pt2, y1, y2; TString tag, label; };
struct Res { Double_t v[2] = { 0, 0 }, e[2] = { 0, 0 }, chi2[2] = { 0, 0 }, nS = 0, enS = 0, sb = 0; Int_t ndf[2] = { 0, 0 }; Bool_t ok = kFALSE; };

THnF * gS[kCent], * gM[kCent]; Double_t gR[kCent][2];
Int_t gOrdB = 2; // order of the background v_n(m) polynomial (systematic variations: 1, 3; fit range)
TH1D * gMix = nullptr; Peak gPk;
Double_t model(Double_t * x, Double_t * p)
{
	const Int_t b = gMix->FindBin(x[0]); const Double_t t = (x[0] - gPk.mu) / 100.;
	const Double_t lo = gMix->GetXaxis()->GetBinLowEdge(b), hi = gMix->GetXaxis()->GetBinUpEdge(b);
	const Double_t sig = 0.5 * (TMath::Erf((hi - gPk.mu) / (TMath::Sqrt2() * gPk.sigma)) - TMath::Erf((lo - gPk.mu) / (TMath::Sqrt2() * gPk.sigma)));
	return gMix->GetBinContent(b) * (p[0] + t * (p[1] + t * (p[2] + t * p[3]))) + p[4] * sig;
}

Res analyse(const Sel & s, const Peak & pk, TVirtualPad * padM, TVirtualPad * pad1, TVirtualPad * pad2)
{
	Res r; gPk = pk;
	TH1D * N = nullptr, * M = nullptr; TH1D * C[2] = { nullptr, nullptr }, * E2[2] = { nullptr, nullptr };
	for (Int_t c = s.c1; c <= s.c2; c++) for (THnF * h : { gS[c], gM[c] }) {
		const Bool_t same = h == gS[c];
		h->GetAxis(2)->SetRangeUser(s.pt1 + 1e-3, s.pt2 - 1e-3); h->GetAxis(3)->SetRangeUser(s.y1 + 1e-4, s.y2 - 1e-4);
		TH2D * p2 = h->Projection(1, 0, "E"); // x: mass, y: dphi
		TH1D * m = p2->ProjectionX(Form("m%d%d", c, same), 1, p2->GetNbinsY(), "e");
		if (same) {
			if (!N) { N = (TH1D *) m->Clone("N"); N->SetDirectory(0); N->Reset(); for (Int_t n = 0; n < 2; n++) { C[n] = (TH1D *) N->Clone(Form("C%d", n)); E2[n] = (TH1D *) N->Clone(Form("E%d", n)); } }
			N->Add(m);
			const Int_t nPhi = p2->GetNbinsY(); const Double_t d = TMath::TwoPi() / nPhi;
			for (Int_t n = 1; n <= 2; n++) { const Double_t sinc = TMath::Sin(0.5 * n * d) / (0.5 * n * d);
				for (Int_t b = 1; b <= p2->GetNbinsX(); b++) for (Int_t j = 1; j <= nPhi; j++) {
					const Double_t cs = TMath::Cos(n * p2->GetYaxis()->GetBinCenter(j) * TMath::DegToRad()) / sinc / gR[c][n - 1];
					C[n - 1]->AddBinContent(b, p2->GetBinContent(b, j) * cs); E2[n - 1]->AddBinContent(b, TMath::Power(p2->GetBinError(b, j), 2) * cs * cs); } }
		} else { if (!M) { M = (TH1D *) m->Clone("M"); M->SetDirectory(0); M->Reset(); } M->Add(m); }
		delete p2; delete m;
	}
	if (!N || !M) return r;
	// signal fraction: same = mixed x pol3 + core Gaussian (peak and width fixed)
	gMix = M;
	TF1 f("fN", model, pk.lo, pk.hi, 5);
	const Int_t b1 = N->FindBin(pk.lo + 1e-3), b2 = N->FindBin(pk.hi - 1e-3);
	f.SetParameters(N->Integral(b1, b2) / M->Integral(b1, b2), 0, 0, 0, 0.01 * N->Integral(N->FindBin(pk.mu - pk.sigma), N->FindBin(pk.mu + pk.sigma)));
	TFitResultPtr fr = N->Fit(&f, "QNRS0");
	if (!(fr.Get() && fr->IsValid())) return r;
	r.nS = f.GetParameter(4); r.enS = f.GetParError(4);
	TH1D * fS = (TH1D *) N->Clone("fS"); fS->Reset();
	Double_t sW = 0, bW = 0;
	for (Int_t b = b1; b <= b2; b++) { const Double_t x = N->GetBinCenter(b), tot = f.Eval(x), bg = tot - f.GetParameter(4) * 0.5 * (TMath::Erf((N->GetXaxis()->GetBinUpEdge(b) - pk.mu) / (TMath::Sqrt2() * pk.sigma)) - TMath::Erf((N->GetXaxis()->GetBinLowEdge(b) - pk.mu) / (TMath::Sqrt2() * pk.sigma)));
		fS->SetBinContent(b, tot > 0 ? (tot - bg) / tot : 0); if (TMath::Abs(x - pk.mu) < 2 * pk.sigma) { sW += tot - bg; bW += bg; } }
	r.sb = bW > 0 ? sW / bW : 0;
	// v_n(m) fit
	TH1D * V[2];
	for (Int_t n = 0; n < 2; n++) {
		V[n] = (TH1D *) N->Clone(Form("V%d_%s", n + 1, s.tag.Data())); V[n]->Reset();
		TLinearFitter lf(gOrdB + 2, Form("hyp%d", gOrdB + 2), ""); lf.StoreData(kFALSE); Int_t np = 0;
		for (Int_t b = b1; b <= b2; b++) { if (N->GetBinContent(b) <= 0) continue;
			const Double_t v = C[n]->GetBinContent(b) / N->GetBinContent(b), ev = TMath::Sqrt(E2[n]->GetBinContent(b)) / N->GetBinContent(b); // cos spread dominates (|v| << 1)
			V[n]->SetBinContent(b, v); V[n]->SetBinError(b, ev);
			const Double_t fs = fS->GetBinContent(b), mm = (N->GetBinCenter(b) - pk.mu) / 100.; Double_t x[5] = { fs, 1 - fs, (1 - fs) * mm, (1 - fs) * mm * mm, (1 - fs) * mm * mm * mm };
			lf.AddPoint(x, v, ev); np++; }
		lf.FixParameter(0, 0);
		if (np < gOrdB + 5 || lf.Eval() != 0) { delete V[n]; return r; }
		r.v[n] = lf.GetParameter(1); r.e[n] = lf.GetParError(1); r.chi2[n] = lf.GetChisquare(); r.ndf[n] = np - gOrdB - 2;
		const Double_t p0 = lf.GetParameter(1), p1 = lf.GetParameter(2), p2 = gOrdB >= 1 ? lf.GetParameter(3) : 0, p3 = gOrdB >= 2 ? lf.GetParameter(4) : 0, p4 = gOrdB >= 3 ? lf.GetParameter(5) : 0;
		TVirtualPad * pd = n ? pad2 : pad1;
		if (pd) { pd->cd(); gPad->SetLeftMargin(0.17); gPad->SetBottomMargin(0.13);
			V[n]->GetXaxis()->SetRangeUser(pk.lo, pk.hi); V[n]->SetMarkerStyle(20); V[n]->SetMarkerSize(0.7); V[n]->SetLineColor(kBlack); V[n]->SetStats(0);
			V[n]->SetTitle(Form(";M_{#gamma#gamma} [MeV/c^{2}];#LTcos %s(#phi - #Psi_{EP})#GT / R_{%d}", n ? "2" : "", n + 1));
			Double_t lo = 1e9, hi = -1e9; for (Int_t b = b1; b <= b2; b++) { lo = TMath::Min(lo, V[n]->GetBinContent(b) - V[n]->GetBinError(b)); hi = TMath::Max(hi, V[n]->GetBinContent(b) + V[n]->GetBinError(b)); }
			V[n]->SetMinimum(lo - 0.15 * (hi - lo)); V[n]->SetMaximum(hi + 0.5 * (hi - lo)); V[n]->Draw("e");
			TH1D * cv = (TH1D *) V[n]->Clone(Form("cv%d_%s", n, s.tag.Data())), * cb = (TH1D *) cv->Clone(Form("cb%d_%s", n, s.tag.Data()));
			for (Int_t b = b1; b <= b2; b++) { const Double_t fs = fS->GetBinContent(b), mm = (N->GetBinCenter(b) - pk.mu) / 100.; const Double_t vb = p1 + mm * (p2 + mm * (p3 + mm * p4)); cv->SetBinContent(b, fs * p0 + (1 - fs) * vb); cb->SetBinContent(b, vb); }
			cv->SetLineColor(kRed + 1); cv->SetLineWidth(2); cv->Draw("hist l same"); cb->SetLineColor(kGreen + 2); cb->SetLineStyle(2); cb->SetLineWidth(2); cb->Draw("hist l same");
			TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.05);
			t.DrawLatex(0.2, 0.89, s.label); t.DrawLatex(0.2, 0.82, Form("v_{%d} = %.3f #pm %.3f (%.1f#sigma)", n + 1, r.v[n], r.e[n], TMath::Abs(r.v[n]) / r.e[n]));
			t.DrawLatex(0.2, 0.75, Form("#chi^{2}/ndf = %.1f/%d", r.chi2[n], r.ndf[n]));
		}
	}
	if (padM) { padM->cd(); gPad->SetLeftMargin(0.17); gPad->SetBottomMargin(0.13);
		TH1D * d = (TH1D *) N->Clone(Form("sub_%s", s.tag.Data())); d->Reset();
		for (Int_t b = b1; b <= b2; b++) { const Double_t x = N->GetBinCenter(b); TF1 fb(f); fb.SetParameter(4, 0); d->SetBinContent(b, N->GetBinContent(b) - fb.Eval(x)); d->SetBinError(b, N->GetBinError(b)); }
		d->GetXaxis()->SetRangeUser(pk.lo, pk.hi); d->SetMarkerStyle(20); d->SetMarkerSize(0.7); d->SetLineColor(kBlack); d->SetStats(0); d->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];same - background"); d->Draw("e");
		TH1D * g = (TH1D *) d->Clone(Form("g_%s", s.tag.Data())); g->Reset(); for (Int_t b = b1; b <= b2; b++) g->SetBinContent(b, fS->GetBinContent(b) * f.Eval(N->GetBinCenter(b)));
		g->SetLineColor(kRed + 1); g->SetLineWidth(2); g->Draw("hist l same");
		TLine l0; l0.SetLineStyle(3); l0.DrawLine(pk.lo, 0, pk.hi, 0);
		TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.05); t.DrawLatex(0.2, 0.89, s.label);
		t.DrawLatex(0.55, 0.82, Form("N = %.0f #pm %.0f", r.nS, r.enS)); t.DrawLatex(0.55, 0.75, Form("S/B = %.3f", r.sb)); t.DrawLatex(0.55, 0.68, Form("%.1f#sigma", r.nS / r.enS));
	}
	r.ok = kTRUE;
	return r;
}

void etaFlow(TString expFile, TString simFile, TString etaFile, TString outdir)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gSystem->mkdir(outdir, kTRUE);
	TFile * fe = TFile::Open(expFile), * fs = TFile::Open(simFile), * fEta = TFile::Open(etaFile);
	for (Int_t c = 0; c < kCent; c++) { gS[c] = (THnF *) fe->Get(Form("sameEtaFlow_c%d", c)); gM[c] = (THnF *) fe->Get(Form("mixEtaFlow_c%d", c));
		epResolution((TH1 *) fe->Get(Form("hDeltaABcent10_%d", c)), gR[c][0], gR[c][1]); printf("cent %d: R1 = %.3f, R2 = %.3f\n", c, gR[c][0], gR[c][1]); }
	// eta core: width of the true eta pairs (simulation, both photons > 200 MeV), peak of the data fit (eta.C)
	TH1 * hPeak = fEta ? (TH1 *) fEta->Get("hEtaPeak") : nullptr;
	Double_t sigEta = 37.5;
	{ TH1D * t = nullptr; for (Int_t c = 0; c < kCent; c++) { THnF * h = (THnF *) fs->Get(Form("trueEtaEta_c%d", c)); if (!h) continue; h->GetAxis(3)->SetRangeUser(200, 5000); TH1D * p = h->Projection(0); if (!t) { t = p; t->SetDirectory(0); } else { t->Add(p); delete p; } }
	  if (t) { TF1 g("g", "gaus", 490, 610); t->Fit(&g, "QN0R"); sigEta = g.GetParameter(2); } }
	const Peak pkEta = { hPeak ? hPeak->GetBinContent(1) : 541.8, sigEta, 340, 860 }, pkPi0 = { 135, 16, 60, 260 };
	printf("eta core: peak %.1f MeV, sigma %.1f MeV\n", pkEta.mu, pkEta.sigma);
	std::vector<Sel> sels = { { 0, 2, 0, 1000, 0.05, 0.85, "all", "0-30%" } };
	for (Int_t c = 0; c < kCent; c++) sels.push_back({ c, c, 0, 1000, 0.05, 0.85, Form("c%d", c), Form("%d-%d0%%", 10 * c, c + 1) });
	const Double_t yE[5] = { 0.05, 0.25, 0.45, 0.65, 0.85 }, pE[5] = { 0, 200, 400, 600, 1000 };
	for (Int_t i = 0; i < 4; i++) sels.push_back({ 0, 2, 0, 1000, yE[i], yE[i + 1], Form("y%d", i), Form("0-30%%, %.2f < y_{cm} < %.2f", yE[i], yE[i + 1]) });
	for (Int_t i = 0; i < 4; i++) sels.push_back({ 0, 2, pE[i], pE[i + 1], 0.05, 0.85, Form("pt%d", i), Form("0-30%%, %.0f < p_{t} < %.0f MeV/c", pE[i], pE[i + 1]) });
	TFile * out = TFile::Open(outdir + "/etaFlow.root", "RECREATE");
	for (Int_t k = 0; k < 2; k++) { // 0: eta, 1: pi0 from the same histograms (check)
		const Peak & pk = k ? pkPi0 : pkEta; const char * nm = k ? "Pi0" : "Eta";
		TH1D * hInt[2], * hY[2], * hPt[2], * hs[2][3]; // hs: values with systematic errors
		for (Int_t n = 0; n < 2; n++) { hInt[n] = new TH1D(Form("h%sV%d_int", nm, n + 1), ";centBin (3: 0-30%);v_{n}", 4, 0, 4);
			hY[n] = new TH1D(Form("h%sV%d_y", nm, n + 1), ";y_{cm};v_{n}, 0-30%", 4, yE); hPt[n] = new TH1D(Form("h%sV%d_pt", nm, n + 1), ";p_{t} [MeV/c];v_{n}, 0-30%", 4, pE);
			hs[n][0] = (TH1D *) hInt[n]->Clone(TString(hInt[n]->GetName()) + "_sys"); hs[n][1] = (TH1D *) hY[n]->Clone(TString(hY[n]->GetName()) + "_sys"); hs[n][2] = (TH1D *) hPt[n]->Clone(TString(hPt[n]->GetName()) + "_sys"); }
		TCanvas can(Form("can%d", k), "", 1500, 1000); can.Divide(3, 2);
		Int_t page = 0; const TString pdf = outdir + Form("/etaFlow_%s.pdf", k ? "pi0" : "eta");
		can.SaveAs(pdf + "[");
		for (auto & s : sels) {
			can.Clear(); can.Divide(3, 1);
			const Res r = analyse(s, pk, can.cd(1), can.cd(2), can.cd(3));
			can.SaveAs(pdf);
			// systematic: background polynomial of order 1 and 3, narrower fit range; r.m.s. of the deviations
			Double_t sys[2] = { 0, 0 }; Int_t nv = 0;
			for (Int_t v = 0; v < 3 && r.ok; v++) { gOrdB = v == 0 ? 1 : v == 1 ? 3 : 2; Peak p2 = pk; if (v == 2) { const Double_t w = 0.2 * (pk.hi - pk.lo) / 2; p2.lo += w; p2.hi -= w; }
				const Res rv = analyse(s, p2, nullptr, nullptr, nullptr); gOrdB = 2; if (!rv.ok) continue; nv++; for (Int_t n = 0; n < 2; n++) sys[n] += TMath::Power(rv.v[n] - r.v[n], 2); }
			for (Int_t n = 0; n < 2; n++) sys[n] = nv ? TMath::Sqrt(sys[n] / nv) : 0;
			if (s.tag == "all") { can.SaveAs(outdir + Form("/etaFlow_%s_all.png", k ? "pi0" : "eta")); can.SaveAs(outdir + Form("/etaFlow_%s_all.pdf", k ? "pi0" : "eta")); }
			if (!r.ok) { printf("%s %s: fit failed\n", nm, s.tag.Data()); continue; }
			printf("%s %-36s N = %7.0f +- %5.0f (%.1f sigma), S/B %.4f | v1 = %+.4f +- %.4f +- %.4f (%.1f sigma stat, chi2/ndf %.1f/%d) | v2 = %+.4f +- %.4f +- %.4f (%.1f sigma, chi2/ndf %.1f/%d)\n", nm, TString(s.label).ReplaceAll("#", "").ReplaceAll("{", "").ReplaceAll("}", "").Data(),
			       r.nS, r.enS, r.nS / r.enS, r.sb, r.v[0], r.e[0], sys[0], TMath::Abs(r.v[0]) / r.e[0], r.chi2[0], r.ndf[0], r.v[1], r.e[1], sys[1], TMath::Abs(r.v[1]) / r.e[1], r.chi2[1], r.ndf[1]);
			for (Int_t n = 0; n < 2; n++) {
				TH1D * h = s.tag == "all" ? hInt[n] : s.tag.BeginsWith("c") ? hInt[n] : s.tag.BeginsWith("y") ? hY[n] : hPt[n];
				const Int_t b = s.tag == "all" ? 4 : s.tag.BeginsWith("c") ? s.c1 + 1 : TString(s.tag(s.tag.Length() - 1, 1)).Atoi() + 1;
				h->SetBinContent(b, r.v[n]); h->SetBinError(b, r.e[n]); hs[n][h == hInt[n] ? 0 : h == hY[n] ? 1 : 2]->SetBinContent(b, r.v[n]); hs[n][h == hInt[n] ? 0 : h == hY[n] ? 1 : 2]->SetBinError(b, sys[n]); }
			page++;
		}
		can.SaveAs(pdf + "]");
		out->cd(); for (Int_t n = 0; n < 2; n++) { hInt[n]->Write(); hY[n]->Write(); hPt[n]->Write(); for (Int_t k2 = 0; k2 < 3; k2++) hs[n][k2]->Write(); }
	}
	out->Close();
}
