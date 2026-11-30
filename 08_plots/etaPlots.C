// Final eta plots: invariant mass, pt spectra with thermal fits, dN/dy, eta/pi0 (pt and centrality), N/A_part, flow.
//   root -l -b -q 'etaPlots.C+("<ana dir>","<out dir>")'
// Inputs: <ana>/eta_systematics.root, <ana>/systematics.root, <ana>/REF/{eta.root, etaFlow.root, yields.root, sim.root, flow_exp.root}
#include "PlotStyle.h"
#include "TVectorD.h"
#include "TH3F.h"

const Double_t kMEta = 547.862;
// isotropic thermal source averaged over 0.05 < y_cm < 1.05 (as 06_eta/eta.C)
Double_t thermal(Double_t * x, Double_t * p)
{
	Double_t sum = 0; const Int_t n = 20;
	for (Int_t i = 0; i < n; i++) { const Double_t y = 0.05 + (i + 0.5) / n, mt = TMath::Sqrt(x[0] * x[0] + p[2] * p[2]); sum += x[0] * mt * TMath::CosH(y) * TMath::Exp(-(mt * TMath::CosH(y) - p[2]) / p[1]); }
	return p[0] * sum / n;
}

void massPanel(TFile * fe, const TString & tag, const TString & label)
{
	TH1D * d = (TH1D *) fe->Get("hEtaSub_" + tag), * g = (TH1D *) fe->Get("hEtaSig_" + tag); TVectorD * v = (TVectorD *) fe->Get("etaFit_" + tag);
	if (!d || !g || !v) return;
	pad(0.18, 0.13);
	d = (TH1D *) d->Clone("d_" + tag); d->Scale(1e-3); g = (TH1D *) g->Clone("g_" + tag); g->Scale(1e-3);
	d->GetXaxis()->SetRangeUser(340, 860); st(d, kBlack, 20, 0.8); d->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];same - background [10^{3} / 20 MeV/c^{2}]");
	for (TAxis * a : { d->GetXaxis(), d->GetYaxis() }) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); } d->GetYaxis()->SetTitleOffset(1.6);
	Double_t lo = 0, hi = 0; for (Int_t b = d->FindBin(341.); b <= d->FindBin(859.); b++) { lo = TMath::Min(lo, d->GetBinContent(b) - d->GetBinError(b)); hi = TMath::Max(hi, d->GetBinContent(b) + d->GetBinError(b)); }
	d->SetMinimum(lo - 0.1 * (hi - lo)); d->SetMaximum(hi + 0.85 * (hi - lo)); d->Draw("e1 x0");
	g->SetLineColor(colC(1)); g->SetLineWidth(2); g->Draw("hist c same");
	TLine l0; l0.SetLineStyle(3); l0.DrawLine(340, 0, 860, 0);
	const TVectorD & x = *v;
	text(0.22, 0.88, label, 0.05);
	const Double_t ts = 0.042;
	text(0.94, 0.88, Form("N = %.0f #pm %.0f", x[0], x[1]), ts, 31); text(0.94, 0.83, Form("%.1f#sigma", x[0] / x[1]), ts, 31);
	text(0.94, 0.78, Form("#chi^{2}/ndf = %.0f/%.0f", x[2], x[3]), ts, 31); text(0.94, 0.73, Form("#mu = %.1f MeV/c^{2}", x[4]), ts, 31);
	if (x.GetNrows() >= 7) { text(0.94, 0.68, Form("#sigma = %.1f MeV/c^{2}", x[5]), ts, 31); text(0.94, 0.63, Form("S/B = %.4f", x[6]), ts, 31); }
}

// pi0 d2N/dpt dy (0-30 %) averaged over 0.05 < y_cm < 1.05 in [p0, p1]: measured box, SMASH factor to the eta rapidity range
Bool_t pi0Avg(TFile * fs, TH3F * hg, TH1 * hEv, Double_t p0, Double_t p1, Double_t & pi, Double_t & epi, Double_t & eps)
{
	Double_t epi2 = 0, epis = 0, nev = 0; pi = 0;
	for (Int_t c2 = 0; c2 < kC; c2++) {
		TH2 * h = (TH2 *) fs->Get(Form("hYield_c%d", c2)), * hsy = (TH2 *) fs->Get(Form("hYield_c%d_sys", c2)); Double_t v = 0, e2 = 0, es = 0, gm = 0;
		for (Int_t iy = 1; iy <= h->GetNbinsX(); iy++) for (Int_t ip = h->GetYaxis()->FindBin(p0 + 1); ip <= h->GetYaxis()->FindBin(p1 - 1); ip++) if (h->GetBinContent(iy, ip) > 0) {
			const Double_t w = h->GetXaxis()->GetBinWidth(iy) * h->GetYaxis()->GetBinWidth(ip); v += h->GetBinContent(iy, ip) * w; e2 += TMath::Power(h->GetBinError(iy, ip) * w, 2); es += hsy->GetBinError(iy, ip) * w;
			gm += hg->Integral(hg->GetXaxis()->FindBin(h->GetYaxis()->GetBinLowEdge(ip) + 1e-3), hg->GetXaxis()->FindBin(h->GetYaxis()->GetBinUpEdge(ip) - 1e-3), hg->GetYaxis()->FindBin(h->GetXaxis()->GetBinLowEdge(iy) + 1e-4), hg->GetYaxis()->FindBin(h->GetXaxis()->GetBinUpEdge(iy) - 1e-4), c2 + 1, c2 + 1); }
		const Double_t gAll = hg->Integral(hg->GetXaxis()->FindBin(p0 + 1e-3), hg->GetXaxis()->FindBin(p1 - 1e-3), hg->GetYaxis()->FindBin(0.05 + 1e-4), hg->GetYaxis()->FindBin(1.05 - 1e-4), c2 + 1, c2 + 1);
		if (gm <= 0) continue;
		const Double_t k = gAll / gm / ((p1 - p0) * 1.0), n = hEv->GetBinContent(c2 + 1);
		pi += n * v * k; epi2 += TMath::Power(n * TMath::Sqrt(e2) * k, 2); epis += n * es * k; nev += n;
	}
	if (pi <= 0) return kFALSE;
	pi /= nev; epi = TMath::Sqrt(epi2) / nev; eps = epis / nev; return kTRUE;
}

void etaPlots(TString ana, TString outDir)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
	gOut = outDir; gSystem->mkdir(outDir, kTRUE); gTex = new TLatex(); gTex->SetNDC(); gTex->SetTextFont(42);
	TFile * fe = TFile::Open(ana + "/REF/eta.root"), * fes = TFile::Open(ana + "/eta_systematics.root"), * fs = TFile::Open(ana + "/systematics.root");
	TFile * fy = TFile::Open(ana + "/REF/yields.root"), * fsim = TFile::Open(ana + "/REF/sim.root"), * ff = TFile::Open(ana + "/REF/etaFlow.root");
	if (!fe || !fes || !fs) { std::cerr << "etaPlots: missing input" << std::endl; return; }
	// ---- invariant mass: centrality classes and 0-30 %; pt bins (0-30 %)
	{
		TCanvas c("cEM", "", 1600, 450); c.Divide(4, 1);
		const char * tg[4] = { "c0", "c1", "c2", "all" }, * lb[4] = { "0-10%", "10-20%", "20-30%", "0-30%" };
		for (Int_t k = 0; k < 4; k++) { c.cd(k + 1); massPanel(fe, tg[k], lb[k]); }
		save(c, "eta_mass");
		TCanvas c2("cEMp", "", 1600, 450); c2.Divide(4, 1);
		for (Int_t k = 0; k < 4; k++) { c2.cd(k + 1); massPanel(fe, Form("pt%d", k + 1), Form("0-30%%, %d-%d MeV/c", 200 * k, 200 * k + 200)); }
		save(c2, "eta_mass_pt");
		TCanvas c3("cEMy", "", 1600, 450); c3.Divide(4, 1);
		for (Int_t k = 0; k < 4; k++) { c3.cd(k + 1); massPanel(fe, Form("y%d", k + 1), Form("0-30%%, %.2f < y_{cm} < %.2f", 0.05 + 0.2 * k, 0.25 + 0.2 * k)); }
		save(c3, "eta_mass_y");
	}
	// ---- pt spectra (0.05 < y_cm < 1.05) with thermal fits: per centrality (x 10^k) and 0-30 %
	{
		TCanvas c("cEP", "", 800, 800); pad(0.16, 0.12); c.SetLogy();
		frame("frEP", ";p_{t} [MeV/c];d^{2}N/dp_{t}dy_{cm} [(MeV/c)^{-1}]", 0, 1000, 1e-9, 1e-2)->GetXaxis()->SetNdivisions(505);
		TLegend * l = leg(0.3, 0.74, 0.93, 0.94, 0.03);
		const char * nm[4] = { "hEtaPt_c0", "hEtaPt_c1", "hEtaPt_c2", "hEtaPt" }; const char * lb[4] = { "0-10%", "10-20%", "20-30%", "0-30%" };
		TH1 * hT = (TH1 *) fe->Get("hEtaT");
		for (Int_t k = 3; k >= 0; k--) {
			TH1 * h = (TH1 *) fes->Get(nm[k]), * hs = (TH1 *) fes->Get(TString(nm[k]) + "_sys"); if (!h) continue;
			const Double_t sc = k == 3 ? 1 : TMath::Power(10., -(k + 1)); // 0-30 % unscaled; classes x 10^-1, 10^-2, 10^-3
			const Int_t col = k == 3 ? kBlack : colC(k);
			TGraphErrors * g = new TGraphErrors();
			for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) > 0) { const Double_t x = h->GetBinCenter(b) + (k - 1.5) * 8, v = h->GetBinContent(b) * sc;
				g->SetPoint(g->GetN(), x, v); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b) * sc); box(x, v, 20, (hs ? hs->GetBinError(b) : 0) * sc, col, kTRUE); }
			stg(g, col, k == 3 ? 20 : 21 + k); g->Draw("p same");
			TF1 * f = new TF1(Form("fTh%d", k), thermal, 0, 1000, 3); f->SetParameters(1e-9, 90); f->FixParameter(2, kMEta); f->SetParLimits(1, 30, 300);
			if (hT && hT->GetBinContent(k + 1) > 0) f->FixParameter(1, hT->GetBinContent(k + 1)); // inverse slope of 06_eta/eta.C (bin-integrated fit)
			TGraphErrors * gf = (TGraphErrors *) g->Clone(); for (Int_t i = 0; i < gf->GetN(); i++) gf->SetPoint(i, h->GetBinCenter(h->FindBin(g->GetX()[i])), g->GetY()[i]);
			gf->Fit(f, "QN0"); f->SetLineColor(col); f->SetLineStyle(2); f->SetLineWidth(2); f->Draw("same");
			l->AddEntry(g, Form("%s%s, T = %.0f #pm %.0f MeV", lb[k], k == 3 ? "" : Form(" (#times10^{-%d})", k + 1), f->GetParameter(1), hT ? hT->GetBinError(k + 1) : f->GetParError(1)), "p");
			printf("eta pt spectrum %s: T = %.0f +- %.0f MeV (06_eta/eta.C), normalisation fit chi2/ndf %.1f/%d\n", lb[k], hT ? hT->GetBinContent(k + 1) : 0., hT ? hT->GetBinError(k + 1) : 0., f->GetChisquare(), f->GetNDF());
		}
		l->Draw();
		save(c, "eta_pt_spectra");
	}
	// ---- dN/dy (0-30 %), reflected; SMASH shape scaled to N(4pi)
	{
		TCanvas c("cEY", "", 800, 650); pad(0.15, 0.13);
		TH1 * h = (TH1 *) fes->Get("hEtadNdy"), * hs = (TH1 *) fes->Get("hEtadNdy_sys"), * m = (TH1 *) fes->Get("hEtaMult");
		frame("frEY", ";y_{cm};dN/dy_{cm}", -1.3, 1.3, 0, 0.2);
		TGraphErrors * g = new TGraphErrors(), * gr = new TGraphErrors();
		for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) > 0) { const Double_t y = h->GetBinCenter(b), v = h->GetBinContent(b);
			g->SetPoint(g->GetN(), y, v); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b)); gr->SetPoint(gr->GetN(), -y, v); gr->SetPointError(gr->GetN() - 1, 0, h->GetBinError(b));
			box(y, v, 0.04, hs->GetBinError(b), kBlack, kTRUE); box(-y, v, 0.04, hs->GetBinError(b), kBlack, kTRUE); }
		TLegend * l = leg(0.62, 0.75, 0.95, 0.93, 0.04);
		TH3F * hg = fsim ? (TH3F *) fsim->Get("hGenEta") : nullptr;
		if (hg) { TH1D * gy = hg->ProjectionY("gyEta", 0, -1, 0, -1); gy->Rebin(10); gy->Scale(m->GetBinContent(4) / hg->Integral() / gy->GetBinWidth(1));
			gy->SetLineColor(kGray + 2); gy->SetLineStyle(2); gy->SetLineWidth(2); gy->Draw("hist c same"); l->AddEntry(gy, kSimLabel + " shape", "l"); }
		stg(g, kBlack, 20); stg(gr, kBlack, 24); g->Draw("p same"); gr->Draw("p same"); l->AddEntry(g, "#eta, 0-30%", "p"); l->Draw();
		// rapidity width: Gaussian fit to measured and reflected points
		TGraphErrors * gb = new TGraphErrors(); for (Int_t i = 0; i < g->GetN(); i++) { gb->SetPoint(gb->GetN(), g->GetX()[i], g->GetY()[i]); gb->SetPointError(gb->GetN() - 1, 0, g->GetEY()[i]); }
		TF1 fg("fgY", "[0]*exp(-0.5*x*x/([1]*[1]))", -1.1, 1.1); fg.SetParameters(0.13, 0.5); gb->Fit(&fg, "QN0");
		printf("eta dN/dy (0-30%%): Gaussian width sigma_y = %.2f +- %.2f, dN/dy(0) = %.3f +- %.3f, integral %.3f (chi2/ndf %.1f/%d)\n", fg.GetParameter(1), fg.GetParError(1), fg.GetParameter(0), fg.GetParError(0), fg.GetParameter(0) * fg.GetParameter(1) * TMath::Sqrt(TMath::TwoPi()), fg.GetChisquare(), fg.GetNDF());
		save(c, "eta_dNdy");
	}
	// ---- eta/pi0 vs pt (0-30 %, 0.05 < y_cm < 1.05): pi0 from the measured box, SMASH extrapolation to the eta rapidity range; m_t-scaling fit
	{
		TH1 * he = (TH1 *) fes->Get("hEtaPt"), * hes = (TH1 *) fes->Get("hEtaPt_sys");
		TH1 * hEv = fy ? (TH1 *) fy->Get("hEvents_exp") : nullptr; TH3F * hg = fsim ? (TH3F *) fsim->Get("hGenPi0") : nullptr;
		TCanvas c("cER", "", 1400, 600); c.Divide(2, 1);
		c.cd(1); pad(0.16, 0.13);
		frame("frER", ";p_{t} [MeV/c];#eta/#pi^{0}", 0, 900, 0, 0.25);
		TGraphErrors * g = new TGraphErrors();
		if (hEv && hg) for (Int_t b = 2; b <= 4; b++) { // 200-800 MeV/c
			const Double_t p0 = he->GetXaxis()->GetBinLowEdge(b), p1 = he->GetXaxis()->GetBinUpEdge(b);
			Double_t pi, epi, eps; if (!pi0Avg(fs, hg, hEv, p0, p1, pi, epi, eps)) continue;
			const Double_t r = he->GetBinContent(b) / pi, er = r * TMath::Hypot(he->GetBinError(b) / he->GetBinContent(b), epi / pi), ers = r * TMath::Hypot(hes->GetBinError(b) / he->GetBinContent(b), eps / pi);
			g->SetPoint(g->GetN(), 0.5 * (p0 + p1), r); g->SetPointError(g->GetN() - 1, 0, er); box(0.5 * (p0 + p1), r, 25, ers, kBlack, kTRUE);
			printf("eta/pi0 (0-30%%, %.0f-%.0f MeV/c): %.4f +- %.4f +- %.4f\n", p0, p1, r, er, ers);
		}
		stg(g, kBlack, 20, 1.2); g->Draw("p same");
		// m_t scaling: common thermal source (T = 86 MeV) averaged over 0.05 < y_cm < 1.05, R = eta/pi0 at equal m_t
		TF1 * fm = new TF1("fMt", [](Double_t * x, Double_t * p) { Double_t se = 0, sp = 0; for (Int_t i = 0; i < 20; i++) { const Double_t ch = TMath::CosH(0.05 + (i + 0.5) / 20), me = TMath::Hypot(x[0], kMEta) * ch, mp = TMath::Hypot(x[0], kMPi) * ch; se += me * TMath::Exp(-me / 86.); sp += mp * TMath::Exp(-mp / 86.); } return p[0] * se / sp; }, 50, 900, 1);
		fm->SetParameter(0, 0.5); g->Fit(fm, "QN0"); fm->SetLineColor(colC(0)); fm->SetLineStyle(2); fm->SetLineWidth(2); fm->Draw("same");
		printf("m_t scaling fit (T = 86 MeV, y-averaged): R = %.2f +- %.2f (chi2/ndf %.1f/%d)\n", fm->GetParameter(0), fm->GetParError(0), fm->GetChisquare(), fm->GetNDF());
		TLegend * l = leg(0.2, 0.75, 0.6, 0.92, 0.042); l->AddEntry(g, "0-30%", "p"); l->AddEntry(fm, Form("m_{t} scaling #times %.2f #pm %.2f", fm->GetParameter(0), fm->GetParError(0)), "l"); l->Draw();
		// integrated (4pi) vs A_part
		c.cd(2); pad(0.16, 0.13);
		TH1 * hr = (TH1 *) fes->Get("hEtaPi0"), * hrs = (TH1 *) fes->Get("hEtaPi0_sys");
		frame("frER2", ";#LTA_{part}#GT;#eta/#pi^{0} (4#pi)", 50, 190, 0, 0.035);
		box(120, hr->GetBinContent(4), 70, hrs->GetBinError(4), kGray, kTRUE);
		TLine lr; lr.SetLineColor(kGray + 2); lr.SetLineStyle(2); lr.DrawLine(50, hr->GetBinContent(4), 190, hr->GetBinContent(4));
		TGraphErrors * gc = new TGraphErrors();
		for (Int_t i = 0; i < kC; i++) { gc->SetPoint(i, aPart[i], hr->GetBinContent(i + 1)); gc->SetPointError(i, eAPart[i], hr->GetBinError(i + 1)); box(aPart[i], hr->GetBinContent(i + 1), 3, hrs->GetBinError(i + 1), colC(i), kTRUE); }
		stg(gc, kBlack, 20, 1.2); gc->Draw("p same");
		TLegend * l2 = leg(0.2, 0.78, 0.6, 0.92, 0.042); l2->AddEntry(gc, "0-10, 10-20, 20-30%", "p"); TBox * bx = new TBox(); bx->SetFillColorAlpha(kGray, 0.3); l2->AddEntry(bx, "0-30%", "f"); l2->Draw();
		save(c, "eta_pi0_ratio");
	}
	// ---- transverse-mass spectra (0-30 %, 0.05 < y_cm < 1.05): 1/m_t^2 d2N/dm_t dy of pi0 and eta
	{
		TH1 * he = (TH1 *) fes->Get("hEtaPt"), * hes = (TH1 *) fes->Get("hEtaPt_sys"); TH1 * hT = (TH1 *) fe->Get("hEtaT");
		TH1 * hEv = fy ? (TH1 *) fy->Get("hEvents_exp") : nullptr; TH3F * hg = fsim ? (TH3F *) fsim->Get("hGenPi0") : nullptr;
		if (hEv && hg) {
			TCanvas c("cMT", "", 800, 750); pad(0.17, 0.12); c.SetLogy();
			frame("frMT", ";m_{t} [MeV/c^{2}];1/m_{t}^{2} d^{2}N/dm_{t}dy_{cm} [(MeV/c^{2})^{-3}]", 100, 1000, 2e-12, 2e-6)->GetYaxis()->SetTitleOffset(1.55);
			TGraphErrors * gp = new TGraphErrors(), * ge = new TGraphErrors();
			for (Double_t p0 = 150; p0 < 799; p0 += 50) { Double_t pi, epi, eps; if (!pi0Avg(fs, hg, hEv, p0, p0 + 50, pi, epi, eps)) continue;
				const Double_t pt = p0 + 25, mt = TMath::Hypot(pt, kMPi), k = 1. / (pt * mt);
				gp->SetPoint(gp->GetN(), mt, pi * k); gp->SetPointError(gp->GetN() - 1, 0, epi * k); box(mt, pi * k, 10, eps * k, colC(0), kTRUE); }
			TF1 ft("ftE", thermal, 0, 1000, 3); ft.SetParameters(1, hT ? hT->GetBinContent(4) : 86., kMEta);
			for (Int_t b = 1; b <= he->GetNbinsX(); b++) if (he->GetBinContent(b) > 0) { // bin-centre correction with the thermal fit
				const Double_t pt = he->GetBinCenter(b), mt = TMath::Hypot(pt, kMEta), k = ft.Eval(pt) / (ft.Integral(he->GetXaxis()->GetBinLowEdge(b), he->GetXaxis()->GetBinUpEdge(b)) / he->GetBinWidth(b)) / (pt * mt);
				ge->SetPoint(ge->GetN(), mt, he->GetBinContent(b) * k); ge->SetPointError(ge->GetN() - 1, 0, he->GetBinError(b) * k); box(mt, he->GetBinContent(b) * k, 10, hes->GetBinError(b) * k, colC(1), kTRUE); }
			TF1 * fx = new TF1("fMtPi", "[0]*exp(-x/[1])", kMEta, 1000); fx->SetParameters(1e-6, 80); gp->Fit(fx, "QN0R"); fx->SetLineColor(colC(0)); fx->SetLineStyle(2); fx->SetLineWidth(2); fx->Draw("same");
			TF1 * fxe = new TF1("fMtEta", "[0]*exp(-x/[1])", kMEta, 1000); fxe->SetParameters(1e-6, 80); ge->Fit(fxe, "QN0R");
			stg(gp, colC(0), 20, 1.1); stg(ge, colC(1), 21, 1.2); gp->Draw("p same"); ge->Draw("p same");
			TLegend * l = leg(0.55, 0.74, 0.93, 0.92, 0.045); l->AddEntry(gp, "#pi^{0}", "p"); l->AddEntry(ge, "#eta", "p"); l->Draw(); text(0.22, 0.2, kLabel + ", 0-30%", 0.045);
			printf("m_t spectra (0-30%%): pi0 slope for m_t > m_eta T = %.1f +- %.1f MeV (chi2/ndf %.1f/%d), eta slope T = %.1f +- %.1f MeV\n", fx->GetParameter(1), fx->GetParError(1), fx->GetChisquare(), fx->GetNDF(), fxe->GetParameter(1), fxe->GetParError(1));
			Double_t sw = 0, sr = 0;
			for (Int_t i = 0; i < ge->GetN(); i++) { const Double_t r = ge->GetY()[i] / fx->Eval(ge->GetX()[i]), er = ge->GetEY()[i] / fx->Eval(ge->GetX()[i]);
				printf("  eta/pi0 at m_t = %.0f MeV: %.2f +- %.2f (stat)\n", ge->GetX()[i], r, er); if (er > 0) { sw += 1 / (er * er); sr += r / (er * er); } }
			if (sw > 0) printf("  eta/pi0 at equal m_t (weighted mean): %.2f +- %.2f (stat)\n", sr / sw, 1 / TMath::Sqrt(sw));
			save(c, "eta_pi0_mt");
		}
	}
	// ---- multiplicity per participant (eta and pi0), power law in A_part
	{
		TH1 * he = (TH1 *) fes->Get("hEtaMult"), * hes = (TH1 *) fes->Get("hEtaMult_sys"), * hp = (TH1 *) fs->Get("hMult"), * hps = (TH1 *) fs->Get("hMult_sys");
		TCanvas c("cEA", "", 1400, 600); c.Divide(2, 1);
		for (Int_t k = 0; k < 2; k++) {
			c.cd(k + 1); pad(0.17, 0.13);
			TH1 * h = k ? he : hp, * hs = k ? hes : hps; const Double_t sc = k ? 1e3 : 1;
			frame(Form("frEA%d", k), k ? ";#LTA_{part}#GT;N_{#eta}(4#pi) / #LTA_{part}#GT [10^{-3}]" : ";#LTA_{part}#GT;N_{#pi^{0}}(4#pi) / #LTA_{part}#GT", 50, 190, 0, k ? 2.2 : 0.1);
			TGraphErrors * g = new TGraphErrors(), * gn = new TGraphErrors();
			for (Int_t i = 0; i < kC; i++) { const Double_t y = h->GetBinContent(i + 1) / aPart[i] * sc;
				g->SetPoint(i, aPart[i], y); g->SetPointError(i, eAPart[i], h->GetBinError(i + 1) / aPart[i] * sc); box(aPart[i], y, 3, hs->GetBinError(i + 1) / aPart[i] * sc, colC(i), kTRUE);
				gn->SetPoint(i, aPart[i], h->GetBinContent(i + 1)); gn->SetPointError(i, 0, TMath::Hypot(h->GetBinError(i + 1), 0.)); }
			TF1 fa("fa", "[0]*pow(x,[1])", 50, 200); fa.SetParameters(0.05, 1.1); gn->Fit(&fa, "QN0");
			printf("%s: M ~ A_part^alpha, alpha = %.2f +- %.2f (stat errors)\n", k ? "eta" : "pi0", fa.GetParameter(1), fa.GetParError(1));
			TF1 * fd = new TF1(Form("fd%d", k), Form("%g*pow(x,%g-1)", fa.GetParameter(0) * sc, fa.GetParameter(1)), 60, 180); fd->SetLineColor(kGray + 2); fd->SetLineStyle(2); fd->Draw("same");
			stg(g, kBlack, k ? 21 : 20, 1.2); g->Draw("p same");
			TLegend * l = leg(0.2, 0.18, 0.7, 0.3, 0.042); l->AddEntry(g, k ? "#eta #rightarrow #gamma#gamma" : "#pi^{0} #rightarrow #gamma#gamma", "p"); l->AddEntry(fd, Form("#propto A_{part}^{#alpha}, #alpha = %.2f #pm %.2f", fa.GetParameter(1), fa.GetParError(1)), "l"); l->Draw();
		}
		save(c, "eta_pi0_apart");
	}
	// ---- eta flow (invariant-mass method, 0-30 %) with pi0 from the same pairs (both photons > 200 MeV)
	if (ff) {
		TCanvas c("cEF", "", 1800, 600); c.Divide(3, 1);
		const char * what[3] = { "y", "pt", "int" };
		for (Int_t k = 0; k < 3; k++) {
			c.cd(k + 1); pad(0.16, 0.13);
			const Int_t n = k == 1 ? 2 : k == 0 ? 1 : 0; // v1(y), v2(pt), integrated v1 and v2 vs centrality
			if (k < 2) frame(Form("frEF%d", k), k ? ";p_{t} [MeV/c];v_{2}" : ";y_{cm};v_{1}", k ? 0 : 0.05, k ? 1000 : 0.85, -1.3, 1.3);
			else frame("frEF2", ";#LTA_{part}#GT;v_{n} (0.05 < y_{cm} < 0.85)", 50, 190, -1.0, 1.0);
			TLine l0; l0.SetLineStyle(3); l0.DrawLine(k == 1 ? 0 : k == 0 ? 0.05 : 50, 0, k == 1 ? 1000 : k == 0 ? 0.85 : 190, 0);
			TLegend * l = leg(0.2, k == 2 ? 0.8 : 0.76, k == 2 ? 0.9 : 0.7, 0.93, 0.042); if (k == 2) l->SetNColumns(2);
			for (Int_t m = 0; m < 2; m++) for (Int_t nn = 1; nn <= 2; nn++) {
				if (k < 2 && nn != n) continue;
				TH1 * h = (TH1 *) ff->Get(Form("h%sV%d_%s", m ? "Pi0" : "Eta", nn, what[k])), * hs = (TH1 *) ff->Get(Form("h%sV%d_%s_sys", m ? "Pi0" : "Eta", nn, what[k]));
				if (!h) continue;
				TGraphErrors * g = new TGraphErrors(); const Int_t col = m ? kGray + 1 : nn == 1 ? colC(0) : colC(1);
				for (Int_t b = 1; b <= (k == 2 ? 3 : h->GetNbinsX()); b++) if (h->GetBinError(b) > 0) {
					const Double_t x = k == 2 ? aPart[b - 1] + (nn - 1.5) * 4 : h->GetBinCenter(b) + (m - 0.5) * (k ? 15 : 0.015);
					g->SetPoint(g->GetN(), x, h->GetBinContent(b)); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b)); if (hs) box(x, h->GetBinContent(b), k == 2 ? 2 : k ? 20 : 0.02, hs->GetBinError(b), col, kFALSE); }
				stg(g, col, m ? 23 + nn : 20 + nn - 1, 1.1); g->Draw("p same");
				l->AddEntry(g, Form("%s v_{%d}", m ? "#pi^{0}" : "#eta", nn), "p");
				if (!m && k == 2) for (Int_t b = 1; b <= 4; b++) printf("eta v%d %s: %+.3f +- %.3f (stat) +- %.3f (sys)\n", nn, b < 4 ? cName[b - 1] : "0-30%", h->GetBinContent(b), h->GetBinError(b), hs ? hs->GetBinError(b) : 0.);
			}
			l->Draw();
		}
		save(c, "eta_flow");
	}
}
