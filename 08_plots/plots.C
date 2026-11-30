// Final pi0 plots in the thesis style (ch. 5): invariant mass, pt spectra with Boltzmann fits, inverse slopes, dN/dy,
// multiplicity per participant, v1 and v2 vs y, pt and centrality; transport models and charged pions as cross-checks.
//   root -l -b -q 'plots.C+("<ana dir>","<charged-pion dir or empty>","<model files prefix>","<out dir>"[,"<system label>"])'
// charged-pion dir: pions_pt_C0_C0.root, pi0_from_pip_pim.root, chargedPionFlow.root (cross-check; empty: none); models: <prefix>_{urqmd_cascade,urqmd_eos,gibuu}.root
#include "PlotStyle.h"

// d2N/dpt dy = dN/dy * pt mt exp(-(mt-m)/T) / [T (m^2 + 2mT + 2T^2)]   (as 04_pi0_yields/yields.C)
Double_t boltzmann(Double_t * x, Double_t * p) { const Double_t m = kMPi, T = p[1], mt = TMath::Sqrt(x[0] * x[0] + m * m); return p[0] * x[0] * mt * TMath::Exp(-(mt - m) / T) / (T * (m * m + 2 * m * T + 2 * T * T)); }
// two slopes, par: dN/dy, T1, T2/T1, fraction of the T2 component (as yields.C)
Double_t boltzmann2(Double_t * x, Double_t * p) { Double_t q1[2] = { p[0] * (1 - p[3]), p[1] }, q2[2] = { p[0] * p[3], p[1] * p[2] }; return boltzmann(x, q1) + boltzmann(x, q2); }
TString gSys, gChg, gMod; // system label, charged-pion dir, model prefix

// invariant mass: one fit directory of yields.root
struct FitDir { TH1D * same = nullptr, * bkg = nullptr, * sig = nullptr; TVectorD * v = nullptr; };
FitDir getFit(TFile * f, Int_t c, Int_t iy, Int_t ipt)
{
	FitDir d; const TString n = Form("fits/exp_c%d_y%d_p%d/", c, iy, ipt);
	d.same = (TH1D *) f->Get(n + "hSame"); d.bkg = (TH1D *) f->Get(n + "hBkg"); d.sig = (TH1D *) f->Get(n + "hSig"); d.v = (TVectorD *) f->Get(n + "fit");
	return d;
}

void massPlots(TFile * fy)
{
	// integrated over pt and y: same-event pairs with the fitted background; signal with the fitted template
	TCanvas c("cMass", "", 1500, 1000); c.Divide(3, 2);
	for (Int_t i = 0; i < kC; i++) {
		TH1D * s = (TH1D *) fy->Get(Form("exp_sameInt_c%d", i)), * b = (TH1D *) fy->Get(Form("exp_mixInt_c%d", i)), * sig = (TH1D *) fy->Get(Form("exp_sigInt_c%d", i)), * fit = (TH1D *) fy->Get(Form("exp_fitInt_c%d", i));
		if (!s || !b || !sig) continue;
		c.cd(i + 1); pad(0.17);
		s = (TH1D *) s->Clone(Form("sI%d", i)); b = (TH1D *) b->Clone(Form("bI%d", i));
		for (TH1D * h : { s, b }) h->Scale(1e-6);
		s->GetXaxis()->SetRangeUser(20, 400); st(s, kBlack, 20, 0.5); s->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];pairs / 4 MeV/c^{2} [10^{6}]"); s->SetMinimum(0); s->Draw("e");
		for (TAxis * a : { s->GetXaxis(), s->GetYaxis() }) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); } s->GetYaxis()->SetTitleOffset(1.6);
		b->SetLineColor(colC(0)); b->SetFillColorAlpha(colC(0), 0.3); b->Draw("hist same"); s->Draw("e same");
		TLegend * l = leg(0.55, 0.66, 0.92, 0.9); l->SetHeader(cName[i]); l->AddEntry(s, "same event", "p"); l->AddEntry(b, "background", "f"); l->Draw();
		c.cd(i + 4); pad(0.17);
		sig = (TH1D *) sig->Clone(Form("sigI%d", i)); sig->Scale(1e-3); sig->GetXaxis()->SetRangeUser(20, 400); st(sig, kBlack, 20, 0.5);
		sig->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];same - background [10^{3}]");
		for (TAxis * a : { sig->GetXaxis(), sig->GetYaxis() }) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); } sig->GetYaxis()->SetTitleOffset(1.6);
		sig->SetMaximum(1.7 * sig->GetBinContent(sig->FindBin(135.))); sig->Draw("e");
		TLine l0; l0.SetLineStyle(3); l0.DrawLine(20, 0, 400, 0);
		if (fit) { fit = (TH1D *) fit->Clone(Form("fI%d", i)); fit->Scale(1e-3); fit->SetLineColor(colC(1)); fit->SetLineWidth(2); fit->Draw("hist c same"); }
		TF1 g(Form("gI%d", i), "gaus", 110, 160); g.SetParameters(sig->GetMaximum(), 135, 15); sig->Fit(&g, "QN0R");
		Double_t S = 0, B = 0; for (Int_t k = sig->FindBin(g.GetParameter(1) - 2 * g.GetParameter(2)); k <= sig->FindBin(g.GetParameter(1) + 2 * g.GetParameter(2)); k++) { S += sig->GetBinContent(k) * 1e3; B += b->GetBinContent(k) * 1e6; }
		TVectorD * fp = (TVectorD *) fy->Get(Form("exp_fitIntPar_c%d", i));
		if (fp) { text(0.6, 0.88, Form("N = (%.2f #pm %.2f)#times10^{6}", (*fp)[0] * 1e-6, (*fp)[1] * 1e-6), 0.04); text(0.6, 0.83, Form("%.0f#sigma", (*fp)[0] / (*fp)[1]), 0.04); text(0.6, 0.78, Form("#chi^{2}/ndf = %.0f/%.0f", (*fp)[2], (*fp)[3]), 0.04); }
		text(0.6, 0.73, Form("#mu = %.1f MeV/c^{2}", g.GetParameter(1)), 0.04); text(0.6, 0.68, Form("#sigma = %.1f MeV/c^{2}", g.GetParameter(2)), 0.04); text(0.6, 0.63, Form("S/B = %.3f", fp ? (*fp)[4] : S / B), 0.04);
		printf("mass %s: mu %.2f sigma %.2f S/B(2 sigma) %.4f\n", cName[i], g.GetParameter(1), g.GetParameter(2), S / B);
	}
	save(c, "pi0_mass_integrated");
	// examples: one rapidity bin, 16 pt bins (signal with the fitted template; same-event pairs with the background)
	for (Int_t i = 0; i < kC; i++) for (Int_t kind = 0; kind < 2; kind++) {
		const Int_t iy = 3; // 0.35 < y_cm < 0.45
		TCanvas c2(Form("cEx%d%d", i, kind), "", 1600, 1400); c2.Divide(4, 4, 0.001, 0.001);
		for (Int_t k = 0; k < 16; k++) {
			const Int_t ipt = 3 + k; FitDir d = getFit(fy, i, iy, ipt);
			c2.cd(k + 1); pad(0.16, 0.13, 0.03, 0.03);
			if (!d.same || !d.v) continue;
			if (kind == 0) {
				TH1D * h = (TH1D *) d.same->Clone(Form("ex%d%d_%d", i, kind, k)); h->Add(d.bkg, -1); h->GetXaxis()->SetRangeUser(40, 290); st(h, kBlack, 20, 0.5);
				h->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];same - background"); h->SetMaximum(2.0 * TMath::Max(h->GetBinContent(h->FindBin(135.)), 1.)); h->SetMinimum(-0.35 * h->GetMaximum());
				for (TAxis * a : { h->GetXaxis(), h->GetYaxis() }) { a->SetTitleSize(0.055); a->SetLabelSize(0.05); a->SetNdivisions(505); } h->GetYaxis()->SetTitleOffset(1.5); h->Draw("e");
				TH1D * g = (TH1D *) d.sig->Clone(Form("exs%d%d_%d", i, kind, k)); g->SetLineColor(colC(1)); g->SetLineWidth(2); g->Draw("hist c same");
				TLine l0; l0.SetLineStyle(3); l0.DrawLine(40, 0, 290, 0);
			} else {
				TH1D * h = (TH1D *) d.same->Clone(Form("ex%d%d_%d", i, kind, k)), * b = (TH1D *) d.bkg->Clone(Form("exb%d%d_%d", i, kind, k));
				h->GetXaxis()->SetRangeUser(40, 290); st(h, kBlack, 20, 0.4); h->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];same event"); h->SetMinimum(0);
				for (TAxis * a : { h->GetXaxis(), h->GetYaxis() }) { a->SetTitleSize(0.055); a->SetLabelSize(0.05); a->SetNdivisions(505); } h->GetYaxis()->SetTitleOffset(1.5); h->Draw("e");
				b->SetLineColor(colC(0)); b->SetLineWidth(2); b->Draw("hist same");
			}
			const TVectorD & v = *d.v;
			text(0.2, 0.89, Form("%.0f-%.0f MeV/c", ipt * 50., ipt * 50. + 50), 0.055);
			if (kind == 0) { TH1D * hc = (TH1D *) d.same->Clone("hcore"); hc->Add(d.bkg, -1); TF1 gc("gc", "gaus", 105, 165); gc.SetParameters(hc->GetBinContent(hc->FindBin(135.)), 135, 15); hc->Fit(&gc, "QN0R"); delete hc;
				const Double_t ts = 0.048;
				text(0.94, 0.89, Form("N = %.0f #pm %.0f", v[0], v[1]), ts, 31); text(0.94, 0.83, Form("%.0f#sigma", v[0] / v[1]), ts, 31); text(0.94, 0.77, Form("#chi^{2}/ndf = %.0f/%.0f", v[2], v[3]), ts, 31);
				text(0.94, 0.71, Form("#mu = %.1f, #sigma = %.1f", gc.GetParameter(1), TMath::Abs(gc.GetParameter(2))), ts, 31); text(0.94, 0.65, Form("S/B = %.3f", v[4]), ts, 31); }
		}
		save(c2, Form("pi0_mass_bins_%s_c%d", kind ? "bkg" : "signal", i));
	}
}

void spectra(TFile * fs, TFile * fy, TFile * fsim)
{
	// pt spectra per rapidity bin (scaled by 10^k) with the fits of yields.C: two slopes (solid), one slope (dashed)
	std::vector<Double_t> Teff(kC), eTeff(kC);
	for (Int_t i = 0; i < kC; i++) {
		TH2D * h = (TH2D *) fs->Get(Form("hYield_c%d", i)), * hs = (TH2D *) fs->Get(Form("hYield_c%d_sys", i));
		TH1 * hN = (TH1 *) fy->Get(Form("hBoltzN_c%d", i)), * hT = (TH1 *) fy->Get(Form("hT_c%d", i)), * hN2 = (TH1 *) fy->Get(Form("hBoltz2N_c%d", i)),
		    * hT1 = (TH1 *) fy->Get(Form("hT1_c%d", i)), * hT2 = (TH1 *) fy->Get(Form("hT2_c%d", i)), * hF2 = (TH1 *) fy->Get(Form("hFrac2_c%d", i));
		std::vector<Int_t> ys; Double_t lo = 1e30, hi = 0;
		for (Int_t iy = 1; iy <= h->GetNbinsX(); iy++) { Int_t n = 0; for (Int_t b = 1; b <= h->GetNbinsY(); b++) if (h->GetBinContent(iy, b) > 0) n++;
			if (n < 4) continue; const Double_t sc = TMath::Power(10., Double_t(ys.size())); ys.push_back(iy);
			for (Int_t b = 1; b <= h->GetNbinsY(); b++) if (h->GetBinContent(iy, b) > 0) { lo = TMath::Min(lo, h->GetBinContent(iy, b) * sc); hi = TMath::Max(hi, h->GetBinContent(iy, b) * sc); } }
		TCanvas c(Form("cPt%d", i), "", 800, 900); pad(0.16, 0.11, 0.04, 0.04); c.SetLogy();
		frame(Form("frPt%d", i), ";p_{t} [MeV/c];d^{2}N/dp_{t}dy_{cm} [(MeV/c)^{-1}]", 0, 1000, 0.2 * lo, 3e3 * hi)->GetXaxis()->SetNdivisions(505);
		TLegend * l = leg(0.5, 0.68, 0.95, 0.95, 0.025);
		TF1 * f1 = nullptr, * f2 = nullptr;
		for (Int_t k = 0; k < (Int_t) ys.size(); k++) {
			const Int_t iy = ys[k];
			TH1D * p = h->ProjectionY(Form("pt%d_%d", i, iy), iy, iy, "e"), * ps = hs->ProjectionY(Form("pts%d_%d", i, iy), iy, iy, "e");
			const Double_t sc = TMath::Power(10., k); p->Scale(sc);
			const Int_t col = colY(k);
			if (hN && hT && hT->GetBinContent(iy) > 0) { f1 = new TF1(Form("fB%d_%d", i, iy), boltzmann, 0, 1000, 2); f1->SetParameters(sc * hN->GetBinContent(iy), hT->GetBinContent(iy));
				f1->SetLineColor(col); f1->SetLineStyle(7); f1->SetLineWidth(1); f1->SetNpx(60); f1->Draw("same"); }
			if (hN2 && hT1 && hT1->GetBinContent(iy) > 0) { f2 = new TF1(Form("fB2%d_%d", i, iy), boltzmann2, 0, 1000, 4);
				f2->SetParameters(sc * hN2->GetBinContent(iy), hT1->GetBinContent(iy), hT2->GetBinContent(iy) / hT1->GetBinContent(iy), hF2->GetBinContent(iy));
				f2->SetLineColor(col); f2->SetLineWidth(2); f2->SetNpx(200); f2->Draw("same"); }
			for (Int_t b = 1; b <= p->GetNbinsX(); b++) if (p->GetBinContent(b) > 0) box(p->GetBinCenter(b), p->GetBinContent(b), 15, ps->GetBinError(b) * sc, col, kFALSE);
			st(p, col, 20, 0.8); p->Draw("e1 x0 same");
			l->AddEntry(p, Form("%.2f < y_{cm} < %.2f (#times10^{%d})", h->GetXaxis()->GetBinLowEdge(iy), h->GetXaxis()->GetBinUpEdge(iy), k), "p");
		}
		if (f2) { TF1 * d = (TF1 *) f2->Clone("dl2"); d->SetLineColor(kBlack); l->AddEntry(d, "two slopes", "l"); }
		if (f1) { TF1 * d = (TF1 *) f1->Clone("dl1"); d->SetLineColor(kBlack); l->AddEntry(d, "one slope", "l"); }
		l->Draw(); text(0.2, 0.15, Form("%s, %s", gSys.Data(), cName[i]), 0.04);
		save(c, Form("pi0_pt_spectra_c%d", i));
		// data / fit (bin average of the function), per rapidity bin
		const Int_t nc = 3, nr = (ys.size() + nc - 1) / nc;
		TCanvas cr(Form("cPtR%d", i), "", 1200, 330 * nr); cr.Divide(nc, nr, 0.001, 0.001);
		for (Int_t k = 0; k < (Int_t) ys.size(); k++) {
			const Int_t iy = ys[k]; cr.cd(k + 1); pad(0.16, 0.16, 0.03, 0.04);
			TH1D * p = h->ProjectionY(Form("ptr%d_%d", i, iy), iy, iy, "e");
			TF1 g1("g1", boltzmann, 0, 3000, 2), g2("g2", boltzmann2, 0, 3000, 4);
			const Bool_t ok1 = hT && hT->GetBinContent(iy) > 0, ok2 = hT1 && hT1->GetBinContent(iy) > 0;
			if (ok1) g1.SetParameters(hN->GetBinContent(iy), hT->GetBinContent(iy));
			if (ok2) g2.SetParameters(hN2->GetBinContent(iy), hT1->GetBinContent(iy), hT2->GetBinContent(iy) / hT1->GetBinContent(iy), hF2->GetBinContent(iy));
			TH1D * fr = frame(Form("frR%d_%d", i, iy), ";p_{t} [MeV/c];data / fit", 100, 900, 0.5, 2.0); fr->GetYaxis()->SetNdivisions(505);
			TLine l1; l1.SetLineStyle(3); l1.DrawLine(100, 1, 900, 1);
			TLegend * lr = k ? nullptr : leg(0.55, 0.62, 0.95, 0.78, 0.05);
			for (Int_t j = 0; j < 2; j++) { if (!(j ? ok2 : ok1)) continue; TF1 & g = j ? g2 : g1; TGraphErrors * gr = new TGraphErrors();
				for (Int_t b = 1; b <= p->GetNbinsX(); b++) if (p->GetBinContent(b) > 0) { const Double_t a = g.Integral(p->GetBinLowEdge(b), p->GetXaxis()->GetBinUpEdge(b)) / p->GetBinWidth(b);
					gr->SetPoint(gr->GetN(), p->GetBinCenter(b) + (j ? 0.1 : -0.1) * p->GetBinWidth(b), p->GetBinContent(b) / a); gr->SetPointError(gr->GetN() - 1, 0, p->GetBinError(b) / a); }
				stg(gr, j ? colC(1) : kGray + 2, j ? 20 : 24, 0.8); gr->Draw("p same"); if (lr) lr->AddEntry(gr, j ? "two slopes" : "one slope", "p"); }
			if (lr) lr->Draw();
			text(0.2, 0.88, Form("%s, %s", gSys.Data(), cName[i]), 0.05); text(0.2, 0.81, Form("%.2f < y_{cm} < %.2f", h->GetXaxis()->GetBinLowEdge(iy), h->GetXaxis()->GetBinUpEdge(iy)), 0.05);
		}
		save(cr, Form("pi0_pt_fitratio_c%d", i));
	}
	// inverse slope vs rapidity: T(y) = T_eff / cosh(y), reflected at midrapidity; one slope (hT) and two slopes (hT1, hT2)
	for (Int_t q = 0; q < 3; q++) {
		const char * hn[3] = { "hT", "hT1", "hT2" }, * yt[3] = { ";y_{cm};T_{B} [MeV]", ";y_{cm};T_{1} [MeV]", ";y_{cm};T_{2} [MeV]" };
		if (!fy->Get(Form("%s_c0", hn[q]))) continue;
		TCanvas c(Form("cT%d", q), "", 800, 650); pad(0.14, 0.13);
		frame(Form("frT%d", q), yt[q], -1.05, 1.05, q == 1 ? 15 : 40, q == 1 ? 90 : q == 2 ? 140 : 115);
		TLegend * l = leg(0.3, 0.16, 0.75, 0.36, 0.04);
		for (Int_t i = 0; i < kC; i++) {
			TH1 * h = (TH1 *) fs->Get(Form("%s_c%d", hn[q], i)), * hs = (TH1 *) fs->Get(Form("%s_c%d_sys", hn[q], i));
			if (!h) h = (TH1 *) fy->Get(Form("%s_c%d", hn[q], i)); // no systematics yet
			TGraphErrors * g = new TGraphErrors(), * gr = new TGraphErrors(), * gf = new TGraphErrors();
			for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) > 0 && h->GetBinError(b) < 15) {
				const Double_t y = h->GetBinCenter(b), v = h->GetBinContent(b), e = h->GetBinError(b), es = hs ? hs->GetBinError(b) : 0;
				g->SetPoint(g->GetN(), y, v); g->SetPointError(g->GetN() - 1, 0, e); gr->SetPoint(gr->GetN(), -y, v); gr->SetPointError(gr->GetN() - 1, 0, e);
				gf->SetPoint(gf->GetN(), y, v); gf->SetPointError(gf->GetN() - 1, 0, TMath::Hypot(e, es));
				box(y, v, 0.025, es, colC(i), kTRUE); box(-y, v, 0.025, es, colC(i), kTRUE);
			}
			TF1 * f = new TF1(Form("fT%d_%d", q, i), "[0]/cosh(x)", -1.05, 1.05); f->SetParameter(0, 90);
			g->Fit(f, "QN0"); const Double_t te = f->GetParameter(0), ete = f->GetParError(0); if (q == 0) { Teff[i] = te; eTeff[i] = ete; }
			TF1 fs2("fs2", "[0]/cosh(x)", -1, 1); fs2.SetParameter(0, 90); gf->Fit(&fs2, "QN0");
			printf("inverse slope %s %s: T_eff = %.1f +- %.1f (stat) MeV (chi2/ndf %.1f/%d); with stat+sys errors %.1f +- %.1f\n", hn[q], cName[i], te, ete, f->GetChisquare(), f->GetNDF(), fs2.GetParameter(0), fs2.GetParError(0));
			f->SetLineColor(colC(i)); f->SetLineWidth(2); f->Draw("same");
			stg(g, colC(i), 20); stg(gr, colC(i), 24); g->Draw("p same"); gr->Draw("p same");
			l->AddEntry(g, Form("%s: %s = %.1f #pm %.1f MeV", cName[i], q == 0 ? "T_{eff}" : q == 1 ? "T_{1,eff}" : "T_{2,eff}", te, ete), "p");
		}
		l->Draw(); text(0.17, 0.88, gSys, 0.045);
		save(c, q == 0 ? "pi0_inverse_slope" : Form("pi0_inverse_slope_T%d", q));
	}
	// dN/dy: measured (filled), reflected (open), SMASH shape scaled to N(4pi) (dashed), (pi+ + pi-)/2 (grey)
	{
		TCanvas c("cY", "", 800, 650); pad(0.14, 0.13);
		TH1 * m = (TH1 *) fs->Get("hMult");
		frame("frY", ";y_{cm};dN/dy_{cm}", -1.5, 1.5, 0, 7.5);
		TFile * fch = gChg != "" ? TFile::Open(gChg + "/pi0_from_pip_pim.root") : nullptr;
		TH3F * hg = fsim ? (TH3F *) fsim->Get("hGenPi0") : nullptr;
		TLegend * l = leg(0.62, 0.7, 0.95, 0.93, 0.04);
		for (Int_t i = 0; i < kC; i++) {
			TH1 * h = (TH1 *) fs->Get(Form("hdNdy_c%d", i)), * hs = (TH1 *) fs->Get(Form("hdNdy_c%d_sys", i));
			TH1 * ch = fch ? (TH1 *) fch->Get(Form("dNdy_%d0_%d0", i, i + 1)) : nullptr;
			if (ch) { TGraphErrors * gc = new TGraphErrors(); for (Int_t b = 1; b <= ch->GetNbinsX(); b++) if (ch->GetBinContent(b) > 0 && TMath::Abs(ch->GetBinCenter(b)) < 1.5) { gc->SetPoint(gc->GetN(), ch->GetBinCenter(b), ch->GetBinContent(b)); gc->SetPointError(gc->GetN() - 1, 0, ch->GetBinError(b)); }
				stg(gc, kGray + 1, 20 + i, 0.8); gc->Draw("p same"); if (i == 0) l->AddEntry(gc, "(#pi^{+}+#pi^{-})/2", "p"); }
			if (hg) { // generated (SMASH) rapidity shape scaled to the measured N(4pi)
				TH1D * gy = hg->ProjectionY(Form("gy%d", i), 0, -1, i + 1, i + 1); gy->Rebin(5);
				const Double_t tot = hg->Integral(0, -1, 0, -1, i + 1, i + 1);
				gy->Scale(m->GetBinContent(i + 1) / tot / gy->GetBinWidth(1)); gy->SetLineColor(colC(i)); gy->SetLineStyle(2); gy->SetLineWidth(2); gy->Draw("hist c same");
			}
			TGraphErrors * g = new TGraphErrors(), * gr = new TGraphErrors();
			for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) > 0) {
				const Double_t y = h->GetBinCenter(b);
				g->SetPoint(g->GetN(), y, h->GetBinContent(b)); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b));
				gr->SetPoint(gr->GetN(), -y, h->GetBinContent(b)); gr->SetPointError(gr->GetN() - 1, 0, h->GetBinError(b));
				box(y, h->GetBinContent(b), 0.03, hs->GetBinError(b), colC(i), kTRUE); box(-y, h->GetBinContent(b), 0.03, hs->GetBinError(b), colC(i), kTRUE);
			}
			stg(g, colC(i), 20 + i); stg(gr, colC(i), 24 + i); g->Draw("p same"); gr->Draw("p same");
			l->AddEntry(g, Form("#pi^{0} %s", cName[i]), "p");
		}
		l->Draw();
		save(c, "pi0_dNdy");
	}
	// multiplicity per participant vs A_part: N(4pi) and measured range
	{
		TH1 * m = (TH1 *) fs->Get("hMult"), * ms = (TH1 *) fs->Get("hMult_sys"), * v = (TH1 *) fs->Get("hVis"), * vs = (TH1 *) fs->Get("hVis_sys");
		Double_t chg[kC][2] = {}; // charged pions, 4pi: value, error (cross-check)
		if (gChg != "") { std::ifstream in((gChg + "/multiplicity_4pi.txt").Data()); std::string line; Int_t i = 0;
			while (i < kC && std::getline(in, line)) if (!line.empty() && line[0] != '#') { std::istringstream is(line); is >> chg[i][0] >> chg[i][1]; i++; } }
		TCanvas c("cM", "", 1400, 600); c.Divide(2, 1);
		for (Int_t k = 0; k < 2; k++) {
			c.cd(k + 1); pad(0.17, 0.13);
			TH1 * h = k ? v : m, * hs = k ? vs : ms;
			frame(Form("frM%d", k), k ? ";#LTA_{part}#GT;N_{#pi^{0}}^{meas} / #LTA_{part}#GT" : ";#LTA_{part}#GT;N_{#pi^{0}}(4#pi) / #LTA_{part}#GT", 50, 190, 0, k ? 0.016 : 0.1);
			gPad->GetListOfPrimitives()->At(0);
			TGraphErrors * g = new TGraphErrors(), * gc = new TGraphErrors();
			for (Int_t i = 0; i < kC; i++) {
				const Double_t y = h->GetBinContent(i + 1) / aPart[i], ey = h->GetBinError(i + 1) / aPart[i], es = hs->GetBinError(i + 1) / aPart[i];
				g->SetPoint(i, aPart[i], y); g->SetPointError(i, eAPart[i], ey); box(aPart[i], y, 2.5, es, colC(i), kTRUE);
				printf("%s %s: N = %.4f +- %.4f +- %.4f, N/A_part = %.5f +- %.5f +- %.5f\n", k ? "measured range" : "4pi", cName[i], h->GetBinContent(i + 1), h->GetBinError(i + 1), hs->GetBinError(i + 1), y, ey, es);
				if (k == 0 && gChg != "") { gc->SetPoint(gc->GetN(), aPart[i] + 2, chg[i][0] / aPart[i]); gc->SetPointError(gc->GetN() - 1, 0, chg[i][1] / aPart[i]); }
			}
			stg(g, kBlack, 20, 1.3); g->Draw("p same");
			for (Int_t i = 0; i < kC; i++) { TGraphErrors * gi = new TGraphErrors(1); gi->SetPoint(0, aPart[i], h->GetBinContent(i + 1) / aPart[i]); gi->SetPointError(0, 0, 0); stg(gi, colC(i), 20, 1.3); gi->Draw("p same"); }
			if (k == 0 && gChg != "") { stg(gc, kGray + 1, 25, 1.3); gc->Draw("p same");
				TLegend * l = leg(0.2, 0.18, 0.6, 0.32, 0.042); l->AddEntry(g, "#pi^{0} #rightarrow #gamma#gamma", "p"); l->AddEntry(gc, "(#pi^{+}+#pi^{-})/2", "p"); l->Draw(); }
		}
		save(c, "pi0_multiplicity_apart");
	}
}

// flow: v_n vs y (pt bins) and vs pt (y bins) per centrality, centrality dependence
TH1D * vSlice(TH2D * h, Int_t k, Bool_t alongY, const char * name) { return alongY ? h->ProjectionX(name, k, k, "e") : h->ProjectionY(name, k, k, "e"); }
void flowPlots(TFile * fs)
{
	TFile * fChF = gChg != "" ? TFile::Open(gChg + "/chargedPionFlow.root") : nullptr;
	const char * modF[3] = { "urqmd_cascade", "urqmd_eos", "gibuu" }, * modL[3] = { "UrQMD cascade", "UrQMD EoS", "GiBUU" };
	TFile * fMod[3]; for (Int_t m = 0; m < 3; m++) fMod[m] = TFile::Open(gMod + "_" + modF[m] + ".root");
	const Double_t rng[2][2] = { { -0.42, 0.25 }, { -0.28, 0.14 } };
	for (Int_t i = 0; i < kC; i++) {
		TCanvas c(Form("cF%d", i), "", 1400, 1200); c.Divide(2, 2);
		for (Int_t n = 1; n <= 2; n++) for (Int_t vsPt = 0; vsPt < 2; vsPt++) {
			TH2D * h = (TH2D *) fs->Get(Form("hV%d_standard_c%d", n, i)), * hs = (TH2D *) fs->Get(Form("hV%d_standard_c%d_sys", n, i)); // (y, pt)
			c.cd(1 + (n - 1) + 2 * vsPt); pad(0.16, 0.13);
			TAxis * ax = vsPt ? h->GetYaxis() : h->GetXaxis(), * ao = vsPt ? h->GetXaxis() : h->GetYaxis();
			frame(Form("frF%d%d%d", i, n, vsPt), vsPt ? Form(";p_{t} [MeV/c];v_{%d}", n) : Form(";y_{cm};v_{%d}", n), ax->GetXmin(), ax->GetXmax(), rng[n - 1][0], rng[n - 1][1]);
			TLine l0; l0.SetLineStyle(3); l0.DrawLine(ax->GetXmin(), 0, ax->GetXmax(), 0);
			TLegend * l = leg(0.18, 0.15, 0.95, 0.27, 0.037); l->SetNColumns(2);
			for (Int_t k = 1; k <= ao->GetNbins(); k++) {
				TH1D * p = vSlice(h, k, !vsPt, Form("pF%d%d%d%d", i, n, vsPt, k)), * ps = vSlice(hs, k, !vsPt, Form("pFs%d%d%d%d", i, n, vsPt, k));
				TGraphErrors * g = new TGraphErrors(); const Double_t off = (k - 0.5 * (ao->GetNbins() + 1)) * 0.012 * (ax->GetXmax() - ax->GetXmin());
				for (Int_t b = 1; b <= p->GetNbinsX(); b++) if (p->GetBinError(b) > 0) {
					g->SetPoint(g->GetN(), p->GetBinCenter(b) + off, p->GetBinContent(b)); g->SetPointError(g->GetN() - 1, 0, p->GetBinError(b));
					box(p->GetBinCenter(b) + off, p->GetBinContent(b), 0.1 * p->GetBinWidth(b), ps->GetBinError(b), colPt(k - 1), kFALSE); }
				if (!g->GetN()) continue;
				stg(g, colPt(k - 1), 20); g->Draw("p same");
				l->AddEntry(g, vsPt ? Form("%.1f < y_{cm} < %.1f", ao->GetBinLowEdge(k), ao->GetBinUpEdge(k)) : Form("%.0f < p_{t} < %.0f MeV/c", ao->GetBinLowEdge(k), ao->GetBinUpEdge(k)), "p");
			}
			l->Draw(); text(0.2, 0.88, cName[i]);
		}
		save(c, Form("pi0_flow_c%d", i));
	}
	// centrality dependence: v1(y) at 300 < pt < 500 MeV/c, v2(pt) averaged over 0.1 < y_cm < 0.9 (inverse-variance weights)
	{
		TCanvas c("cFC", "", 1400, 600); c.Divide(2, 1);
		for (Int_t n = 1; n <= 2; n++) {
			c.cd(n); pad(0.16, 0.13);
			frame(Form("frFC%d", n), n == 1 ? ";y_{cm};v_{1} (300 < p_{t} < 500 MeV/c)" : ";p_{t} [MeV/c];v_{2} (0.1 < y_{cm} < 0.9)", n == 1 ? 0.1 : 100, n == 1 ? 0.9 : 900, rng[n - 1][0], rng[n - 1][1]);
			TLine l0; l0.SetLineStyle(3); l0.DrawLine(n == 1 ? 0.1 : 100, 0, n == 1 ? 0.9 : 900, 0);
			TLegend * l = leg(0.2, 0.17, 0.5, 0.33, 0.042);
			for (Int_t i = 0; i < kC; i++) {
				TH2D * h = (TH2D *) fs->Get(Form("hV%d_standard_c%d", n, i)), * hs = (TH2D *) fs->Get(Form("hV%d_standard_c%d_sys", n, i));
				TGraphErrors * g = new TGraphErrors(); const Double_t off = (i - 1) * (n == 1 ? 0.012 : 12);
				if (n == 1) { for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinError(b, 2) > 0) { g->SetPoint(g->GetN(), h->GetXaxis()->GetBinCenter(b) + off, h->GetBinContent(b, 2)); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b, 2));
					box(h->GetXaxis()->GetBinCenter(b) + off, h->GetBinContent(b, 2), 0.02, hs->GetBinError(b, 2), colC(i), kFALSE); } }
				else for (Int_t p = 1; p <= h->GetNbinsY(); p++) { Double_t sw = 0, swv = 0, sws = 0;
					for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinError(b, p) > 0) { const Double_t w = 1 / TMath::Power(h->GetBinError(b, p), 2); sw += w; swv += w * h->GetBinContent(b, p); sws += w * hs->GetBinError(b, p); }
					if (sw <= 0) continue; const Double_t x = h->GetYaxis()->GetBinCenter(p) + off;
					g->SetPoint(g->GetN(), x, swv / sw); g->SetPointError(g->GetN() - 1, 0, 1 / TMath::Sqrt(sw)); box(x, swv / sw, 20, sws / sw, colC(i), kFALSE);
					printf("v2 %s pt %.0f (y-averaged): %.4f +- %.4f +- %.4f\n", cName[i], h->GetYaxis()->GetBinCenter(p), swv / sw, 1 / TMath::Sqrt(sw), sws / sw); }
				stg(g, colC(i), 20 + i); g->Draw("p same"); l->AddEntry(g, cName[i], "p");
			}
			l->Draw();
		}
		save(c, "pi0_flow_centrality");
	}
	// models (cross-check) and charged pions (cross-check): v_n(y) in pt bins
	for (Int_t cmp = 0; cmp < 2; cmp++) for (Int_t i = 0; i < kC; i++) {
		TCanvas c(Form("cFM%d%d", cmp, i), "", 1800, 900); c.Divide(4, 2);
		for (Int_t n = 1; n <= 2; n++) {
			TH2D * h = (TH2D *) fs->Get(Form("hV%d_standard_c%d", n, i)), * hs = (TH2D *) fs->Get(Form("hV%d_standard_c%d_sys", n, i));
			for (Int_t k = 1; k <= h->GetNbinsY(); k++) {
				c.cd(k + 4 * (n - 1)); pad(0.18, 0.13);
				const Double_t p0 = h->GetYaxis()->GetBinLowEdge(k), p1 = h->GetYaxis()->GetBinUpEdge(k);
				frame(Form("frFM%d%d%d%d", cmp, i, n, k), Form(";y_{cm};v_{%d}", n), 0.1, 0.9, n == 1 ? -0.35 : -0.2, n == 1 ? 0.3 : 0.15);
				TLine l0; l0.SetLineStyle(3); l0.DrawLine(0.1, 0, 0.9, 0);
				TLegend * l = leg(0.22, 0.16, 0.7, 0.36, 0.045);
				if (cmp == 0) for (Int_t m = 0; m < 3; m++) { if (!fMod[m]) continue; TProfile2D * pm = (TProfile2D *) fMod[m]->Get(Form("pi0/centrclass_%d/hV%d_ip2_icc%d", i, n, i)); if (!pm) continue;
					TProfile * px = pm->ProfileX(Form("pm%d%d%d%d", m, i, n, k), pm->GetYaxis()->FindBin(p0 / 1000. + 1e-4), pm->GetYaxis()->FindBin(p1 / 1000. - 1e-4));
					TGraph * gm = new TGraph(); for (Int_t b = 1; b <= px->GetNbinsX(); b++) if (px->GetBinEntries(b) > 0 && px->GetBinCenter(b) > 0.05 && px->GetBinCenter(b) < 0.95) gm->SetPoint(gm->GetN(), px->GetBinCenter(b), px->GetBinContent(b));
					gm->SetLineColor(colPt(m)); gm->SetLineWidth(3); gm->SetLineStyle(m + 1); gm->Draw("l same"); l->AddEntry(gm, modL[m], "l"); }
				if (cmp == 1 && fChF) for (Int_t q = 0; q < 2; q++) { TProfile2D * pc = (TProfile2D *) fChF->Get(Form("%s2D_v%d_corr_centr%d", q ? "pip" : "pim", n, i)); if (!pc) continue;
					TH1D * px = pc->ProjectionX(Form("pc%d%d%d%d", q, i, n, k), k, k, "e"); TGraphErrors * gc = new TGraphErrors();
					for (Int_t b = 1; b <= px->GetNbinsX(); b++) if (px->GetBinError(b) > 0) { gc->SetPoint(gc->GetN(), px->GetBinCenter(b) + (q ? 0.02 : -0.02), px->GetBinContent(b)); gc->SetPointError(gc->GetN() - 1, 0, px->GetBinError(b)); }
					stg(gc, q ? colC(1) : colC(0), q ? 25 : 26); gc->Draw("p same"); l->AddEntry(gc, q ? "#pi^{+}" : "#pi^{-}", "p"); }
				TGraphErrors * g = new TGraphErrors();
				for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinError(b, k) > 0) { g->SetPoint(g->GetN(), h->GetXaxis()->GetBinCenter(b), h->GetBinContent(b, k)); g->SetPointError(g->GetN() - 1, 0, h->GetBinError(b, k));
					box(h->GetXaxis()->GetBinCenter(b), h->GetBinContent(b, k), 0.02, hs->GetBinError(b, k), kBlack, kFALSE); }
				stg(g, kBlack, 20); g->Draw("p same"); l->AddEntry(g, "#pi^{0}", "p");
				if (k == 1) l->Draw();
				text(0.22, 0.88, Form("%s, %.0f-%.0f MeV/c", cName[i], p0, p1), 0.05);
			}
		}
		save(c, Form("pi0_flow_%s_c%d", cmp ? "charged" : "models", i));
	}
}

// pi0 vs (pi+ + pi-)/2 pt spectra (cross-check), linear scale, rapidity bins of the measured range
void chargedSpectra(TFile * fs)
{
	if (gChg == "") return;
	for (Int_t i = 0; i < kC; i++) {
		TFile * fCh = TFile::Open(Form("%s/pions_pt_%d0_%d0.root", gChg.Data(), i, i + 1));
		TH2D * h = (TH2D *) fs->Get(Form("hYield_c%d", i)), * hs = (TH2D *) fs->Get(Form("hYield_c%d_sys", i));
		TCanvas c(Form("cCh%d", i), "", 1800, 450); c.Divide(5, 1);
		for (Int_t iy = 2; iy <= 6; iy++) { // 0.15-0.65
			c.cd(iy - 1); pad(0.18, 0.14);
			TH1D * p = h->ProjectionY(Form("cp%d%d", i, iy), iy, iy, "e"), * ps = hs->ProjectionY(Form("cps%d%d", i, iy), iy, iy, "e");
			TH1 * ch = fCh ? (TH1 *) fCh->Get(Form("hPtSpectra_CorrectedExpPi0_YBin%d", 8 + iy)) : nullptr;
			const Double_t mx = 1.4 * TMath::Max(p->GetMaximum(), ch ? ch->GetMaximum() : 0.);
			TH1D * f = frame(Form("frCh%d%d", i, iy), ";p_{t} [MeV/c];d^{2}N/dp_{t}dy_{cm} [(MeV/c)^{-1}]", 0, 1000, 0, mx); f->GetYaxis()->SetMaxDigits(2);
			if (ch) { TH1 * cc = (TH1 *) ch->Clone(Form("cc%d%d", i, iy)); st(cc, kGray + 1, 24, 0.7); cc->Draw("e1 x0 same"); }
			for (Int_t b = 1; b <= p->GetNbinsX(); b++) if (p->GetBinContent(b) > 0) box(p->GetBinCenter(b), p->GetBinContent(b), 15, ps->GetBinError(b), colC(i), kTRUE);
			st(p, colC(i), 20, 0.8); p->Draw("e1 x0 same");
			text(0.45, 0.88, Form("%.2f < y_{cm} < %.2f", h->GetXaxis()->GetBinLowEdge(iy), h->GetXaxis()->GetBinUpEdge(iy)), 0.05);
			if (iy == 2) { TLegend * l = leg(0.45, 0.68, 0.9, 0.84, 0.05); l->AddEntry(p, Form("#pi^{0} %s", cName[i]), "p");
				if (ch) { TH1 * dm = (TH1 *) ch->Clone(Form("dm%d", i)); st(dm, kGray + 1, 24); l->AddEntry(dm, "(#pi^{+}+#pi^{-})/2", "p"); } l->Draw(); }
		}
		save(c, Form("pi0_charged_spectra_c%d", i));
	}
}

void plots(TString ana, TString chargedDir, TString models, TString outDir, TString sys = kLabel)
{
	gSys = sys; gChg = chargedDir; gMod = models;
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetPadTickX(1); gStyle->SetPadTickY(1); gStyle->SetEndErrorSize(0); gStyle->SetTextFont(42);
	gOut = outDir; gSystem->mkdir(outDir, kTRUE);
	gTex = new TLatex(); gTex->SetNDC(); gTex->SetTextFont(42);
	TFile * fy = TFile::Open(ana + "/REF/yields.root"), * fs = TFile::Open(ana + "/systematics.root"), * fsim = TFile::Open(ana + "/REF/sim.root");
	if (!fy || !fs) { std::cerr << "plots: missing input in " << ana << std::endl; return; }
	massPlots(fy);
	spectra(fs, fy, fsim);
	flowPlots(fs);
	chargedSpectra(fs);
	std::cout << "plots written to " << outDir << std::endl;
}
