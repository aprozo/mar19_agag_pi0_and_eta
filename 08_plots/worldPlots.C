// pi0 and eta per participant vs beam energy and A_part, eta/pi0 and inverse slopes: this analysis and published data (inputs/world_data.txt).
//   root -l -b -q 'worldPlots.C+("<ana dir>","<inputs dir>","<out dir>")'
#include "PlotStyle.h"
#include <fstream>
#include <sstream>
#include <map>

struct Pt { TString q, sys, cls, ref; Double_t E, A, eA, v, e, es; };
std::vector<Pt> readWorld(const TString & file)
{
	std::vector<Pt> o; std::ifstream in(file.Data()); std::string line;
	while (std::getline(in, line)) { if (line.empty() || line[0] == '#') continue; std::istringstream is(line); std::string q, s, c, r; Pt p;
		if (is >> q >> s >> p.E >> c >> p.A >> p.eA >> p.v >> p.e >> p.es >> r) { p.q = q; p.sys = s; p.cls = c; p.ref = r; o.push_back(p); } }
	return o;
}
// TAPS universal fit (Averbeck et al., PRC 67 (2003) 024903, Fig. 1)
Double_t tapsFit(Double_t E, Double_t mMeson)
{
	const Double_t mN = 0.93827, rs = TMath::Sqrt(2 * mN * (E + 2 * mN)), x = (rs / 2 - mN) / mMeson;
	if (x <= 0) return 0; const Double_t l = TMath::Log10(x);
	return TMath::Power(10., -2.102 + (3.25 - (1.405 + 0.785 * l) * l) * l);
}
Int_t sysCol(const TString & s) { if (s.BeginsWith("C+C")) return kBlack; if (s.BeginsWith("Ar+") || s.BeginsWith("Ca+")) return colC(0); if (s.BeginsWith("Ni") || s.BeginsWith("Kr")) return TColor::GetColor("#9b4fd1"); if (s.BeginsWith("Au")) return colC(1); return kGray + 2; }
Int_t sysMk(const TString & s) { if (s.BeginsWith("C+C")) return 27; if (s.BeginsWith("Ar+")) return 26; if (s.BeginsWith("Ca+")) return 32; if (s.BeginsWith("Ni")) return 30; if (s.BeginsWith("Kr")) return 28; if (s.BeginsWith("Au")) return 25; return 24; }

void worldPlots(TString ana, TString inDir, TString outDir)
{
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gStyle->SetEndErrorSize(0);
	gOut = outDir; gSystem->mkdir(outDir, kTRUE); gTex = new TLatex(); gTex->SetNDC(); gTex->SetTextFont(42);
	const std::vector<Pt> w = readWorld(inDir + "/world_data.txt");
	TFile * fs = TFile::Open(ana + "/systematics.root"), * fes = TFile::Open(ana + "/eta_systematics.root"), * fe = TFile::Open(ana + "/REF/eta.root");
	TH1 * pm = (TH1 *) fs->Get("hMult"), * pms = (TH1 *) fs->Get("hMult_sys"), * em = (TH1 *) fes->Get("hEtaMult"), * ems = (TH1 *) fes->Get("hEtaMult_sys");
	TH1 * er = (TH1 *) fes->Get("hEtaPi0"), * ers = (TH1 *) fes->Get("hEtaPi0_sys");
	const Double_t E0 = kEbeam, mPi = 0.13498, mEta = 0.54786;
	auto ours = [&](TH1 * h, TH1 * hs, Double_t sc, Bool_t perA) { // three centrality classes, offset in energy
		for (Int_t i = 0; i < kC; i++) { const Double_t x = E0 + (i - 1) * 0.025, a = perA ? aPart[i] : 1, v = h->GetBinContent(i + 1) / a * sc;
			box(x, v, 0.01, hs->GetBinError(i + 1) / a * sc, colC(i), kTRUE);
			TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, x, v); g->SetPointError(0, 0, h->GetBinError(i + 1) / a * sc); stg(g, colC(i), 29, 1.8); g->Draw("p same"); } };
	auto world = [&](const char * q, Double_t sc, TLegend * l, Bool_t perEnergyOnly) {
		std::map<TString, Bool_t> seen;
		for (auto & p : w) { if (p.q != q) continue; if (perEnergyOnly && p.cls != "incl" && p.cls != "LVL1" && p.cls != "central" && p.cls != "0-5%" && p.cls != "0-10%" && p.cls != "minb") continue;
			TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, p.E, p.v * sc); g->SetPointError(0, 0, TMath::Hypot(p.e, p.es) * sc);
			const Bool_t hades = p.ref.BeginsWith("H"), fopi = p.ref == "Pelte", e895 = p.ref == "E895";
			stg(g, sysCol(p.sys), hades ? 21 : fopi ? 20 : e895 ? 34 : sysMk(p.sys), 1.3); g->Draw("p same");
			const TString key = (hades ? "HADES " : fopi ? "FOPI " : e895 ? "E895 " : p.q == "pichA" ? "" : "TAPS ") + p.sys;
			if (l && !seen[key]) { l->AddEntry(g, key, "p"); seen[key] = kTRUE; } } };
	// ---- pi0 per participant vs beam energy
	{
		TCanvas c("cW1", "", 900, 700); pad(0.15, 0.13, 0.03, 0.04); c.SetLogy();
		frame("frW1", ";E_{beam} [A GeV];M_{#pi^{0}} / #LTA_{part}#GT", 0.7, 2.1, 0.01, 0.3);
		TF1 * ft = new TF1("ftPi", [&](Double_t * x, Double_t *) { return tapsFit(x[0], mPi); }, 0.75, 2.1, 0); ft->SetLineColor(kGray + 1); ft->SetLineStyle(2); ft->SetLineWidth(2); ft->Draw("same");
		TF1 * fh = new TF1("fhPi", "(-0.0536 + 0.172*x - 0.00308*x*x)/3", 0.75, 2.1); fh->SetLineColor(kGray + 2); fh->SetLineStyle(3); fh->SetLineWidth(2); fh->Draw("same");
		TLegend * l = leg(0.48, 0.16, 0.97, 0.48, 0.03); l->SetNColumns(2);
		world("pi0A", 1, l, kTRUE); world("pichA", 1, l, kTRUE);
		ours(pm, pms, 1, kTRUE);
		TGraph * gO = new TGraph(1); stg(gO, colC(0), 29, 1.8); l->AddEntry(gO, "Ag+Ag #pi^{0}#rightarrow#gamma#gamma", "p");
		l->AddEntry(ft, "TAPS fit", "l"); l->AddEntry(fh, "#pi^{#pm} world fit / 3", "l"); l->Draw();
		save(c, "world_pi0_energy");
	}
	// ---- eta per participant vs beam energy
	{
		TCanvas c("cW2", "", 900, 700); pad(0.15, 0.13, 0.03, 0.04); c.SetLogy();
		frame("frW2", ";E_{beam} [A GeV];M_{#eta} / #LTA_{part}#GT", 0.7, 2.1, 2e-5, 2e-2);
		TF1 * ft = new TF1("ftEta", [&](Double_t * x, Double_t *) { return tapsFit(x[0], mEta); }, 0.75, 2.1, 0); ft->SetLineColor(kGray + 1); ft->SetLineStyle(2); ft->SetLineWidth(2); ft->Draw("same");
		TLegend * l = leg(0.5, 0.16, 0.97, 0.42, 0.03); l->SetNColumns(2);
		world("etaA", 1, l, kTRUE);
		ours(em, ems, 1, kTRUE);
		TGraph * gO = new TGraph(1); stg(gO, colC(0), 29, 1.8); l->AddEntry(gO, "Ag+Ag #eta#rightarrow#gamma#gamma", "p"); l->AddEntry(ft, "TAPS fit", "l"); l->Draw();
		save(c, "world_eta_energy");
	}
	// ---- eta/pi0 vs beam energy
	{
		TCanvas c("cW3", "", 900, 700); pad(0.15, 0.13, 0.03, 0.04); c.SetLogy();
		frame("frW3", ";E_{beam} [A GeV];M_{#eta} / M_{#pi^{0}}", 0.7, 3.7, 1e-3, 0.2);
		TF1 * ft = new TF1("ftR", [&](Double_t * x, Double_t *) { const Double_t p = tapsFit(x[0], mPi); return p > 0 ? tapsFit(x[0], mEta) / p : 0; }, 0.75, 2.1, 0); ft->SetLineColor(kGray + 1); ft->SetLineStyle(2); ft->SetLineWidth(2); ft->Draw("same");
		TLegend * l = leg(0.5, 0.16, 0.97, 0.42, 0.03); l->SetNColumns(2);
		world("etapi0", 1, l, kTRUE);
		ours(er, ers, 1, kFALSE);
		TGraph * gO = new TGraph(1); stg(gO, colC(0), 29, 1.8); l->AddEntry(gO, "Ag+Ag", "p"); l->AddEntry(ft, "TAPS fits", "l"); l->Draw();
		save(c, "world_eta_pi0_energy");
	}
	// ---- A_part dependence: pi0 and eta/pi0, centrality classes
	{
		TCanvas c("cW4", "", 1400, 600); c.Divide(2, 1);
		for (Int_t k = 0; k < 2; k++) {
			c.cd(k + 1); pad(0.16, 0.13); gPad->SetLogx();
			frame(Form("frW4%d", k), k ? ";#LTA_{part}#GT;M_{#eta} / M_{#pi^{0}}" : ";#LTA_{part}#GT;M_{#pi^{0}} / #LTA_{part}#GT", 20, 500, 0, k ? 0.03 : 0.1);
			TLegend * l = leg(0.18, 0.76, 0.6, 0.94, 0.035);
			std::map<TString, Bool_t> seen;
			for (auto & p : w) { if (p.q != (k ? "etapi0" : "pi0A") && !(k == 0 && p.q == "pichA")) continue; if (p.A <= 0 || p.cls == "incl" || p.cls == "LVL1" || p.cls == "minb") continue; // centrality classes
				TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, p.A, p.v); g->SetPointError(0, p.eA, TMath::Hypot(p.e, p.es));
				const Bool_t hades = p.ref.BeginsWith("H"), e895 = p.ref == "E895"; stg(g, sysCol(p.sys), hades ? 21 : e895 ? 34 : sysMk(p.sys), 1.2); g->Draw("p same");
				const TString key = Form("%s %s %.2g", hades ? "HADES" : e895 ? "E895" : "TAPS", p.sys.Data(), p.E);
				if (!seen[key]) { l->AddEntry(g, key, "p"); seen[key] = kTRUE; } }
			TGraphErrors * g = new TGraphErrors();
			for (Int_t i = 0; i < kC; i++) { const Double_t v = k ? er->GetBinContent(i + 1) : pm->GetBinContent(i + 1) / aPart[i], e = k ? er->GetBinError(i + 1) : pm->GetBinError(i + 1) / aPart[i], es = k ? ers->GetBinError(i + 1) : pms->GetBinError(i + 1) / aPart[i];
				g->SetPoint(i, aPart[i], v); g->SetPointError(i, eAPart[i], e); box(aPart[i], v, 0.03 * aPart[i], es, colC(0), kTRUE); }
			stg(g, colC(0), 29, 1.8); g->Draw("p same"); l->AddEntry(g, Form("Ag+Ag %.2f", kEbeam), "p"); l->Draw();
		}
		save(c, "world_apart");
	}
	// ---- production probability per participant vs beam energy over the free NN threshold (0.280 GeV pi0, 1.254 GeV eta)
	{
		const Double_t thrPi = 0.280, thrEta = 1.254; const Int_t cLit = kGray + 3, cOur = kRed + 1;
		TCanvas c("cW6", "", 1200, 1000); pad(0.13, 0.13, 0.03, 0.03); c.SetLogx(); c.SetLogy();
		TH1D * fr = frame("frW6", ";(E_{beam}/A) / E^{NN}_{thr};P = #LTM#GT / #LTA_{part}#GT", 0.5, 9.5, 2e-5, 0.6);
		fr->GetXaxis()->SetMoreLogLabels(); fr->GetXaxis()->SetNoExponent(); fr->GetXaxis()->SetTitleOffset(1.2); fr->GetYaxis()->SetTitleOffset(1.25);
		TF1 * fp = new TF1("fpThr", [&](Double_t * x, Double_t *) { return tapsFit(x[0] * thrPi, mPi); }, 0.6 / thrPi, 2.2 / thrPi, 0), * fet = new TF1("feThr", [&](Double_t * x, Double_t *) { return tapsFit(x[0] * thrEta, mEta); }, 0.7 / thrEta, 2.2 / thrEta, 0);
		for (TF1 * q : { fp, fet }) { q->SetLineColor(kGray + 1); q->SetLineWidth(3); q->SetNpx(300); q->Draw("same"); }
		std::map<TString, std::pair<Int_t, Int_t>> mk = { { "C+C", { 24, 20 } }, { "Ar+Ca", { 30, 29 } }, { "Ca+Ca", { 30, 29 } }, { "Kr+Zr", { 26, 22 } }, { "Au+Au", { 25, 21 } }, { "Ni+Ni", { 27, 33 } } };
		TLegend * l = leg(0.53, 0.15, 0.97, 0.33, 0.03); l->SetNColumns(2); l->SetHeader("TAPS (inclusive)");
		std::map<TString, Bool_t> seen;
		for (auto & q : w) { const Bool_t pi = q.q == "pi0A"; if ((!pi && q.q != "etaA") || q.cls != "incl" || !mk.count(q.sys)) continue;
			TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, q.E / (pi ? thrPi : thrEta), q.v); g->SetPointError(0, 0, TMath::Hypot(q.e, q.es));
			stg(g, cLit, pi ? mk[q.sys].first : mk[q.sys].second, 1.7); g->Draw("p same");
			const TString key = q.sys == "Ca+Ca" ? "Ar+Ca" : q.sys; if (pi && !seen[key]) { seen[key] = kTRUE; l->AddEntry(g, key == "Ar+Ca" ? "Ar+Ca, Ca+Ca" : key.Data(), "p"); } }
		TGraphErrors * gO = new TGraphErrors(), * gOe = new TGraphErrors();
		for (Int_t i = 0; i < kC; i++) { const Double_t o = 1 + (1 - i) * 0.05;
			for (Int_t k = 0; k < 2; k++) { TH1 * h = k ? em : pm, * hs = k ? ems : pms; const Double_t x = E0 / (k ? thrEta : thrPi) * o, v = h->GetBinContent(i + 1) / aPart[i], es = hs->GetBinError(i + 1) / aPart[i];
				TGraphErrors * g = k ? gOe : gO; g->SetPoint(i, x, v); g->SetPointError(i, 0, h->GetBinError(i + 1) / aPart[i]);
				TBox * b = new TBox(x * 0.982, v - es, x * 1.018, v + es); b->SetFillStyle(0); b->SetLineColor(cOur); b->SetLineWidth(2); b->Draw(); } }
		stg(gO, cOur, 24, 2.0); stg(gOe, cOur, 20, 2.0); gO->SetLineWidth(2); gOe->SetLineWidth(2); gO->Draw("p same"); gOe->Draw("p same");
		TLegend * l2 = leg(0.16, 0.84, 0.62, 0.955, 0.03); l2->SetMargin(0.16); l2->AddEntry(gOe, "this analysis, " + kLabel, "p"); l2->AddEntry(fp, "TAPS fit to all systems", "l");
		l->Draw(); l2->Draw();
		gTex->SetTextColor(kGray + 2); text(0.74, 0.90, "#pi^{0}", 0.075); text(0.24, 0.50, "#eta", 0.075); gTex->SetTextColor(kBlack);
		save(c, "world_threshold");
	}
	// ---- eta/pi0 [%] vs beam energy, linear: TAPS inclusive, TAPS fits, this analysis 0-30 %
	{
		const Int_t cT = kBlue + 2, cOur = kRed + 1;
		TCanvas c("cW7", "", 1100, 750); pad(0.11, 0.13, 0.03, 0.04);
		frame("frW7", ";beam energy [A GeV];#eta / #pi^{0} [%]", 0.7, 2.25, 0, 5.5)->GetYaxis()->SetTitleOffset(0.95);
		TF1 * ft = new TF1("ftR2", [&](Double_t * x, Double_t *) { const Double_t p = tapsFit(x[0], mPi); return p > 0 ? 100 * tapsFit(x[0], mEta) / p : 0; }, 0.72, 2.25, 0); ft->SetLineColor(kBlue - 6); ft->SetLineStyle(2); ft->SetLineWidth(3); ft->Draw("same");
		TGraphErrors * gT = new TGraphErrors(); gStyle->SetEndErrorSize(3);
		for (auto & q : w) if (q.q == "etapi0" && q.cls == "incl" && q.ref == "Av03") { gT->SetPoint(gT->GetN(), q.E, 100 * q.v); gT->SetPointError(gT->GetN() - 1, 0, 100 * q.e);
			if (q.E > 1.4) { gTex->SetNDC(kFALSE); gTex->SetTextColor(cT); gTex->SetTextSize(0.038); gTex->SetTextAlign(q.sys == "Ar+Ca" || q.sys == "Ni+Ni" ? 31 : 11);
				gTex->DrawLatex(q.E + (q.sys == "Ar+Ca" || q.sys == "Ni+Ni" ? -0.04 : 0.03), 100 * q.v + (q.sys == "Ca+Ca" ? -0.4 : 0.05), q.sys); gTex->SetNDC(); gTex->SetTextColor(kBlack); } }
		stg(gT, cT, 25, 1.4); gT->Draw("p same");
		const Double_t v = 100 * er->GetBinContent(4), es = 100 * ers->GetBinError(4);
		TBox * b = new TBox(E0 - 0.015, v - es, E0 + 0.015, v + es); b->SetFillStyle(0); b->SetLineColor(cOur); b->Draw();
		TGraphErrors * g = new TGraphErrors(1); g->SetPoint(0, E0, v); g->SetPointError(0, 0, 100 * er->GetBinError(4)); stg(g, cOur, 20, 1.6); g->Draw("p same");
		TLegend * l = leg(0.16, 0.74, 0.75, 0.93, 0.038); l->AddEntry(g, "#eta #rightarrow #gamma#gamma, " + kLabel + ", 0-30 %", "p"); l->AddEntry(gT, "TAPS (inclusive)", "p"); l->AddEntry(ft, "TAPS fit to all systems", "l"); l->Draw();
		gStyle->SetEndErrorSize(0);
		save(c, "world_eta_pi0_percent");
	}
	// ---- inverse slope vs beam energy: TAPS T_B (m_t >= 400 MeV) and this analysis (pi0 T_eff, eta T)
	{
		TCanvas c("cW5", "", 900, 700); pad(0.15, 0.13, 0.03, 0.04);
		frame("frW5", ";E_{beam} [A GeV];T [MeV]", 0.7, 2.1, 30, 130);
		TLegend * l = leg(0.18, 0.66, 0.6, 0.93, 0.032); l->SetNColumns(2);
		world("TB", 1, l, kTRUE);
		TGraphErrors * g = new TGraphErrors();
		for (Int_t i = 0; i < kC; i++) { // pi0 T_eff: T_B(y) = T_eff / cosh(y), statistical and systematic errors (as plots.C)
			TH1 * h = (TH1 *) fs->Get(Form("hT_c%d", i)), * hs = (TH1 *) fs->Get(Form("hT_c%d_sys", i)); TGraphErrors gt;
			for (Int_t b = 1; b <= h->GetNbinsX(); b++) if (h->GetBinContent(b) > 0 && h->GetBinError(b) < 15) { gt.SetPoint(gt.GetN(), h->GetBinCenter(b), h->GetBinContent(b)); gt.SetPointError(gt.GetN() - 1, 0, TMath::Hypot(h->GetBinError(b), hs->GetBinError(b))); }
			TF1 f("fTe", "[0]/cosh(x)", -1, 1); f.SetParameter(0, 85); gt.Fit(&f, "QN0");
			g->SetPoint(i, E0 + (i - 1) * 0.02, f.GetParameter(0)); g->SetPointError(i, 0, f.GetParError(0)); }
		stg(g, colC(0), 29, 1.8); g->Draw("p same"); l->AddEntry(g, "Ag+Ag #pi^{0} T_{eff}", "p");
		TH1 * hT = fe ? (TH1 *) fe->Get("hEtaT") : nullptr;
		if (hT) { TGraphErrors * ge = new TGraphErrors(1); ge->SetPoint(0, E0 + 0.04, hT->GetBinContent(4)); ge->SetPointError(0, 0, hT->GetBinError(4)); stg(ge, colC(1), 33, 1.8); ge->Draw("p same"); l->AddEntry(ge, "Ag+Ag #eta (0-30%)", "p"); }
		l->Draw();
		save(c, "world_slope_energy");
	}
}
