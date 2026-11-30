// eta -> gamma gamma from the injected thermal eta sample, 0-30 %: nominal fit, systematic groups, significance and fake rate, consistency checks.
//   root -l -b -q 'etaInjected.C+("ana","simEta.root","outdir",betaCorr,eBetaCorr,ptMax)'      (MIDRAPIDITY, LABEL, ETA_GEN_T, ETA_GEN_SIGMA_Y: environment, common/paths.sh)
// ana: analysis dir with REF/{exp,sim,yields}.root, EMB_1/exp.root, EMB_2/exp.root
// simEta: histograms of the injected thermal eta -> gamma gamma sample (line shape, acc x eff)
#include "eta.C"
#include "TRandom3.h"
#include "Math/ProbFunc.h"
#include "TGraphErrors.h"
#include <algorithm>
#include <map>

const TString kLabelE = gSystem->Getenv("LABEL") ? gSystem->Getenv("LABEL") : "";

const Double_t kBR = 0.3936;
Double_t kT0 = 0, kSy0 = 0; // generated shape of the injected sample: ETA_GEN_T [GeV], ETA_GEN_SIGMA_Y (environment, datasets/<ds>.conf)
struct F { Double_t N = 0, eN = 0, chi2 = 0; Int_t ndf = 0; Bool_t ok = kFALSE; };
TH1D * gSimRatio = nullptr; // smoothed same/mixed of the simulation without true eta (background model "sim shape x pol1")

F fitRaw(TH1D * s, TH1D * m, const Shape & sh, Double_t delta, Double_t w)
{
	const Res r = fitEta(s, m, sh, delta, w, kFALSE, Form("f%d", gRandom->Integer(1 << 30)));
	F o; o.N = r.N; o.eN = r.eN; o.chi2 = r.chi2; o.ndf = r.ndf; o.ok = r.ok; return o;
}
// background = smoothed simulated same/mixed x (a + b t)
F fitSimBkgRaw(TH1D * same, TH1D * mix, const Shape & sh, Double_t delta)
{
	TH1D * ratio = (TH1D *) same->Clone("rSB"); ratio->SetDirectory(nullptr); ratio->Divide(mix);
	TH1D * S = gSimRatio;
	TF1 f("fSB", [mix, sh, delta, S](Double_t * x, Double_t * p) {
		const Int_t b = mix->FindBin(x[0]); const Double_t m = mix->GetBinContent(b), t = (x[0] - 550.) / 100.;
		return S->Interpolate(x[0]) * (p[0] + p[1] * t) + (m > 0 ? p[2] * shapeFrac(sh, mix->GetXaxis()->GetBinLowEdge(b), mix->GetXaxis()->GetBinUpEdge(b), delta, 1) / m : 0.); }, gFit[0], gFit[1], 3);
	f.SetParameters(1, 0, 0);
	TFitResultPtr r = ratio->Fit(&f, "QNRS0");
	F o; o.N = f.GetParameter(2); o.eN = f.GetParError(2); o.chi2 = f.GetChisquare(); o.ndf = f.GetNDF(); o.ok = r.Get() && r->IsValid(); delete ratio; return o;
}
// extraction closure: true eta pairs of the injected sample (gTrue, same selection) added to the data are recovered as r x core;
// the fitted N is divided by r (deterministic: the fit is linear in the data)
TH1D * gTrue = nullptr; Double_t gLastR = 1;
F correct(F f, F fk, Double_t core) { gLastR = (fk.N - f.N) / core; if (gLastR > 0.3) { f.N /= gLastR; f.eN /= gLastR; } return f; }
F fitN(TH1D * s, TH1D * m, const Shape & sh, Double_t delta, Double_t w)
{
	F f = fitRaw(s, m, sh, delta, w); if (!gTrue || sh.n <= 0) return f;
	TH1D * a = (TH1D *) s->Clone("aInj"); a->Add(gTrue, 2.); F fk = fitRaw(a, m, sh, delta, w); delete a; return correct(f, fk, 2. * sh.n);
}
F fitSimBkg(TH1D * s, TH1D * m, const Shape & sh, Double_t delta)
{
	F f = fitSimBkgRaw(s, m, sh, delta); if (!gTrue || sh.n <= 0) return f;
	TH1D * a = (TH1D *) s->Clone("aInj"); a->Add(gTrue, 2.); F fk = fitSimBkgRaw(a, m, sh, delta); delete a; return correct(f, fk, 2. * sh.n);
}
// eta term at its place plus a copy at d2 (shifted-mass scan); returns the copy
F fitTwo(TH1D * same, TH1D * mix, const Shape & sh, Double_t delta, Double_t d2)
{
	TH1D * ratio = (TH1D *) same->Clone("rTwo"); ratio->SetDirectory(nullptr); ratio->Divide(mix);
	TF1 f("fTwo", [mix, sh, delta, d2](Double_t * x, Double_t * p) {
		const Int_t b = mix->FindBin(x[0]); const Double_t t = (x[0] - 550.) / 100., m = mix->GetBinContent(b);
		const Double_t lo = mix->GetXaxis()->GetBinLowEdge(b), hi = mix->GetXaxis()->GetBinUpEdge(b);
		return p[0] + t * (p[1] + t * (p[2] + t * (p[3] + t * p[4]))) + (m > 0 ? (p[5] * shapeFrac(sh, lo, hi, delta, 1) + p[6] * shapeFrac(sh, lo, hi, d2, 1)) / m : 0.); }, gFit[0], gFit[1], 7);
	f.SetParameters(1, 0, 0, 0, 0, 0, 0); for (Int_t i = gOrder + 1; i < 5; i++) f.FixParameter(i, 0);
	TFitResultPtr r = ratio->Fit(&f, "QNRS0");
	F o; o.N = f.GetParameter(6); o.eN = f.GetParError(6); o.ok = r.Get() && r->IsValid(); delete ratio; return o;
}
// thermal weight d2N/dpt dy (pt [MeV], y_cm)
Double_t thermal(Double_t pt, Double_t y, Double_t T, Double_t sy)
{ const Double_t m = 547.862, mt = TMath::Sqrt(pt * pt + m * m); return pt * mt * TMath::Exp(-mt * TMath::CosH(y) / (T * 1000)) * TMath::Gaus(y, 0, sy); }

Double_t nGen(TFile * fs) { TH3 * g = (TH3 *) fs->Get("hGenEta"); Double_t n = 0; for (Int_t c = 1; c <= kCent; c++) n += g->Integral(0, -1, 0, -1, c, c); return n; }
// acceptance x efficiency (core pairs / generated, 4pi) reweighted to (T, sy): true pairs in (pt, y) of the eta THn, generated in hGenEta
Double_t accWeighted(TFile * fs, const Sel & s, Double_t coreFrac, Double_t T, Double_t sy)
{
	TH3 * g = (TH3 *) fs->Get("hGenEta");
	Double_t gw = 0, g0 = 0;
	for (Int_t i = 1; i <= g->GetNbinsX(); i++) for (Int_t j = 1; j <= g->GetNbinsY(); j++) { Double_t n = 0; for (Int_t c = 1; c <= kCent; c++) n += g->GetBinContent(i, j, c);
		if (n <= 0) continue; const Double_t pt = g->GetXaxis()->GetBinCenter(i), y = g->GetYaxis()->GetBinCenter(j);
		const Double_t r = thermal(pt, y, T, sy) / thermal(pt, y, kT0, kSy0); g0 += n; gw += n * r; }
	Double_t tw = 0, t0 = 0;
	for (Int_t c = s.c1; c <= s.c2; c++) {
		THnF * h = (THnF *) fs->Get(Form("trueEtaEta_c%d", c));
		h->GetAxis(3)->SetRange(gE, h->GetAxis(3)->GetNbins()); h->GetAxis(1)->SetRange(s.pt1, s.pt2); h->GetAxis(2)->SetRange(s.y1 > 0 ? s.y1 : gY1, s.y2 > 0 ? s.y2 : gY2);
		TH2D * p = h->Projection(2, 1);
		for (Int_t i = 1; i <= p->GetNbinsX(); i++) for (Int_t j = 1; j <= p->GetNbinsY(); j++) { const Double_t n = p->GetBinContent(i, j); if (n <= 0) continue;
			const Double_t pt = p->GetXaxis()->GetBinCenter(i), y = p->GetYaxis()->GetBinCenter(j);
			t0 += n; tw += n * thermal(pt, y, T, sy) / thermal(pt, y, kT0, kSy0); }
		delete p;
	}
	return t0 > 0 && gw > 0 ? coreFrac * (tw / t0) / (gw / g0) : 0;
}

struct Var { TString group, name; Double_t Y, eY; };

// ptMax [MeV/c]: pt bins up to this edge (acceptance to 4pi from the injected sample in the same pt range)
void etaInjected(TString ana, TString simEta, TString outdir, Double_t betaCorr, Double_t eBetaCorr, Double_t ptMax)
{
	if (!gSystem->Getenv("ETA_GEN_T") || !gSystem->Getenv("ETA_GEN_SIGMA_Y")) { std::cerr << "etaInjected: ETA_GEN_T, ETA_GEN_SIGMA_Y not set" << std::endl; gSystem->Exit(1); }
	kT0 = atof(gSystem->Getenv("ETA_GEN_T")); kSy0 = atof(gSystem->Getenv("ETA_GEN_SIGMA_Y"));
	gStyle->SetOptStat(0); gStyle->SetOptTitle(0); gSystem->mkdir(outdir, kTRUE);
	TFile * fe = TFile::Open(ana + "/REF/exp.root"), * fsE = TFile::Open(simEta), * fsB = TFile::Open(ana + "/REF/sim.root"), * fy = TFile::Open(ana + "/REF/yields.root");
	TH1 * hEv = (TH1 *) fe->Get("hEvents"); Double_t nEv = 0; for (Int_t c = 0; c < kCent; c++) nEv += hEv->GetBinContent(c + 1);
	TH1 * hPi = (TH1 *) fy->Get("hMult"); Double_t nPi = 0; for (Int_t c = 0; c < kCent; c++) nPi += hEv->GetBinContent(c + 1) / nEv * hPi->GetBinContent(c + 1);
	const Int_t nPt = ((THnF *) fe->Get("sameEta_c0"))->GetAxis(1)->GetNbins();
	const TAxis * ptAxis = ((THnF *) fe->Get("sameEta_c0"))->GetAxis(1);
	Int_t nPtUsed = 0; for (Int_t ip = 1; ip <= nPt; ip++) if (ptAxis->GetBinUpEdge(ip) <= ptMax + 1e-6) nPtUsed = ip;
	const TString ptLabel = ptMax < 1e8 ? Form(", p_{t} < %.0f MeV/c", ptMax) : "";
	const Sel all = { 0, kCent - 1, 1, nPtUsed, "0-30%" + ptLabel };
	FILE * txt = fopen(outdir + "/etaResult.txt", "w");
	auto P = [&](const TString & s) { printf("%s", s.Data()); fprintf(txt, "%s", s.Data()); };
	auto setNominal = [&]() { gY1 = 1; gY2 = 5; gE = 3; gOrder = 3; gFit[0] = 340; gFit[1] = 860; };
	setNominal();
	const Double_t genE = nGen(fsE);
	auto setTrue = [&](const Sel & s) { delete gTrue; gTrue = project(fsE, "trueEta", s, Form("gt%d", gRandom->Integer(1 << 30))); };
	auto shapeOf = [&](TFile * f, const Sel & s, const Shape * tail = nullptr) { TH1D * t = project(f, "trueEta", s, Form("t%d", gRandom->Integer(1 << 30)), 2); Shape sh = trueShape(t, tail); delete t; return sh; };
	// yield per event (4pi, all decays) from a fitted N and the line shape (acc from the injected sample)
	auto yieldOf = [&](Double_t N, const Shape & sh, Double_t events, Double_t acc = -1) { const Double_t a = acc > 0 ? acc : sh.n / genE; return a > 0 ? N / a / kBR / events * betaCorr : 0; };

	// ---- line shape and acceptance
	const Shape sh0 = shapeOf(fsE, all);
	const Double_t d0 = -0.01 * sh0.mu;
	P(Form("injected eta sample: generated %.4g eta (4pi, gamma gamma), true core pairs (0-30 %%, E > 200 MeV, 0.05<y<1.05) %.0f +- %.0f\n", genE, sh0.n, sh0.en));
	P(Form("line shape: mu %.1f MeV, sigma %.1f MeV, tails %.0f %% (shift %+.0f MeV, x %.1f); acc x eff (core / generated, 4pi) %.3e\n", sh0.mu, sh0.sigma, 100 * sh0.ft, sh0.dt, sh0.rt, sh0.n / genE));
	{ const Shape shS = shapeOf(fsB, all); const Double_t effS = shS.n / nGen(fsB) / kBR;
	  P(Form("SMASH true eta pairs: core %.0f +- %.0f, mu %.1f, sigma %.1f; acc x eff per gamma gamma eta %.3e +- %.3e (injected %.3e)\n", shS.n, shS.en, shS.mu, shS.sigma, effS, effS * shS.en / shS.n, sh0.n / genE)); }
	P("line shape vs pt (injected sample): ");
	for (Int_t ip = 1; ip <= nPt; ip++) { const Sel s = { 0, kCent - 1, ip, ip, "" }; const Shape sp = shapeOf(fsE, s); if (sp.n > 0) P(Form(" %.0f-%.0f: %.1f/%.1f", 200. * (ip - 1), 200. * ip, sp.mu, sp.sigma)); }
	P("\n");

	// ---- nominal
	TH1D * sAll = project(fe, "same", all, "sAll"), * mAll = project(fe, "mix", all, "mAll");
	Res rN = fitEta(sAll, mAll, sh0, d0, 1, kFALSE, "nominal");
	setTrue(all); { F f0; f0.N = rN.N; f0.eN = rN.eN; f0.ok = kTRUE; const F fc = fitN(sAll, mAll, sh0, d0, 1); P(Form("extraction closure (true pairs added to the data, nominal fit): %.3f\n", rN.N / fc.N)); }
	const Double_t rClos = gLastR, Y0 = yieldOf(rN.N / rClos, sh0, nEv), eY0 = Y0 * rN.eN / rN.N;
	const Double_t sb = rN.N * 0.954 / sAll->Integral(sAll->FindBin(sh0.mu + d0 - 2 * sh0.sigma), sAll->FindBin(sh0.mu + d0 + 2 * sh0.sigma));
	P(Form("\nNOMINAL: N = %.0f +- %.0f (%.2f sigma stat), S/B = %.2e, chi2/ndf = %.1f/%d\n", rN.N, rN.eN, rN.N / rN.eN, sb, rN.chi2, rN.ndf));
	P(Form("  N(4pi) = %.4f +- %.4f per event (closure-corrected, r = %.3f); eta/pi0 = %.2f +- %.2f %% (pi0 N(4pi) 0-30 %% = %.3f)\n", Y0, eY0, rClos, 100 * Y0 / nPi, 100 * eY0 / nPi, nPi));

	// ---- systematic variations
	// smoothed simulated same/mixed without true eta pairs (SMASH sample): pol4 in 300-900 MeV
	{ TH1D * ss = project(fsB, "same", all, "ssB"), * sm = project(fsB, "mix", all, "smB"), * st = project(fsB, "trueEta", all, "stB");
	  ss->Add(st, -1); TH1D * r = (TH1D *) ss->Clone("simRatioRaw"); r->Divide(sm); TF1 p4("p4", "pol4", 300, 900); r->Fit(&p4, "QNR0");
	  gSimRatio = (TH1D *) r->Clone("simRatio"); gSimRatio->Reset(); for (Int_t b = 1; b <= gSimRatio->GetNbinsX(); b++) gSimRatio->SetBinContent(b, p4.Eval(gSimRatio->GetBinCenter(b))); }
	std::vector<Var> vars;
	auto add = [&](const char * g, const char * n, const F & f, const Shape & sh, Double_t acc = -1) {
		if (!f.ok || f.eN <= 0) { P(Form("  %-6s %-22s fit failed\n", g, n)); return; }
		const Double_t Y = yieldOf(f.N, sh, nEv, acc); vars.push_back({ g, n, Y, TMath::Abs(Y * f.eN / f.N) });
		P(Form("  %-6s %-22s N = %7.0f +- %5.0f (%.2f sigma), chi2/ndf %.1f/%d, N(4pi) = %.4f (%+.1f %%)\n", g, n, f.N, f.eN, f.N / f.eN, f.chi2, f.ndf, Y, 100 * (Y / Y0 - 1))); };
	P("\nvariations:\n");
	for (Int_t o : { 2, 4 }) { gOrder = o; add("BKG", Form("pol%d", o), fitN(sAll, mAll, sh0, d0, 1), sh0); } gOrder = 3;
	add("BKG", "sim shape x pol1", fitSimBkg(sAll, mAll, sh0, d0), sh0);
	const Double_t rg[2][2] = { { 300, 900 }, { 380, 800 } };
	for (auto & r : rg) { gFit[0] = r[0]; gFit[1] = r[1]; add("RANGE", Form("%.0f-%.0f", r[0], r[1]), fitN(sAll, mAll, sh0, d0, 1), sh0); } setNominal();
	for (Int_t e : { 2, 4 }) { gE = e; setTrue(all); const Shape s = shapeOf(fsE, all); TH1D * a = project(fe, "same", all, "sE"), * b = project(fe, "mix", all, "mE");
		add("CUT", Form("E > %.0f MeV", e == 2 ? 150. : 250.), fitN(a, b, s, -0.01 * s.mu, 1), s); } setNominal(); setTrue(all);
	for (Double_t f : { -0.005, -0.015 }) add("SHAPE", Form("position %+.1f %%", 100 * f), fitN(sAll, mAll, sh0, f * sh0.mu, 1), sh0);
	for (Double_t w : { 0.95, 1.05 }) add("SHAPE", Form("width x %.2f", w), fitN(sAll, mAll, sh0, d0, w), sh0);
	{ Shape shS = shapeOf(fsB, all, &sh0); TH1D * keep = gTrue; gTrue = project(fsB, "trueEta", all, "gtS"); // closure with the SMASH true pairs themselves
	  add("SHAPE", "SMASH true pairs", fitN(sAll, mAll, shS, -0.01 * shS.mu, 1), shS, sh0.n / genE); delete gTrue; gTrue = keep; }
	for (auto tv : { std::make_pair(kT0 - 0.015, kSy0), std::make_pair(kT0 + 0.015, kSy0), std::make_pair(kT0, 0.8 * kSy0), std::make_pair(kT0, 1.2 * kSy0) }) {
		const Double_t a = accWeighted(fsE, all, sh0.n / genE, tv.first, tv.second);
		F f; f.N = rN.N / rClos; f.eN = rN.eN / rClos; f.chi2 = rN.chi2; f.ndf = rN.ndf; f.ok = kTRUE;
		add("ACC", Form("T %.0f, sigma_y %.2f", 1000 * tv.first, tv.second), f, sh0, a); }
	for (const char * e : { "EMB_1", "EMB_2" }) { TFile * fx = TFile::Open(ana + "/" + e + "/exp.root"); if (!fx) continue;
		TH1D * a = project(fx, "same", all, Form("s%s", e)), * b = project(fx, "mix", all, Form("m%s", e)); add("EFF", e, fitN(a, b, sh0, d0, 1), sh0); }
	// groups: r.m.s. around nominal; with the Barlow test per variation (as at 1.58) and without
	std::map<TString, std::vector<Double_t>> grp, grpNB;
	for (auto & v : vars) { const Double_t d2 = TMath::Power(v.Y - Y0, 2), b = TMath::Abs(v.eY * v.eY - eY0 * eY0);
		grp[v.group].push_back(v.group == "ACC" ? d2 : TMath::Max(d2 - b, 0.)); grpNB[v.group].push_back(d2); }
	Double_t sys2 = 0, sys2NB = 0, bkgN = 0;
	P("\nsystematic groups (r.m.s. around nominal), relative to N(4pi): with Barlow test / without\n");
	for (auto & g : grp) { Double_t s = 0, t = 0; for (Double_t x : g.second) s += x; for (Double_t x : grpNB[g.first]) t += x;
		s = TMath::Sqrt(s / g.second.size()); t = TMath::Sqrt(t / g.second.size());
		if (g.first == "EFF") { s = TMath::Hypot(s, Y0 * eBetaCorr / betaCorr); t = TMath::Hypot(t, Y0 * eBetaCorr / betaCorr); }
		if (g.first == "BKG") bkgN = t / Y0 * rN.N / rClos;
		sys2 += s * s; sys2NB += t * t; P(Form("  %-6s %5.1f %%  %5.1f %%\n", g.first.Data(), 100 * s / Y0, 100 * t / Y0)); }
	const Double_t sys = TMath::Sqrt(sys2), sysNB = TMath::Sqrt(sys2NB);
	P(Form("RESULT (Barlow): N(4pi) = %.4f +- %.4f (stat) +- %.4f (sys) per event (0-30 %%); eta/pi0 = %.2f +- %.2f +- %.2f %%\n", Y0, eY0, sys, 100 * Y0 / nPi, 100 * eY0 / nPi, 100 * sys / nPi));
	P(Form("RESULT (no Barlow): N(4pi) = %.4f +- %.4f (stat) +- %.4f (sys); eta/pi0 = %.2f +- %.2f +- %.2f %%\n", Y0, eY0, sysNB, 100 * Y0 / nPi, 100 * eY0 / nPi, 100 * sysNB / nPi));
	P(Form("significance with the background-model systematic (no Barlow): N / sqrt(stat^2 + BKG^2) = %.2f\n", rN.N / rClos / TMath::Hypot(rN.eN / rClos, bkgN)));
	{ // 90 % CL upper limit, flat prior N >= 0, Gaussian with stat (+) sys
		const Double_t e = TMath::Hypot(eY0, sysNB); auto cdf = [&](Double_t x) { return ROOT::Math::normal_cdf(x, e, Y0); };
		const Double_t c0 = cdf(0), t = c0 + 0.9 * (1 - c0); Double_t lo = 0, hi = Y0 + 10 * e; for (Int_t i = 0; i < 200; i++) { const Double_t mid = 0.5 * (lo + hi); (cdf(mid) < t ? lo : hi) = mid; }
		P(Form("90 %% CL upper limit: N(4pi) < %.4f, eta/pi0 < %.2f %%\n", lo, 100 * lo / nPi)); }
	FILE * pl = fopen(outdir + "/eta_for_plots.txt", "w"); // value stat sys limit (limit 0: central value drawn)
	fprintf(pl, "%.4f %.4f %.4f 0\n%.5f %.5f %.5f 0\n", Y0, eY0, sysNB, Y0 / nPi, eY0 / nPi, sysNB / nPi); fclose(pl);

	// ---- fake rate: shifted-mass scan (eta term kept), simulation without true eta, toys from the background-only fit
	P("\nfake-signal tests (no closure correction):\n"); TH1D * keepTrue = gTrue; gTrue = nullptr;
	std::vector<Double_t> pulls; gFit[0] = 300; gFit[1] = 900;
	TGraph * gScan = new TGraph();
	for (Double_t mu = 400; mu <= 750; mu += 10) { if (TMath::Abs(mu - sh0.mu - d0) < 2.5 * sh0.sigma) continue; const F f = fitTwo(sAll, mAll, sh0, d0, mu - sh0.mu); if (f.ok && f.eN > 0) { pulls.push_back(f.N / f.eN); gScan->SetPoint(gScan->GetN(), mu, f.N / f.eN); } }
	setNominal();
	P(Form("  shifted-mass scan (%zu masses, correlated): mean %.2f, r.m.s. %.2f, max |N/sigma| %.2f\n", pulls.size(), TMath::Mean(pulls.size(), pulls.data()), TMath::RMS(pulls.size(), pulls.data()),
	       TMath::Max(TMath::Abs(*std::min_element(pulls.begin(), pulls.end())), *std::max_element(pulls.begin(), pulls.end()))));
	{ TH1D * ss = project(fsB, "same", all, "ssB2"), * sm = project(fsB, "mix", all, "smB2"), * st = project(fsB, "trueEta", all, "stB2"); ss->Add(st, -1);
	  const F f = fitN(ss, sm, sh0, 0, 1); P(Form("  SMASH simulation without true eta: N/sigma = %.2f\n", f.N / f.eN));
	  TH1D * se = project(fsE, "same", all, "ssE"), * me = project(fsE, "mix", all, "smE"), * te = project(fsE, "trueEta", all, "stE");
	  const F fi = fitN(se, me, sh0, 0, 1); P(Form("  injected sample, fit as data: N = %.0f +- %.0f, true core %.0f -> %.3f +- %.3f\n", fi.N, fi.eN, sh0.n, fi.N / sh0.n, fi.eN / sh0.n));
	  se->Add(te, -1); const F fb = fitN(se, me, sh0, 0, 1); P(Form("  injected sample without its true eta pairs: N/sigma = %.2f\n", fb.N / fb.eN)); }
	{ // toys: background-only fit of the data, Gaussian fluctuations with the data errors
		TH1D * r = (TH1D *) sAll->Clone("rToy"); r->Divide(mAll); TF1 b0("b0", "pol3", gFit[0], gFit[1]); TF1 bx("bx", [](Double_t * x, Double_t * p) { const Double_t t = (x[0] - 550.) / 100.; return p[0] + t * (p[1] + t * (p[2] + t * p[3])); }, gFit[0], gFit[1], 4);
		bx.SetParameters(1, 0, 0, 0); r->Fit(&bx, "QNR0");
		TRandom3 rnd(7); Int_t n3 = 0; std::vector<Double_t> pz;
		for (Int_t i = 0; i < 300; i++) { TH1D * toy = (TH1D *) sAll->Clone("toy"); for (Int_t k = 1; k <= toy->GetNbinsX(); k++) { const Double_t x = toy->GetBinCenter(k), m = mAll->GetBinContent(k);
				toy->SetBinContent(k, rnd.Gaus(bx.Eval(x) * m, sAll->GetBinError(k))); toy->SetBinError(k, sAll->GetBinError(k)); }
			const F f = fitN(toy, mAll, sh0, d0, 1); if (f.ok && f.eN > 0) { pz.push_back(f.N / f.eN); if (f.N / f.eN > rN.N / rN.eN) n3++; } delete toy; }
		P(Form("  %zu toys without eta: N/sigma mean %.2f, r.m.s. %.2f; fraction above the data value %.3f\n", pz.size(), TMath::Mean(pz.size(), pz.data()), TMath::RMS(pz.size(), pz.data()), (Double_t) n3 / pz.size())); }

	// ---- consistency checks
	gTrue = keepTrue;
	P("\nconsistency checks (nominal fit, closure-corrected per selection):\n");
	{ // free position and width
		const Res rf = fitEta(sAll, mAll, sh0, d0, 1, kTRUE, "free");
		P(Form("  free position and width: N = %.0f +- %.0f, peak %.1f +- %.1f MeV (sim %.1f), width x %.2f +- %.2f\n", rf.N, rf.eN, sh0.mu + rf.delta, rf.eDelta, sh0.mu, rf.w, rf.eW)); }
	setTrue(all);
	TGraphErrors * gCut = new TGraphErrors(), * gPt = new TGraphErrors(), * gC = new TGraphErrors();
	{ Int_t k = 0; for (Int_t e = 2; e <= 5; e++) { gE = e; setTrue(all); const Shape s = shapeOf(fsE, all); TH1D * a = project(fe, "same", all, "sC"), * b = project(fe, "mix", all, "mC"); const F f = fitN(a, b, s, -0.01 * s.mu, 1);
		const Double_t Y = yieldOf(f.N, s, nEv); const Double_t thr = ((THnF *) fe->Get("sameEta_c0"))->GetAxis(3)->GetBinLowEdge(e);
		P(Form("  photons > %.0f MeV: N = %.0f +- %.0f (%.1f sigma), true core %.0f, N(4pi) = %.4f +- %.4f\n", thr, f.N, f.eN, f.N / f.eN, s.n, Y, TMath::Abs(Y * f.eN / f.N)));
		gCut->SetPoint(k, thr, Y); gCut->SetPointError(k, 0, TMath::Abs(Y * f.eN / f.N)); k++; } setNominal(); setTrue(all); }
	// mass panels (same - fitted background, fitted signal): the check selections refitted with the same settings (fitEta, fixed shape)
	struct Pan { TH1D * sub = nullptr, * sig = nullptr; TString label; Double_t chi2 = 0, N = 0, eN = 0; Int_t ndf = 0; };
	std::vector<Pan> pans;
	auto keep = [&](TH1D * a, TH1D * b, const Shape & sp, Double_t d, const TString & label) {
		const Res r = fitEta(a, b, sp, d, 1, kFALSE, Form("pan%zu", pans.size())); if (!r.ok) return; Pan q; q.label = label; q.chi2 = r.chi2; q.ndf = r.ndf; q.N = r.N; q.eN = r.eN;
		q.sub = (TH1D *) a->Clone(Form("sub%zu", pans.size())); q.sub->SetDirectory(nullptr); q.sig = (TH1D *) a->Clone(Form("sig%zu", pans.size())); q.sig->SetDirectory(nullptr); q.sig->Reset();
		for (Int_t k = 1; k <= a->GetNbinsX(); k++) { const Double_t x = a->GetBinCenter(k), t = (x - 550.) / 100., m = b->GetBinContent(k);
			const Double_t pol = r.fit->GetParameter(0) + t * (r.fit->GetParameter(1) + t * (r.fit->GetParameter(2) + t * (r.fit->GetParameter(3) + t * r.fit->GetParameter(4))));
			q.sub->SetBinContent(k, a->GetBinContent(k) - pol * m); q.sub->SetBinError(k, TMath::Hypot(a->GetBinError(k), pol * b->GetBinError(k)));
			q.sig->SetBinContent(k, r.N * shapeFrac(sp, a->GetXaxis()->GetBinLowEdge(k), a->GetXaxis()->GetBinUpEdge(k), r.fit->GetParameter(6), r.fit->GetParameter(7))); }
		pans.push_back(q); };
	keep(sAll, mAll, sh0, d0, "0-30%" + ptLabel);
	{ Int_t k = 0; const Int_t pb[3][2] = { { 1, 2 }, { 3, 3 }, { 4, 6 } };
	  for (auto & p : pb) { if (p[1] > nPtUsed) continue; const Sel s = { 0, kCent - 1, p[0], p[1], "" }; setTrue(s); const Shape sp = shapeOf(fsE, s, &sh0); TH1D * a = project(fe, "same", s, "sP"), * b = project(fe, "mix", s, "mP"); const F f = fitN(a, b, sp, -0.01 * sp.mu, 1);
		const Double_t Y = yieldOf(f.N, sp, nEv); P(Form("  pt %.0f-%.0f MeV/c: N = %.0f +- %.0f, true core %.0f, N(4pi) from this bin = %.4f +- %.4f\n", 200. * (p[0] - 1), 200. * p[1], f.N, f.eN, sp.n, Y, TMath::Abs(Y * f.eN / f.N)));
		gPt->SetPoint(k, 100. * (p[0] - 1 + p[1]), Y); gPt->SetPointError(k, 0, TMath::Abs(Y * f.eN / f.N)); k++; keep(a, b, sp, -0.01 * sp.mu, Form("0-30%%, %.0f-%.0f MeV/c", 200. * (p[0] - 1), 200. * p[1])); } }
	{ const Int_t yb[2][2] = { { 1, 2 }, { 3, 5 } };
	  for (auto & q : yb) { Sel s = all; s.y1 = q[0]; s.y2 = q[1]; setTrue(s); const Shape sp = shapeOf(fsE, s, &sh0); TH1D * a = project(fe, "same", s, "sY"), * b = project(fe, "mix", s, "mY"); const F f = fitN(a, b, sp, -0.01 * sp.mu, 1);
		const Double_t Y = yieldOf(f.N, sp, nEv); P(Form("  y_cm bins %d-%d: N = %.0f +- %.0f, true core %.0f, N(4pi) from this range = %.4f +- %.4f\n", q[0], q[1], f.N, f.eN, sp.n, Y, TMath::Abs(Y * f.eN / f.N)));
		keep(a, b, sp, -0.01 * sp.mu, Form("0-30%%, %.2f < y_{cm} < %.2f", 0.05 + 0.2 * (q[0] - 1), 0.05 + 0.2 * q[1])); } }
	for (Int_t c = 0; c < kCent; c++) { const Sel s = { c, c, 1, all.pt2, "" }; setTrue(s); const Shape sp = shapeOf(fsE, s, &sh0); TH1D * a = project(fe, "same", s, "sCe"), * b = project(fe, "mix", s, "mCe"); const F f = fitN(a, b, sp, -0.01 * sp.mu, 1);
		TH3 * g = (TH3 *) fsE->Get("hGenEta"); const Double_t gc = g->Integral(0, -1, 0, -1, c + 1, c + 1);
		const Double_t Y = gc > 0 && sp.n > 0 ? f.N / (sp.n / gc) / kBR / hEv->GetBinContent(c + 1) * betaCorr : 0;
		P(Form("  %d-%d0 %%: N = %.0f +- %.0f, N(4pi) = %.4f +- %.4f, eta/pi0 = %.2f +- %.2f %%\n", 10 * c, c + 1, f.N, f.eN, Y, TMath::Abs(Y * f.eN / f.N), 100 * Y / hPi->GetBinContent(c + 1), 100 * TMath::Abs(Y * f.eN / f.N) / hPi->GetBinContent(c + 1)));
		gC->SetPoint(c, 5 + 10 * c, Y); gC->SetPointError(c, 0, TMath::Abs(Y * f.eN / f.N)); keep(a, b, sp, -0.01 * sp.mu, Form("%d-%d0%%", 10 * c, c + 1)); }

	// ---- plots
	TCanvas c1("c1", "", 800, 800); TPad * top = new TPad("top", "", 0, 0.3, 1, 1), * bot = new TPad("bot", "", 0, 0, 1, 0.3); top->Draw(); bot->Draw();
	drawFit(top, bot, rN, sh0, kLabelE + ", 0-30%" + ptLabel + ", E_{#gamma} > 200 MeV", rN.N / rN.eN);
	{ top->cd(); TLatex tx; tx.SetNDC(); tx.SetTextSize(0.045); tx.DrawLatex(0.23, 0.72, Form("#mu = %.0f MeV/c^{2}, #sigma = %.0f MeV/c^{2}, S/B = %.1e", sh0.mu + d0, sh0.sigma, sb)); }
	c1.SaveAs(outdir + "/eta_fit_data.png"); c1.SaveAs(outdir + "/eta_fit_data.pdf");
	auto gplot = [&](TGraphErrors * g, const char * name, const char * xt, Double_t x0, Double_t x1) { TCanvas c("cg", "", 700, 500); c.SetLeftMargin(0.15); TH1F * fr = new TH1F(Form("fr_%s", name), Form(";%s;N_{#eta}(4#pi) per event", xt), 10, x0, x1);
		Double_t lo = 0, hi = Y0; for (Int_t i = 0; i < g->GetN(); i++) { lo = TMath::Min(lo, g->GetY()[i] - TMath::Abs(g->GetEY()[i])); hi = TMath::Max(hi, g->GetY()[i] + TMath::Abs(g->GetEY()[i])); }
		c.SetTopMargin(0.12); fr->SetMinimum(lo - 0.08 * (hi - lo)); fr->SetMaximum(hi + 0.08 * (hi - lo)); fr->Draw();
		TLine * z = new TLine(x0, 0, x1, 0); z->Draw(); TLine * l = new TLine(x0, Y0, x1, Y0); l->SetLineStyle(2); l->Draw(); g->SetMarkerStyle(20); g->Draw("p same");
		TLatex tl; tl.SetNDC(); tl.SetTextSize(0.05); tl.SetTextFont(42); tl.DrawLatex(0.15, 0.92, TString(name).Contains("centrality") ? kLabelE : kLabelE + ", 0-30%");
		c.SaveAs(outdir + "/" + name + ".png"); c.SaveAs(outdir + "/" + name + ".pdf"); delete fr; };
	gplot(gCut, "eta_check_cut", "E_{#gamma} threshold [MeV]", 100, 350);
	gplot(gPt, "eta_check_pt", "p_{t} [MeV/c]", 0, 1200); gplot(gC, "eta_check_centrality", "centrality [%]", 0, 30);
	{ TCanvas c("cs", "", 700, 500); c.SetLeftMargin(0.13); TH1F * fr = new TH1F("frS", ";#mu' [MeV/c^{2}];N/#sigma_{N}", 10, 390, 760); fr->SetMinimum(-5); fr->SetMaximum(5); fr->Draw();
	  gScan->SetMarkerStyle(20); gScan->Draw("p same"); TLine * l = new TLine(390, 0, 760, 0); l->Draw();
	  c.SetTopMargin(0.12); TLatex tl; tl.SetNDC(); tl.SetTextSize(0.05); tl.SetTextFont(42); tl.DrawLatex(0.13, 0.92, kLabelE + ", 0-30%"); c.SaveAs(outdir + "/eta_mass_scan.png"); c.SaveAs(outdir + "/eta_mass_scan.pdf"); }
	{ TCanvas c("cv", "", 800, 500); c.SetLeftMargin(0.13); c.SetBottomMargin(0.3); TH1F * fr = new TH1F("frV", ";;N_{#eta}(4#pi) per event", vars.size() + 1, 0, vars.size() + 1);
	  fr->GetXaxis()->SetBinLabel(1, "nominal"); for (size_t i = 0; i < vars.size(); i++) fr->GetXaxis()->SetBinLabel(i + 2, vars[i].group + " " + vars[i].name);
	  TGraphErrors * g = new TGraphErrors(); g->SetPoint(0, 0.5, Y0); g->SetPointError(0, 0, eY0);
	  for (size_t i = 0; i < vars.size(); i++) { g->SetPoint(i + 1, i + 1.5, vars[i].Y); g->SetPointError(i + 1, 0, TMath::Abs(vars[i].eY)); }
	  Double_t lo = 0, hi = Y0; for (Int_t i = 0; i < g->GetN(); i++) { lo = TMath::Min(lo, g->GetY()[i] - g->GetEY()[i]); hi = TMath::Max(hi, g->GetY()[i] + g->GetEY()[i]); }
	  fr->SetMinimum(lo - 0.08 * (hi - lo)); fr->SetMaximum(hi + 0.08 * (hi - lo)); fr->Draw();
	  g->SetMarkerStyle(20); g->Draw("p same"); TLine * z = new TLine(0, 0, vars.size() + 1, 0); z->Draw();
	  c.SetTopMargin(0.12); TLatex tl; tl.SetNDC(); tl.SetTextSize(0.05); tl.SetTextFont(42); tl.DrawLatex(0.13, 0.92, kLabelE + ", 0-30%"); c.SaveAs(outdir + "/eta_variations.png"); c.SaveAs(outdir + "/eta_variations.pdf"); }
	fclose(txt);
	{ // panel order: 0-30 % and classes; pt and rapidity
		auto rank = [&](const TString & l) { if (l == "0-30%" + ptLabel) return 0; if (!l.BeginsWith("0-30")) return 1; if (l.Contains("MeV/c")) return 2; if (l.Contains("y_{cm}")) return 3; return 4; };
		std::stable_sort(pans.begin(), pans.end(), [&](const Pan & x, const Pan & y) { return rank(x.label) < rank(y.label); });
		const Int_t nc = 4, nr = (pans.size() + nc - 1) / nc; TCanvas cp("cp", "", 1250, 280 * nr + 60); cp.SetTopMargin(0); 
		TPad * pt = new TPad("ptop", "", 0, 1 - 50. / (280 * nr + 60), 1, 1); pt->Draw(); pt->cd(); TLatex hd; hd.SetNDC(); hd.SetTextFont(42); hd.SetTextSize(0.6); hd.DrawLatex(0.01, 0.25, kLabelE);
		cp.cd(); TPad * pb = new TPad("pbot", "", 0, 0, 1, 1 - 50. / (280 * nr + 60)); pb->Draw(); pb->Divide(nc, nr, 0.002, 0.002);
		for (size_t i = 0; i < pans.size(); i++) { pb->cd(i + 1); gPad->SetLeftMargin(0.17); gPad->SetRightMargin(0.03); gPad->SetTopMargin(0.06); gPad->SetBottomMargin(0.13);
			TH1D * h = pans[i].sub; h->GetXaxis()->SetRangeUser(gFit[0], gFit[1]); h->SetMarkerStyle(20); h->SetMarkerSize(0.7); h->SetMarkerColor(kAzure + 2); h->SetLineColor(kAzure + 2);
			Double_t lo = 0, hi = 0; for (Int_t k = h->FindBin(gFit[0] + 1); k <= h->FindBin(gFit[1] - 1); k++) { lo = TMath::Min(lo, h->GetBinContent(k) - h->GetBinError(k)); hi = TMath::Max(hi, h->GetBinContent(k) + h->GetBinError(k)); }
			h->SetMinimum(lo - 0.05 * (hi - lo)); h->SetMaximum(hi + 0.45 * (hi - lo)); h->SetTitle(";M_{#gamma#gamma} [MeV/c^{2}];same - background");
			for (TAxis * ax : { h->GetXaxis(), h->GetYaxis() }) { ax->SetLabelSize(0.06); ax->SetTitleSize(0.065); } h->GetYaxis()->SetTitleOffset(1.3); h->GetXaxis()->SetNdivisions(505); h->Draw("e");
			TLine * z = new TLine(gFit[0], 0, gFit[1], 0); z->SetLineStyle(3); z->Draw(); pans[i].sig->SetLineColor(kBlack); pans[i].sig->SetLineWidth(2); pans[i].sig->GetXaxis()->SetRangeUser(gFit[0], gFit[1]); pans[i].sig->Draw("hist c same");
			TLatex t; t.SetNDC(); t.SetTextFont(42); t.SetTextSize(0.06); t.DrawLatex(0.20, 0.86, pans[i].label);
			t.DrawLatex(0.20, 0.78, Form("N = %.0f #pm %.0f", pans[i].N, pans[i].eN)); t.SetTextAlign(31); t.DrawLatex(0.95, 0.78, Form("#chi^{2}/ndf %.1f/%d", pans[i].chi2, pans[i].ndf)); }
		cp.SaveAs(outdir + "/eta_peaks.png"); cp.SaveAs(outdir + "/eta_peaks.pdf"); }
}
