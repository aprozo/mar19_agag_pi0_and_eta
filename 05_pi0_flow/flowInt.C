// pi0 v1, v2 in integrated bins (Fourier estimator on N_PHI_BINS dphi bins, same signal extraction as flow.C), per class and 0-30 %:
//   v1(pt), v2(pt) y-integrated (0.15 < y_cm < 0.65); v1(y) pt-integrated; v2 pt- and y-integrated; quadrant estimator (METHOD)
//   root -l -b -q 'flowInt.C+("exp.root","parameters.conf","out.root")'
#include "flow.C"

const Double_t kYLo = 0.15, kYHi = 0.65;
const Double_t kPtE[5] = { 100, 300, 500, 700, 900 }, kYE[6] = { 0.15, 0.25, 0.35, 0.45, 0.55, 0.65 };

// merged bins: (a) peripheral forward, (b) central low y (null check)
struct Contrast { std::vector<Int_t> cls; Double_t pt1, pt2, y1, y2; const char * name; };
const Int_t kNContrast = 16;
const Contrast kContrast[kNContrast] = {
	{ { 2 }, 100, 500, 0.45, 0.65, "20-30% fw pt100-500" }, { { 2 }, 500, 900, 0.45, 0.65, "20-30% fw pt500-900" }, { { 2 }, 300, 700, 0.45, 0.65, "20-30% fw pt300-700" }, { { 2 }, 100, 900, 0.45, 0.65, "20-30% fw pt100-900" },
	{ { 1, 2 }, 100, 500, 0.45, 0.65, "10-30% fw pt100-500" }, { { 1, 2 }, 500, 900, 0.45, 0.65, "10-30% fw pt500-900" }, { { 1, 2 }, 300, 700, 0.45, 0.65, "10-30% fw pt300-700" }, { { 1, 2 }, 100, 900, 0.45, 0.65, "10-30% fw pt100-900" },
	{ { 0 }, 100, 500, 0.15, 0.35, "0-10% low-y pt100-500" }, { { 0 }, 500, 900, 0.15, 0.35, "0-10% low-y pt500-900" }, { { 0 }, 300, 700, 0.15, 0.35, "0-10% low-y pt300-700" }, { { 0 }, 100, 900, 0.15, 0.35, "0-10% low-y pt100-900" },
	{ { 1, 2 }, 100, 500, 0.15, 0.35, "10-30% low-y pt100-500" }, { { 1, 2 }, 500, 900, 0.15, 0.35, "10-30% low-y pt500-900" }, { { 1, 2 }, 300, 700, 0.15, 0.35, "10-30% low-y pt300-700" }, { { 1, 2 }, 100, 900, 0.15, 0.35, "10-30% low-y pt100-900" } };

struct PhiDist { std::vector<Double_t> n, e; std::vector<Double_t> nf, ef; Bool_t ok = kFALSE; }; // nf: fine dphi bins (quadrants)

// signal per dphi bin: same - k(dphi) mixed in the pi0 window minus sideband interpolation (flow.C)
PhiDist extract(THnF * same, THnF * mix, Double_t pt1, Double_t pt2, Double_t y1, Double_t y2, Int_t nPhi, const GlobalParameters & par)
{
	PhiDist d;
	for (THnF * h : { same, mix }) { h->GetAxis(2)->SetRangeUser(pt1 + 1e-3, pt2 - 1e-3); h->GetAxis(3)->SetRangeUser(y1 + 1e-4, y2 - 1e-4); }
	TH2D * s2 = same->Projection(1, 0, "E"); s2->SetName("fs2"); TH2D * m2 = mix->Projection(1, 0, "E"); m2->SetName("fm2");
	const Int_t nMass = s2->GetNbinsX(), nFine = s2->GetNbinsY(), rPhi = nFine / nPhi;
	const Int_t n1 = s2->GetXaxis()->FindBin(par.NORM_MIN + 1e-3), n2 = s2->GetXaxis()->FindBin(par.NORM_MAX - 1e-3);
	TH2D * sig = (TH2D *) s2->Clone("fsig");
	for (Int_t j = 1; j <= nFine; j++) {
		const Double_t im = m2->Integral(n1, n2, j, j), k = im > 0 ? s2->Integral(n1, n2, j, j) / im : 0;
		for (Int_t b = 1; b <= nMass; b++) { sig->SetBinContent(b, j, s2->GetBinContent(b, j) - k * m2->GetBinContent(b, j));
			sig->SetBinError(b, j, TMath::Sqrt(TMath::Power(s2->GetBinError(b, j), 2) + TMath::Power(k * m2->GetBinError(b, j), 2))); }
	}
	TH1D * sigM = sig->ProjectionX("fsigM", 1, nFine, "e");
	const Double_t side = 0.5 * (sigM->GetBinContent(sigM->FindBin(75.)) + sigM->GetBinContent(sigM->FindBin(205.)));
	const Double_t amp = sigM->GetBinContent(sigM->FindBin(135.)) - side;
	TF1 fPeak("fPeakI", "gaus(0)+pol1(3)", 70, 210);
	Bool_t ok = kFALSE;
	if (amp > 0) { fPeak.SetParameters(amp, 135, 16, side, 0); fPeak.SetParLimits(0, 0, 5 * amp); fPeak.SetParLimits(1, 122, 148); fPeak.SetParLimits(2, 9, 28);
		TFitResultPtr r = sigM->Fit(&fPeak, "QNRS0"); ok = r.Get() && r->IsValid(); }
	if (ok) {
		const Double_t mean = fPeak.GetParameter(1), sigma = fPeak.GetParameter(2);
		const Int_t w1 = sigM->FindBin(mean - par.WINDOW_SIGMA * sigma), w2 = sigM->FindBin(mean + par.WINDOW_SIGMA * sigma);
		const Int_t l1 = sigM->FindBin(mean - 5 * sigma), l2 = TMath::Min(sigM->FindBin(mean - 3 * sigma), w1 - 1);
		const Int_t u1 = TMath::Max(sigM->FindBin(mean + 3 * sigma), w2 + 1), u2 = sigM->FindBin(mean + 5 * sigma);
		auto yield = [&](Int_t j1, Int_t j2, Double_t & n, Double_t & e) { Double_t eW, eL, eU;
			const Double_t W = sig->IntegralAndError(w1, w2, j1, j2, eW), L = sig->IntegralAndError(l1, l2, j1, j2, eL), U = sig->IntegralAndError(u1, u2, j1, j2, eU);
			const Double_t fL = 0.5 * (w2 - w1 + 1) / (l2 - l1 + 1), fU = 0.5 * (w2 - w1 + 1) / (u2 - u1 + 1);
			n = W - fL * L - fU * U; e = TMath::Sqrt(eW * eW + fL * fL * eL * eL + fU * fU * eU * eU); };
		d.n.resize(nPhi); d.e.resize(nPhi); for (Int_t j = 0; j < nPhi; j++) yield(j * rPhi + 1, (j + 1) * rPhi, d.n[j], d.e[j]);
		d.nf.resize(nFine); d.ef.resize(nFine); for (Int_t j = 0; j < nFine; j++) yield(j + 1, j + 1, d.nf[j], d.ef[j]);
		d.ok = kTRUE;
	}
	delete s2; delete m2; delete sig; delete sigM;
	return d;
}

// quadrant estimator from the fine dphi bins (flow.C method 2)
Vn quadrants(const PhiDist & d)
{
	Vn v; const Int_t nFine = d.nf.size(), rQ = nFine / 4, half = rQ / 2;
	Double_t q[4], eq[4];
	for (Int_t k = 0; k < 4; k++) { q[k] = 0; Double_t e2 = 0; for (Int_t i = 0; i < rQ; i++) { const Int_t j = (nFine / 2 + k * rQ - half + i + nFine) % nFine; q[k] += d.nf[j]; e2 += d.ef[j] * d.ef[j]; } eq[k] = TMath::Sqrt(e2); }
	const Double_t in = q[0] + q[2], outp = q[1] + q[3], tot = in + outp;
	if (tot <= 0) return v;
	const Double_t eIn = TMath::Hypot(eq[0], eq[2]), eOut = TMath::Hypot(eq[1], eq[3]);
	v.v[1] = TMath::PiOver4() * (in - outp) / tot; v.e[1] = TMath::PiOver4() * 2 * TMath::Sqrt(outp * outp * eIn * eIn + in * in * eOut * eOut) / (tot * tot);
	v.v[0] = TMath::Pi() / (2 * TMath::Sqrt2()) * (q[0] - q[2]) / tot; v.e[0] = TMath::Pi() / (2 * TMath::Sqrt2()) * TMath::Hypot(eq[0], eq[2]) / tot;
	v.ok = kTRUE; return v;
}

void flowInt(TString expFile, TString confFile, TString outFile)
{
	GlobalParameters par(confFile);
	TFile * in = TFile::Open(expFile);
	const Int_t nPhi = par.N_PHI_BINS;
	TFile * out = new TFile(outFile, "RECREATE");
	Double_t R[kCent][2];
	for (Int_t c = 0; c < kCent; c++) eventPlaneResolution((TH1 *) in->Get(Form("hDeltaABcent10_%d", c)), R[c][0], R[c][1]);
	// classes 0..2 and 3 = 0-30 %: v_corr = sum_c n_c v_obs,c / R_c / sum_c n_c (signal-weighted average of the corrected values)
	for (Int_t m = 0; m < 2; m++) { // 0 Fourier, 1 quadrants
		const char * mn = m ? "quad" : "std";
		TH1D * hv1pt[4], * hv2pt[4], * hv1y[4]; TH1D * hv2int = new TH1D(Form("v2int_%s", mn), ";class;v_{2}", 4, 0, 4), * hv1int = new TH1D(Form("v1int_%s", mn), ";class;v_{1}", 4, 0, 4);
		for (Int_t c = 0; c < 4; c++) { hv1pt[c] = new TH1D(Form("v1pt_%s_c%d", mn, c), ";p_{t};v_{1}", 4, kPtE); hv2pt[c] = new TH1D(Form("v2pt_%s_c%d", mn, c), ";p_{t};v_{2}", 4, kPtE);
			hv1y[c] = new TH1D(Form("v1y_%s_c%d", mn, c), ";y_{cm};v_{1}", 5, kYE); }
		auto fill = [&](TH1D ** hs, Int_t h, Int_t bin, Double_t pt1, Double_t pt2, Double_t y1, Double_t y2) {
			Double_t sw = 0, sv = 0, se2 = 0;
			for (Int_t c = 0; c < kCent; c++) {
				THnF * same = (THnF *) in->Get(Form("sameFlow_c%d", c)), * mix = (THnF *) in->Get(Form("mixFlow_c%d", c));
				const PhiDist d = extract(same, mix, pt1, pt2, y1, y2, nPhi, par);
				if (!d.ok) continue;
				const Vn v = m ? quadrants(d) : fourier(d.n, d.e);
				if (!v.ok) continue;
				Double_t tot = 0; for (Double_t x : d.n) tot += x;
				const Double_t vc = v.v[h] / R[c][h], ec = v.e[h] / R[c][h];
				hs[c]->SetBinContent(bin, vc); hs[c]->SetBinError(bin, ec);
				sw += tot; sv += tot * vc; se2 += tot * tot * ec * ec;
			}
			if (sw > 0) { hs[3]->SetBinContent(bin, sv / sw); hs[3]->SetBinError(bin, TMath::Sqrt(se2) / sw); }
		};
		for (Int_t i = 0; i < 4; i++) { fill(hv1pt, 0, i + 1, kPtE[i], kPtE[i + 1], kYLo, kYHi); fill(hv2pt, 1, i + 1, kPtE[i], kPtE[i + 1], kYLo, kYHi); }
		for (Int_t i = 0; i < 5; i++) fill(hv1y, 0, i + 1, kPtE[0], kPtE[4], kYE[i], kYE[i + 1]);
		TH1D * tmp2[4], * tmp1[4]; for (Int_t c = 0; c < 4; c++) { tmp2[c] = new TH1D(Form("t2%s%d", mn, c), "", 1, 0, 1); tmp1[c] = new TH1D(Form("t1%s%d", mn, c), "", 1, 0, 1); }
		fill(tmp2, 1, 1, kPtE[0], kPtE[4], kYLo, kYHi); fill(tmp1, 0, 1, kPtE[0], kPtE[4], kYLo, kYHi);
		for (Int_t c = 0; c < 4; c++) { hv2int->SetBinContent(c + 1, tmp2[c]->GetBinContent(1)); hv2int->SetBinError(c + 1, tmp2[c]->GetBinError(1));
			hv1int->SetBinContent(c + 1, tmp1[c]->GetBinContent(1)); hv1int->SetBinError(c + 1, tmp1[c]->GetBinError(1)); }
		out->cd(); for (Int_t c = 0; c < 4; c++) { hv1pt[c]->Write(); hv2pt[c]->Write(); hv1y[c]->Write(); } hv2int->Write(); hv1int->Write();
		// contrast bins (kContrast): merged classes, pt and y ranges; classes merged with yield-weighted corrected values
		TH1D * hc[2]; for (Int_t h = 0; h < 2; h++) hc[h] = new TH1D(Form("v%dcon_%s", h + 1, mn), ";contrast bin;v", kNContrast, 0, kNContrast);
		for (Int_t b = 0; b < kNContrast; b++) for (Int_t h = 0; h < 2; h++) {
			const Contrast & k = kContrast[b]; Double_t sw = 0, sv = 0, se2 = 0;
			for (Int_t c : k.cls) {
				const PhiDist d = extract((THnF *) in->Get(Form("sameFlow_c%d", c)), (THnF *) in->Get(Form("mixFlow_c%d", c)), k.pt1, k.pt2, k.y1, k.y2, nPhi, par);
				if (!d.ok) continue; const Vn v = m ? quadrants(d) : fourier(d.n, d.e); if (!v.ok) continue;
				Double_t tot = 0; for (Double_t x : d.n) tot += x;
				sw += tot; sv += tot * v.v[h] / R[c][h]; se2 += TMath::Power(tot * v.e[h] / R[c][h], 2);
			}
			if (sw > 0) { hc[h]->SetBinContent(b + 1, sv / sw); hc[h]->SetBinError(b + 1, TMath::Sqrt(se2) / sw); }
		}
		hc[0]->Write(); hc[1]->Write();
	}
	TH1D * hR = new TH1D("hRes", ";class + 0.5 (n - 1);R_{n}", 2 * kCent, 0, kCent); for (Int_t c = 0; c < kCent; c++) { hR->SetBinContent(2 * c + 1, R[c][0]); hR->SetBinContent(2 * c + 2, R[c][1]); }
	hR->Write(); out->Close();
	printf("flowInt: %s done\n", outFile.Data());
}
