// Single-photon efficiency ratio experiment/simulation (thesis 4.6), sector-averaged and per sector: pi0 photons embedded into real events vs
// pi0 photons in the SMASH simulation, same cuts, same acceptance definition.
//   root -l -b -q 'effRatio.C+("hists_embedding.root","hists_sim.root","photonEffRatio.root")'
#include "TFile.h"
#include "TH2F.h"
#include "TH3.h"
#include "TH1D.h"
#include "TF1.h"
#include <cstdio>

void effRatio(TString embFile, TString simFile, TString outFile)
{
	TFile * fe = TFile::Open(embFile), * fs = TFile::Open(simFile);
	TFile * out = new TFile(outFile, "RECREATE");
	for (Int_t c = 0; c < 3; c++) {
		TH1D * eff[2];
		for (Int_t k = 0; k < 2; k++) {
			TFile * f = k ? fs : fe;
			TH1D * rec = ((TH2F *) f->Get("hRecPhot"))->ProjectionX(Form("rec%d_%d", k, c), c + 1, c + 1);
			TH1D * acc = ((TH2F *) f->Get("hAccPhot"))->ProjectionX(Form("acc%d_%d", k, c), c + 1, c + 1);
			rec->Rebin(5); acc->Rebin(5); // 50 MeV
			rec->Sumw2(); acc->Sumw2();
			out->cd();
			eff[k] = (TH1D *) rec->Clone(Form("hEff%s_cent%d", k ? "Sim" : "Exp", c));
			eff[k]->Divide(rec, acc, 1, 1, "B");
		}
		TH1D * ratio = (TH1D *) eff[0]->Clone(Form("hEffRatioRaw_cent%d", c));
		ratio->Divide(eff[1]);
		// energy-dependent ratio in 50 MeV bins between 100 and 800 MeV; outside: the nearest measured value / the mean above 600 MeV
		TH1D * r = (TH1D *) ratio->Clone(Form("hEffRatio_cent%d", c));
		TF1 f0("f0", "pol0", 600, 800);
		ratio->Fit(&f0, "QNR");
		const Int_t b1 = r->FindBin(125.), b2 = r->FindBin(775.);
		for (Int_t b = 1; b <= r->GetNbinsX(); b++) {
			if (b < b1) r->SetBinContent(b, ratio->GetBinContent(b1));
			if (b > b2) r->SetBinContent(b, f0.GetParameter(0));
		}
		printf("cent %d: eff exp/sim = %.3f at 125 MeV, %.3f at 325 MeV, %.3f above 600 MeV\n", c, ratio->GetBinContent(b1), ratio->GetBinContent(r->FindBin(325.)), f0.GetParameter(0));
		// per sector (hRecPhotSec): reconstructed in the sector / all accepted photons; the geometric sector fraction cancels in the ratio
		TH3 * hs[2] = { (TH3 *) fe->Get("hRecPhotSec"), (TH3 *) fs->Get("hRecPhotSec") };
		if (!hs[0] || !hs[1]) continue;
		printf("cent %d: per sector, eff exp/sim at 125 / 325 MeV / above 600 MeV:", c);
		for (Int_t k = 0; k < 6; k++) {
			TH1D * e[2];
			for (Int_t j = 0; j < 2; j++) { TFile * f = j ? fs : fe;
				e[j] = hs[j]->ProjectionX(Form("recS%d_%d_%d", j, c, k), c + 1, c + 1, k + 1, k + 1); e[j]->SetDirectory(0); e[j]->Rebin(5); e[j]->Sumw2();
				TH1D * acc = ((TH2F *) f->Get("hAccPhot"))->ProjectionX(Form("accS%d_%d_%d", j, c, k), c + 1, c + 1); acc->SetDirectory(0); acc->Rebin(5); e[j]->Divide(acc); delete acc; }
			if (e[0]->Integral() <= 0 || e[1]->Integral() <= 0) continue;
			out->cd();
			TH1D * rs = (TH1D *) e[0]->Clone(Form("hEffRatio_cent%d_sec%d", c, k)); rs->Divide(e[1]);
			TF1 g0("g0", "pol0", 600, 800); rs->Fit(&g0, "QNR");
			const Double_t lo = rs->GetBinContent(b1);
			for (Int_t b = 1; b <= rs->GetNbinsX(); b++) { if (b < b1) rs->SetBinContent(b, lo); if (b > b2) rs->SetBinContent(b, g0.GetParameter(0)); }
			printf("  s%d %.3f / %.3f / %.3f", k, rs->GetBinContent(b1), rs->GetBinContent(rs->FindBin(325.)), g0.GetParameter(0));
		}
		printf("\n");
	}
	out->Write();
	out->Close();
}
