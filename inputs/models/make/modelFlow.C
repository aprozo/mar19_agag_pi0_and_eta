// Generator-level flow vs true reaction plane, layout of inputs/models/agag_1580_*.root (transport-model histograms of 08_plots).
//   root -l -b -q 'load.C("<build dir>")' 'modelFlow.C+("<file | .list>","<out.root>",<yShift>,<first>,<n>,"<b edges>")'     (UNIGEN: UniGen classes)
// Input: UniGen trees or GiBUU OSCAR2013 text (*.oscar, b from the "end ... impact" line, RP along x).
// yShift subtracted from y (0 for cm-frame files); b edges "0,3.8,5.4,6.6,7.6" -> classes 0-3, class 4 = 0-30 %.
// first/n: event range over the whole input (n < 0: all).
#include <TFile.h>
#include <TTree.h>
#include <TH1.h>
#include <TH2.h>
#include <TProfile2D.h>
#include <TProfile.h>
#include <TVector2.h>
#include <TObjArray.h>
#include <TObjString.h>
#include <TString.h>
#include <TMath.h>
#include <fstream>
#include <vector>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include "unigen/UEvent.h"
#include "unigen/UParticle.h"
#include "unigen/URun.h"

struct Spec { const char * name; Int_t pdg, ny, npt; Double_t y0, y1, pt0, pt1; };
static const Spec kSpec[] = {
	{ "p", 2212, 19, 30, -0.95, 0.95, 0., 2.1 }, { "n", 2112, 19, 30, -0.95, 0.95, 0., 2.1 },
	{ "pi0", 111, 9, 8, -0.90, 0.90, 0.1, 1.7 }, { "pim", -211, 15, 15, -0.75, 0.75, 0., 1.5 },
	{ "pip", 211, 15, 15, -0.75, 0.75, 0., 1.5 }, { "k0", 311, 7, 6, -0.74, 0.74, 0., 0.9 },
	{ "k0s", 310, 7, 6, -0.74, 0.74, 0., 0.9 }, { "kp", 321, 7, 10, -0.74, 0.74, 0., 1.0 },
	{ "km", -321, 5, 4, -0.74, 0.74, 0., 1.0 } };
const Int_t kNS = 9, kNC = 5;
struct Part { Int_t pdg; Double_t px, py, pz, e; };

static TH1F * hB, * hPhi[kNC];
static TH1I * hCC;
static TH2F * hPS[kNS][kNC];
static TProfile2D * hV[kNS][kNC][4], * hVB[kNS][kNC][4];
static TProfile * hVI[kNC][2]; // pi0 v1, v2 in 0.1 < pt < 0.9 GeV/c, 0.15 < y_cm < 0.65
static TProfile * hVP[kNC][2]; // pi0 v1, v2 vs pt (0.1-0.9 GeV/c, 4 bins), 0.15 < y_cm < 0.65
static std::vector<Double_t> be;
static Double_t ySh;

void fillEvent(Double_t b, Double_t phiRP, const std::vector<Part> & ps)
{
	phiRP = TVector2::Phi_0_2pi(phiRP);
	hB->Fill(b);
	Int_t icc = -1; for (Int_t c = 0; c < (Int_t) be.size(); c++) if (b > be[c]) icc = c;
	hCC->Fill(icc);
	if (icc < 0 || icc > 3) return;
	hPhi[icc]->Fill(phiRP * TMath::RadToDeg());
	for (const Part & q : ps) for (Int_t s = 0; s < kNS; s++) {
		if (q.pdg != kSpec[s].pdg) continue;
		const Double_t pt = TMath::Sqrt(q.px * q.px + q.py * q.py); if (pt <= 0) continue;
		const Double_t ycm = 0.5 * TMath::Log((q.e + q.pz) / (q.e - q.pz)) - ySh;
		const Double_t phi = TVector2::Phi_0_2pi(TMath::ATan2(q.py, q.px)), ux = q.px / pt, uy = q.py / pt;
		const Double_t v[4] = { ux, ux * ux - uy * uy, ux * ux * ux - 3 * ux * uy * uy, TMath::Power(ux, 4) + TMath::Power(uy, 4) - 6 * ux * ux * uy * uy };
		for (Int_t cc : { icc, (icc <= 2 ? 4 : -1) }) {
			if (cc < 0) continue;
			hPS[s][cc]->Fill(ycm, pt);
			for (Int_t k = 0; k < 4; k++) { hV[s][cc][k]->Fill(ycm, pt, v[k]); hVB[s][cc][k]->Fill(ycm, pt, TMath::Cos((k + 1) * (phi - phiRP))); }
			if (s == 2 && pt > 0.1 && pt < 0.9 && ycm > 0.15 && ycm < 0.65) for (Int_t k = 0; k < 2; k++) { hVI[cc][k]->Fill(0.5, v[k]); hVP[cc][k]->Fill(pt, v[k]); }
		}
	}
}

void modelFlow(TString in, TString out, Double_t yShift, Long64_t first = 0, Long64_t n = -1, TString bEdges = "0,3.8,5.4,6.6,7.6")
{
	ySh = yShift; be.clear();
	{ TObjArray * a = bEdges.Tokenize(","); for (auto * o : *a) be.push_back(((TObjString *) o)->String().Atof()); delete a; }
	std::vector<TString> files;
	if (in.EndsWith(".list")) { std::ifstream f(in.Data()); std::string l; while (std::getline(f, l)) if (!l.empty()) files.push_back(l.c_str()); }
	else files.push_back(in);

	TFile * fo = TFile::Open(out, "recreate");
	hB = new TH1F("hImpactPar", "impact parameter b distribution", 150, 0., 15.);
	hCC = new TH1I("hCentrClass", "centrality class distribution", kNC, 0, kNC);
	for (Int_t c = 0; c < kNC; c++) hPhi[c] = new TH1F(Form("hPhiRP_icc%d", c), "PhiRP", 180, 0., 360.);
	const char * tit[4] = { "<px/pt>", "<(px/pt)^2 - (py/pt)^2>", "<(px/pt)^3 - 3*(px/pt)*(py/pt)^2>", "<(px/pt)^4 + (py/pt)^4 - 6*(px/pt)^2*(py/pt)^2>" };
	for (Int_t s = 0; s < kNS; s++) for (Int_t c = 0; c < kNC; c++) {
		const Spec & p = kSpec[s];
		hPS[s][c] = new TH2F(Form("hPhaseSpaceDist_ip%d_icc%d", s, c), "phase space distribution", p.ny, p.y0, p.y1, p.npt, p.pt0, p.pt1);
		for (Int_t k = 0; k < 4; k++) {
			hV[s][c][k] = new TProfile2D(Form("hV%d_ip%d_icc%d", k + 1, s, c), tit[k], p.ny, p.y0, p.y1, p.npt, p.pt0, p.pt1);
			hVB[s][c][k] = new TProfile2D(Form("hV%d_BK_ip%d_icc%d", k + 1, s, c), Form("<cos[%d*(phi-phiRP)]>", k + 1), p.ny, p.y0, p.y1, p.npt, p.pt0, p.pt1);
		}
	}

	for (Int_t c = 0; c < kNC; c++) for (Int_t k = 0; k < 2; k++) { hVI[c][k] = new TProfile(Form("hV%d_INT_ip2_icc%d", k + 1, c), "0.1 < pt < 0.9, 0.15 < y_cm < 0.65", 1, 0, 1);
		hVP[c][k] = new TProfile(Form("hV%d_PT_ip2_icc%d", k + 1, c), "0.15 < y_cm < 0.65", 4, 0.1, 0.9); }
	Long64_t seen = 0, done = 0;
	std::vector<Part> ps; ps.reserve(1000);
	auto more = [&]() { return n < 0 || done < n; };
	for (auto & fn : files) {
		if (!more()) break;
		if (fn.EndsWith(".oscar")) {
			FILE * f = fopen(fn.Data(), "r"); if (!f) { printf("cannot open %s\n", fn.Data()); continue; }
			char line[1024]; Bool_t inEv = kFALSE; Int_t nexp = 0; Long64_t nev = 0, nbad = 0;
			while (fgets(line, sizeof(line), f) && more()) {
				if (line[0] == '#') {
					if (strstr(line, " out ")) { if (inEv) nbad++; ps.clear(); inEv = kTRUE; const char * o = strstr(line, " out "); nexp = atoi(o + 5); }
					else if (strstr(line, " end ") && inEv) {
						inEv = kFALSE; const char * im = strstr(line, "impact"); const Double_t b = im ? atof(im + 6) : -1;
						if ((Int_t) ps.size() != nexp) { nbad++; continue; }
						if (seen++ < first) continue;
						fillEvent(b, 0., ps); done++; nev++;
					}
					continue;
				}
				if (!inEv) continue;
				char * c = line; Part q; Double_t d[9];
				for (Int_t k = 0; k < 9; k++) d[k] = strtod(c, &c);
				q.e = d[5]; q.px = d[6]; q.py = d[7]; q.pz = d[8]; q.pdg = (Int_t) strtol(c, &c, 10);
				ps.push_back(q);
			}
			fclose(f);
			printf("%s: %lld events, %lld incomplete\n", fn.Data(), nev, nbad);
			continue;
		}
		TFile * fi = TFile::Open(fn); if (!fi || fi->IsZombie()) { printf("cannot open %s\n", fn.Data()); continue; }
		TTree * t = (TTree *) fi->Get("events"); if (!t) { printf("no tree in %s\n", fn.Data()); fi->Close(); continue; }
		UEvent * ev = new UEvent; t->SetBranchAddress("event", &ev);
		const Long64_t ne = t->GetEntries();
		if (seen + ne <= first) { seen += ne; delete ev; fi->Close(); continue; }
		for (Long64_t i = TMath::Max(0LL, first - seen); i < ne && more(); i++) {
			ev->Clear(); t->GetEntry(i); done++;
			if (done % 200000 == 0) printf("events %lld\n", done);
			ps.clear();
			for (Int_t j = 0; j < ev->GetNpa(); j++) { UParticle * q = ev->GetParticle(j); ps.push_back({ q->GetPdg(), q->Px(), q->Py(), q->Pz(), q->E() }); }
			fillEvent(ev->GetB(), ev->GetPhi(), ps);
		}
		seen += ne;
		delete ev; fi->Close();
	}
	printf("processed %lld events\n", done);

	fo->cd(); hB->Write(); hCC->Write(); for (Int_t c = 0; c < kNC; c++) hPhi[c]->Write();
	for (Int_t s = 0; s < kNS; s++) {
		fo->mkdir(kSpec[s].name);
		for (Int_t c = 0; c < kNC; c++) {
			TDirectory * d = fo->mkdir(Form("%s/centrclass_%d", kSpec[s].name, c)); d->cd();
			hPS[s][c]->Write(); for (Int_t k = 0; k < 4; k++) hV[s][c][k]->Write(); for (Int_t k = 0; k < 4; k++) hVB[s][c][k]->Write();
			if (s == 2) for (Int_t k = 0; k < 2; k++) { hVI[c][k]->Write(); hVP[c][k]->Write(); }
		}
	}
	fo->Close();
}
