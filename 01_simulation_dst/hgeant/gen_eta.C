// Thermal eta -> gamma gamma in Pluto event format for HGeant, vertex of each event from the vertex file of the matching
// UrQMD/SMASH HGeant file (merged at the DST level).
//   root -l -b -q 'gen_eta.C("vertex.root","out.evt",nEta,T,sigmaY,yMid,yHeader,seed,nEvents)'      (values: ETA_GEN_* of datasets/<ds>.conf)
// yMid: y_cm of the eta distribution; yHeader: mid-rapidity written into the event header.
// d2N/(mt dmt dy) ~ mt exp(-mt cosh(y)/T), y_cm Gaussian (sigmaY); both photons tagged: source 600 + eta index, parent 17.
void gen_eta(const char * vtxFile, const char * outFile, Int_t nEta, Double_t T, Double_t sigY, Double_t yMid, Double_t yHeader,
             Int_t seed, Int_t nEv)
{
	const Double_t m = 0.547862;
	TFile * fv = TFile::Open(vtxFile);
	TNtuple * vt = (TNtuple *) fv->Get("vertex");
	Float_t vx, vy, vz; vt->SetBranchAddress("vX", &vx); vt->SetBranchAddress("vY", &vy); vt->SetBranchAddress("vZ", &vz);
	const Int_t n = nEv > 0 ? TMath::Min((Int_t) vt->GetEntries(), nEv) : (Int_t) vt->GetEntries();
	TRandom3 rnd(seed);
	FILE * o = fopen(outFile, "w");
	for (Int_t ev = 0; ev < n; ev++) {
		vt->GetEntry(ev);
		fprintf(o, " %d %d %f 0.000000 -14\n", ev + 1, 2 * nEta, yHeader);
		for (Int_t k = 0; k < nEta; k++) {
			const Double_t y = rnd.Gaus(0, sigY), tb = T / TMath::CosH(y);
			// x = mt - m from (m + x)^2 exp(-x/tb): mixture of Gamma(1), Gamma(2), Gamma(3)
			const Double_t w0 = m * m, w1 = 2 * m * tb, w2 = 2 * tb * tb, u = rnd.Uniform(w0 + w1 + w2);
			const Int_t sh = u < w0 ? 1 : (u < w0 + w1 ? 2 : 3);
			Double_t x = 0; for (Int_t i = 0; i < sh; i++) x -= tb * TMath::Log(rnd.Rndm());
			const Double_t mt = m + x, pt = TMath::Sqrt(mt * mt - m * m), phi = rnd.Uniform(TMath::TwoPi());
			TLorentzVector eta(pt * TMath::Cos(phi), pt * TMath::Sin(phi), mt * TMath::SinH(y + yMid), mt * TMath::CosH(y + yMid));
			const Double_t ct = rnd.Uniform(-1, 1), ph = rnd.Uniform(TMath::TwoPi()), st = TMath::Sqrt(1 - ct * ct);
			TLorentzVector g1(0.5 * m * st * TMath::Cos(ph), 0.5 * m * st * TMath::Sin(ph), 0.5 * m * ct, 0.5 * m), g2(-g1.Px(), -g1.Py(), -g1.Pz(), 0.5 * m);
			g1.Boost(eta.BoostVector()); g2.Boost(eta.BoostVector());
			for (TLorentzVector * g : { &g1, &g2 })
				fprintf(o, " %e %e %e %e %e %e %e %e 1 %d 17 0 1.000000e+00 %d\n", g->E(), g->Px(), g->Py(), g->Pz(), 0., vx, vy, vz, 600 + k, ev + 1);
		}
	}
	fclose(o);
	printf("gen_eta: %d events x %d eta -> %s\n", n, nEta, outFile);
}
