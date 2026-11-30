#include <set>
#include <fstream>
// Photon trees -> diphoton histograms for yields and flow (same-event and mixed-event), thesis 4.5, 4.7, 4.8.
//   photons_to_histograms <tree1.root,tree2.root,...> <out.root> <parameters.conf>
// Output (c = centrality class 0..2):
//   same_c, mix_c [, true_c]          TH3F  (M_gg, pt, y_cm)        yields
//   sameFlow_c, mixFlow_c [, trueFlow_c] THnF (M_gg, dphi, pt, y_cm)   flow: all three methods are derived from it
//   sameEta_c, mixEta_c [, trueEtaEta_c]  THnF (M_gg up to 1 GeV, pt, y_cm, min photon energy)   eta -> gamma gamma
//   samePairE_c, mixPairE_c            TH3F  pair energies outside the pi0 region (diagnostic)
//   hTP_{same,mix}_{all,pass}            TH3F (M_gg, E_probe, centBin)   tag-and-probe efficiency of the beta cut
//   truePairE_c (simulation)           TH3F (pt, E_min, E_max) of true pi0 pairs: photon energies per pt bin, for the energy-dependent beta-cut correction
//   hEvents, hGenPi0, hDeltaABcent10_*  normalisation, acc x eff denominator, event-plane resolution
#include "../common/GlobalParameters.h"
#include "../common/Calib.h"
#include "../common/BetaCut.h"
#include "../common/Eff.h"
#include "../common/Mixer.h"
#include "../common/EcalDepth.h"
#include "../common/RpcVeto.h"
#include "../common/Binning.h"
#include "../common/Quality.h"
#include "../common/exp_setup_cells.h"
#include "TH2F.h"
#include "TH3F.h"
#include "THn.h"
#include "TProfile2D.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include <algorithm>

const Float_t kLooseBeta = 4; // loose beta window [sigma] of the probe photons

struct Photon {
	TLorentzVector v;
	Float_t weight, psi, e; // psi: event plane [deg], -1000 if none
	Float_t wEP = 1;        // 1 / (efficiency relative to its event-plane average), flow histograms only (EpEff)
	Bool_t tight;           // passes the beta cut (loose photons are kept for the tag-and-probe beta efficiency)
	Int_t sector, track, trackParent, idParent;
	Int_t size = 1;         // cells in the cluster
};

// Event-plane dependence of the photon efficiency in real events. The occupancy of the ECAL follows the flow of protons and
// fragments, so fewer photons are reconstructed on the event-plane side at small polar angles. Measured with embedded photons,
// which are isotropic around the event plane: a_n(theta) = <cos n(phi - Psi_EP)> of the reconstructed ones (embVT<n>_c<cent>).
struct EpEff {
	TH1D * a[kCent][2] = {};
	Double_t lo[kCent] = {}, hi[kCent] = {};
	// The event plane of the embedding sample is not flat (<cos Psi>, <cos 2Psi> of 2-3 %), which together with the sector
	// acceptance fakes a modulation: a_n = <cos n(phi-Psi)> - <cos n phi><cos n Psi> - <sin n phi><sin n Psi> (first order).
	EpEff(const TString & file) {
		TFile * f = file.Length() ? TFile::Open(file) : nullptr;
		if (!f || f->IsZombie()) return;
		for (Int_t c = 0; c < kCent; c++) {
			TProfile * psi = (TProfile *) f->Get(Form("psiFourier_c%d", c));
			TProfile * v[2], * pc[2], * ps[2];
			Bool_t ok = psi != nullptr;
			for (Int_t n = 0; n < 2; n++) {
				v[n] = (TProfile *) f->Get(Form("embVT%d_c%d", n + 1, c)); pc[n] = (TProfile *) f->Get(Form("embC%d_c%d", n + 1, c)); ps[n] = (TProfile *) f->Get(Form("embS%d_c%d", n + 1, c));
				if (!v[n] || !pc[n] || !ps[n]) ok = kFALSE;
			}
			if (!ok) continue;
			Int_t b1 = 0, b2 = 0; // polar-angle range with enough embedded photons
			for (Int_t b = 1; b <= v[0]->GetNbinsX(); b++) if (v[0]->GetBinEntries(b) > 2000) { if (!b1) b1 = b; b2 = b; }
			if (!b1) continue;
			lo[c] = v[0]->GetBinCenter(b1); hi[c] = v[0]->GetBinCenter(b2);
			for (Int_t n = 0; n < 2; n++) {
				a[c][n] = new TH1D(Form("epEffA%d_c%d", n + 1, c), "", v[n]->GetNbinsX(), v[n]->GetXaxis()->GetXmin(), v[n]->GetXaxis()->GetXmax());
				a[c][n]->SetDirectory(nullptr);
				for (Int_t b = b1; b <= b2; b++)
					a[c][n]->SetBinContent(b, v[n]->GetBinContent(b) - pc[n]->GetBinContent(b) * psi->GetBinContent(2 * n + 1) - ps[n]->GetBinContent(b) * psi->GetBinContent(2 * n + 2));
			}
		}
		f->Close();
		std::cout << "event-plane efficiency weights from " << file << (a[0][0] ? "" : " (not found)") << std::endl;
	}
	Double_t weight(Int_t c, Double_t thetaDeg, Double_t dphi) const {
		if (!a[c][0]) return 1;
		const Double_t t = TMath::Min(TMath::Max(thetaDeg, lo[c]), hi[c]);
		const Double_t r = 1 + 2 * a[c][0]->Interpolate(t) * TMath::Cos(dphi) + 2 * a[c][1]->Interpolate(t) * TMath::Cos(2 * dphi);
		return r > 0.5 ? 1 / r : 1;
	}
};

// pair energies outside the pi0 mass region (diagnostic of the mixed-event background)
const Int_t kNE = 14;
const Double_t kEEdges[kNE + 1] = { 0, 100, 120, 140, 160, 180, 200, 230, 260, 300, 350, 400, 500, 650, 2000 };
const Double_t kTopo[3] = { 0, 1, 2 };
const Double_t kOutLo = 60, kOutHi = 210;


const Double_t kEtaFlowEmin = 200; // [MeV] eta photon threshold
struct Hists {
	TH3F * yield[kCent], * yieldNoW[kCent]; // with / without the photon weights (embedding efficiency ratio)
	TH3F * pairE[kCent];                    // (E_max, E_min, same/different sector) of pairs outside the pi0 mass region
	THnF * flow[kCent];
	THnF * eta[kCent];  // (M_gg, pt, y_cm, min(E1, E2)) up to 1 GeV: eta -> gamma gamma with a variable photon-energy threshold
	THnF * etaFlow[kCent]; // (M_gg, phi - Psi_EP, pt, y_cm), both photons > kEtaFlowEmin
	TH2F * hOpAngleMass, * hPtMass[2], * hYPt;
	Hists(const char * tag) {
		for (Int_t c = 0; c < kCent; c++) {
			yield[c] = new TH3F(Form("%s_c%d", tag, c), ";M_{#gamma#gamma} [MeV/c^{2}];p_{t} [MeV/c];y_{cm}",
			                    kMassBins, kMassMin, kMassMax, kPtBins, kPtMin, kPtMax, kYBins, kYMin, kYMax);
			flow[c] = new THnF(Form("%sFlow_c%d", tag, c), ";M_{#gamma#gamma};#phi-#Psi_{EP} [deg];p_{t};y_{cm}",
			                   kFlowDim, kFlowBins, kFlowMin, kFlowMax);
			const Int_t nb[4] = { 250, 6, 5, 6 };
			const Double_t lo[4] = { 0, 0, 0.05, 100 }, hi[4] = { 1000, 1200, 1.05, 5000 };
			const Double_t eEdges[7] = { 100, 150, 200, 250, 300, 400, 5000 };
			eta[c] = new THnF(Form("%sEta_c%d", tag, c), ";M_{#gamma#gamma};p_{t};y_{cm};min E_{#gamma}", 4, nb, lo, hi);
			eta[c]->GetAxis(3)->Set(6, eEdges);
			const Int_t nf[4] = { 50, 12, 12, 8 }; const Double_t lf[4] = { 0, -180, 0, 0.05 }, hf[4] = { 1000, 180, 1200, 0.85 };
			etaFlow[c] = new THnF(Form("%sEtaFlow_c%d", tag, c), ";M_{#gamma#gamma};#phi-#Psi_{EP} [deg];p_{t};y_{cm}", 4, nf, lf, hf); etaFlow[c]->Sumw2();
			yieldNoW[c] = (TH3F *) yield[c]->Clone(Form("%sNoW_c%d", tag, c));
			pairE[c] = new TH3F(Form("%sPairE_c%d", tag, c), ";E_{max} [MeV];E_{min} [MeV];same sector", kNE, kEEdges, kNE, kEEdges, 2, kTopo); pairE[c]->Sumw2();
			yield[c]->Sumw2(); flow[c]->Sumw2(); eta[c]->Sumw2(); yieldNoW[c]->Sumw2();
		}
		hOpAngleMass = new TH2F(Form("%s_opAngleMass", tag), ";#Theta_{#gamma#gamma} [deg];M_{#gamma#gamma} [MeV/c^{2}]", 120, 0, 60, 150, 0, 600);
		hPtMass[0]   = new TH2F(Form("%s_ptMassSameSector", tag), ";p_{t} [MeV/c];M_{#gamma#gamma} [MeV/c^{2}]", 120, 0, 1200, 150, 0, 600);
		hPtMass[1]   = new TH2F(Form("%s_ptMassDiffSector", tag), ";p_{t} [MeV/c];M_{#gamma#gamma} [MeV/c^{2}]", 120, 0, 1200, 150, 0, 600);
		hYPt         = new TH2F(Form("%s_yPt", tag), ";y_{cm};p_{t} [MeV/c]", 100, 0, 1.2, 120, 0, 1200);
		hOpAngleMass->Sumw2(); hPtMass[0]->Sumw2(); hPtMass[1]->Sumw2(); hYPt->Sumw2();
	}
	// psi: event plane for this pair; angleCut applied to same and mixed pairs alike
	void fill(const Photon & a, const Photon & b, Int_t cent, Float_t psi, Float_t angleCut, Float_t midRapidity, Double_t wMix = 1) {
		const TLorentzVector p = a.v + b.v;
		const Double_t opAngle = a.v.Angle(b.v.Vect()) * TMath::RadToDeg(), m = p.M(), pt = p.Pt(), y = p.Rapidity() - midRapidity;
		const Double_t w0 = a.weight * b.weight, w = w0 * wMix; // wMix: mixed-pair weight of Mixer::mixNorm
		if (cent == 2) hOpAngleMass->Fill(opAngle, m, w);
		if (opAngle < angleCut) return;
		if (cent == 2) { hPtMass[a.sector == b.sector ? 0 : 1]->Fill(pt, m, w); if (TMath::Abs(m - 135) < 30) hYPt->Fill(y, pt, w); }
		if (m < kOutLo || m > kOutHi) pairE[cent]->Fill(TMath::Max(a.e, b.e), TMath::Min(a.e, b.e), a.sector == b.sector ? 1.5 : 0.5, w);
		yield[cent]->Fill(m, pt, y, w);
		yieldNoW[cent]->Fill(m, pt, y, wMix);
		Double_t xe[4] = { m, pt, y, TMath::Min(a.e, b.e) };
		eta[cent]->Fill(xe, w);
		if (psi < -999) return;
		Double_t x[kFlowDim] = { m, TVector2::Phi_mpi_pi((p.Phi() * TMath::RadToDeg() - psi) * TMath::DegToRad()) * TMath::RadToDeg(), pt, y };
		flow[cent]->Fill(x, w * a.wEP * b.wEP);
		if (TMath::Min(a.e, b.e) >= kEtaFlowEmin) { x[0] = m; etaFlow[cent]->Fill(x, w * a.wEP * b.wEP); }
	}
};

Bool_t isTruePair(const Photon & a, const Photon & b, Int_t id) {
	return a.track > 0 && b.track > 0 && a.track != b.track && a.trackParent > 0 && a.trackParent == b.trackParent && a.idParent == id;
}

// mean of two event-plane angles [deg] that are closer than 180 deg
Float_t meanPsi(Float_t a, Float_t b) {
	Float_t d = b - a;
	while (d > 180) d -= 360;
	while (d <= -180) d += 360;
	return a + 0.5 * d;
}

int main(int argc, char ** argv)
{
	if (argc < 4) { std::cerr << "usage: photons_to_histograms <in1,in2,...> <out.root> <parameters.conf> [emb]" << std::endl; return 1; }
	const Bool_t isEmb = argc > 4 && TString(argv[4]) == "emb"; // embedding: simulated photons in real events (data-like RPC timing)
	GlobalParameters par(argv[3]);
	PhotonTree tree(argv[1]);
	TH1 * hAccPhot = tree.sum("hAccPhot"); // filled for simulation and embedding only
	const Bool_t isSim = hAccPhot ? hAccPhot->GetEntries() > 0 : tree.isSim();
	// event cuts act on data and embedding only (pure simulation has no START pile-up); the track-angle veto on all samples
	if (((par.EVT_FLAGS_EXTRA || par.NSTART_MAX >= 0) && (!isSim || isEmb) && !tree.hasEvt()) || (par.TRACK_ANGLE_MIN > 0 && !tree.hasTrk())) {
		std::cerr << "EVT_FLAGS_EXTRA / NSTART_MAX / TRACK_ANGLE_MIN set, but the trees have no evtSel / nStart / trkAng" << std::endl; return 2; }
	const TString corr = par.PATH_TO_CORRECTION_DATA;
	Calib calib(corr, isSim);
	EcalDepth depth(corr, isSim);
	calib.simCellThreshold = par.CELL_THRESHOLD_SIM;
	BetaCut betaCut(corr + (isSim ? "/betaBeamMeanSigmaSim.root" : "/betaBeamMeanSigma.root"), isSim && par.BETA_SIM_FILL); // BETA_SIM_FILL: sim cells without a fit take the sector median
	BetaCut betaData(corr + "/betaBeamMeanSigma.root"); // simulation: photons dropped where the data have no beta window (cell, beam period)
	EffRatio effRatio(par.EFF_RATIO_FILE[0] ? TString(par.EFF_RATIO_FILE) : corr + "/photonEffRatio.root", par.EFF_PER_SECTOR);
	if (!isSim && !effRatio.loaded()) { std::cerr << "no photon-efficiency ratio for the data (EFF_RATIO_FILE)" << std::endl; return 3; }
	if (std::isnan(par.MIDRAPIDITY)) { std::cerr << "MIDRAPIDITY not set" << std::endl; return 4; }
	// RPC-ECAL time difference: charged if inside the window around the peak
	RpcVeto rpcVeto(isSim && !isEmb, par.RPC_TIME_CUT, corr + "/rpcVetoEmulation.root", 1);

	TFile * out = TFile::Open(argv[2], "RECREATE");
	if (!out || out->IsZombie()) { std::cerr << "cannot write " << argv[2] << std::endl; return 5; }
	// single photon candidates vs the event plane used for mixing: input of the flow weights of the next pass
	TProfile2D * hPV[kCent][2];
	for (Int_t c = 0; c < kCent; c++) for (Int_t n = 0; n < 2; n++)
		hPV[c][n] = new TProfile2D(Form("photonV%d_c%d", n + 1, c), ";y_{lab};p_{t} [MeV/c];<cos n(#phi-#Psi_{EP})>", 25, 0, 2.5, 20, 0, 1000);
	Hists same("same"), mix("mix");
	Hists * truth = isSim ? new Hists("true") : nullptr, * trueEta = isSim ? new Hists("trueEta") : nullptr;
	// simulation: same-event and mixed pairs by origin (truth), integrated over pt and y: sameCls_c, mixCls_c (M, class)
	//   0 same primary pi0/eta (true pair)   1 same photon (split cluster, conversion)   2 a cluster that is not a photon
	//   3 photons of two different primary pi0/eta   4 one photon from a primary pi0/eta   5 none (secondary pi0 and other sources)
	TH2F * hCls[2][kCent] = {};
	if (isSim) for (Int_t c = 0; c < kCent; c++) for (Int_t k = 0; k < 2; k++) { hCls[k][c] = new TH2F(Form("%sCls_c%d", k ? "mix" : "same", c), ";M_{#gamma#gamma} [MeV/c^{2}];origin", kMassBins, kMassMin, kMassMax, 6, 0, 6); hCls[k][c]->Sumw2(); }
	auto fillCls = [&](Int_t k, const Photon & a, const Photon & b, Int_t cent, Double_t wMix) {
		if (a.v.Angle(b.v.Vect()) * TMath::RadToDeg() < par.ANGLE_CUT) return;
		Int_t cl = 5; const Int_t nPrim = (a.trackParent > 0) + (b.trackParent > 0);
		if (!k && a.track > 0 && a.track == b.track) cl = 1;
		else if (!k && a.trackParent > 0 && a.trackParent == b.trackParent) cl = 0;
		else if (a.track <= 0 || b.track <= 0) cl = 2;
		else if (nPrim == 2) cl = 3; else if (nPrim == 1) cl = 4;
		hCls[k][cent]->Fill((a.v + b.v).M(), cl + 0.5, a.weight * b.weight * wMix);
	};
	TH1D * hEvents = new TH1D("hEvents", ";centBin;events", 4, 0, 4);
	TH1D * hEventsRead = new TH1D("hEventsRead", ";centBin;events before the event cuts", 4, 0, 4);
	TH1D * hEventsPass = new TH1D("hEventsPass", ";centBin;events after the event cuts (incl. empty ECAL)", 4, 0, 4);
	TH2F * hPhotonE = new TH2F("hPhotonE", ";E_{#gamma} [MeV];centBin", 200, 0, 2000, kCent, 0, kCent);
	TH2F * hPhotonCell = new TH2F("hPhotonCell", ";163*sector+cell;centBin", 978, 0, 978, kCent, 0, kCent);
	TH2F * hNSigmaBeta = new TH2F("hNSigmaBeta", ";E_{#gamma} [MeV];|#beta-#mu|/#sigma", 100, 0, 1000, 100, 0, 10);

	// single-photon efficiency numerator (thesis 4.6): pi0 photons passing all cuts (loose beta) with |E - E_true| < 3 sigma_E, sigma_E/E = 5.9%/sqrt(E[GeV])
	TH2F * hRecPhot = isSim ? new TH2F("hRecPhot", ";E_{true} [MeV];centBin", 100, 0, 1000, 4, 0, 4) : nullptr;
	TH3F * hRecPhotSec = isSim ? new TH3F("hRecPhotSec", ";E_{true} [MeV];centBin;sector", 100, 0, 1000, 4, 0, 4, 6, 0, 6) : nullptr; // per-sector efficiency ratio
	// embedded photons are isotropic around the event plane of the real event: <cos n(phi-Psi)> of the reconstructed ones
	// is the event-plane dependence of the photon efficiency (occupancy follows the proton flow)
	TProfile2D * hEmbV[kCent][2] = {};
	if (isSim) for (Int_t c = 0; c < kCent; c++) for (Int_t n = 0; n < 2; n++)
		hEmbV[c][n] = new TProfile2D(Form("embV%d_c%d", n + 1, c), ";#theta [deg];E_{true} [MeV];<cos n(#phi-#Psi_{EP})>", 7, 10, 45, 5, 0, 1000);
	TProfile * hEmbVT[kCent][2] = {}, * hEmbC[kCent][2] = {}, * hEmbS[kCent][2] = {}, * hPsiF[kCent];
	for (Int_t c = 0; c < kCent; c++) { // flatness of the event plane: <cos Psi>, <sin Psi>, <cos 2Psi>, <sin 2Psi> of all events
		hPsiF[c] = new TProfile(Form("psiFourier_c%d", c), ";cos #Psi, sin #Psi, cos 2#Psi, sin 2#Psi;mean", 4, 0, 4);
		if (isSim) for (Int_t n = 0; n < 2; n++) {
			hEmbVT[c][n] = new TProfile(Form("embVT%d_c%d", n + 1, c), ";#theta [deg];<cos n(#phi-#Psi_{EP})>", 14, 10, 45);
			hEmbC[c][n] = new TProfile(Form("embC%d_c%d", n + 1, c), ";#theta [deg];<cos n#phi>", 14, 10, 45);
			hEmbS[c][n] = new TProfile(Form("embS%d_c%d", n + 1, c), ";#theta [deg];<sin n#phi>", 14, 10, 45);
		}
	}
	EpEff epEff(isSim ? "" : par.EP_EFF_FILE);
	out->cd(); // EpEff opens a file: histograms booked below must belong to the output file
	std::vector<Int_t> seen;

	Mixer<Photon> mixer(30);
	// cells without a data beta window (no data photons): masked in every sample, so that simulation and embedding have the data
	// acceptance (cellMask.txt in the corr dir: sector*163+cell per line; calibcheck)
	std::set<Int_t> cellMask; { std::ifstream fm((corr + "/cellMask.txt").Data()); Int_t x; while (fm >> x) cellMask.insert(x); if (!cellMask.empty()) std::cout << "masked cells: " << cellMask.size() << std::endl; }
	// run/sector/cell quality list (QUALITY_FILE, calibration input)
	Quality quality(par.QUALITY_FILE, par.QUALITY_CELLS, par.QUALITY_SIMBLOCK, par.QUALITY_DAY);
	if (!quality.on) { std::cerr << "no quality list (QUALITY_FILE)" << std::endl; return 6; }
	quality.setStream(argv[1]);
	TH1D * hEmpty = new TH1D("hEmptyEvents", ";centBin;events without ECAL cluster (not counted, quality list only)", kCent, 0, kCent);
	std::vector<Row> rows; PID ev;
	std::vector<Photon> photons, loose;
	// tag-and-probe efficiency of the beta cut with pi0 photons: tag passes the cut, probe only the loose window
	const Double_t tpE[10] = { 0, 150, 200, 250, 300, 400, 500, 650, 800, 5000 };
	TH3F * hTP[2][2]; // [same/mix][all/pass]: (M_gg, E_probe, centBin)
	for (Int_t i = 0; i < 2; i++) for (Int_t j = 0; j < 2; j++) {
		hTP[i][j] = new TH3F(Form("hTP_%s_%s", i ? "mix" : "same", j ? "pass" : "all"), ";M_{#gamma#gamma};E_{probe};centBin", 100, 0, 400, 9, 0, 9, kCent, 0, kCent);
		hTP[i][j]->GetYaxis()->Set(9, tpE); hTP[i][j]->Sumw2();
	}
	TH3F * hTruePairE[kCent] = {};
	if (isSim) { static Double_t ptEdges[kPtBins + 1]; for (Int_t i = 0; i <= kPtBins; i++) ptEdges[i] = kPtMin + i * (kPtMax - kPtMin) / kPtBins;
		for (Int_t c = 0; c < kCent; c++) hTruePairE[c] = new TH3F(Form("truePairE_c%d", c), ";p_{t} [MeV/c];E_{min};E_{max}", kPtBins, ptEdges, 9, tpE, 9, tpE); }
	Mixer<Photon> mixerTP(5);
	auto fillTP = [&](const Photon & tag, const Photon & probe, Int_t cent, Int_t mixed, Double_t w = 1) {
		if (!tag.tight || tag.v.Angle(probe.v.Vect()) * TMath::RadToDeg() < par.ANGLE_CUT) return;
		const Double_t m = (tag.v + probe.v).M();
		hTP[mixed][0]->Fill(m, probe.e, cent, w);
		if (probe.tight) hTP[mixed][1]->Fill(m, probe.e, cent, w);
	};
	while (tree.nextEvent(rows, ev)) {
		const Int_t cent = (Int_t) ev.centBin;
		if (cent < 0 || cent >= kCent) continue;
		hEventsRead->Fill(cent);
		const Bool_t realTime = !isSim || (isEmb && ev.beamTime > 0); // embedding trees with the time of the real event
		if (!isSim || isEmb) { // optional event cuts (data, embedding), before the event count
			if (par.EVT_FLAGS_EXTRA && (tree.evtSel & par.EVT_FLAGS_EXTRA) != par.EVT_FLAGS_EXTRA) continue;
			if (par.NSTART_MAX >= 0 && tree.nStart > par.NSTART_MAX) continue;
		}
		if (!quality.event(!realTime, cent, ev.beamTime)) continue;
		hEventsPass->Fill(cent);
		if (rows.empty()) { hEmpty->Fill(cent); continue; } // no ECAL cluster at all: readout missing (data); same cut in simulation
		hEvents->Fill(cent);
		if (ev.RPlanePhi > -999) for (Int_t k = 0; k < 4; k++) {
			const Double_t x = (k / 2 + 1) * ev.RPlanePhi * TMath::DegToRad();
			hPsiF[cent]->Fill(k + 0.5, k % 2 ? TMath::Sin(x) : TMath::Cos(x));
		}
		photons.clear(); loose.clear();
		seen.clear();
		for (auto & r : rows) {
			const PID & p = r.pid;
			const Int_t sec = (Int_t) p.sector, cell = (Int_t) p.cell;
			if (!isGoodCell(sec, cell) || !par.sectorOn(sec) || cellMask.count(sec * 163 + cell)) continue;
			if (quality.photonOff(sec, cell)) continue;
			const Int_t size = calib.size(r);
			const Float_t e = calib.energy(r);
			if (size < 1 || size >= par.CLUSTER_SIZE_CUT) continue;
			if (isSim && !betaData.hasWindow(sec * 163 + cell, e, realTime ? ev.beamTime : quality.simTime())) continue;
			if (rpcVeto.vetoed(p.qualityDTime, e, cent)) continue;   // RPC hit in time (simulation: data-like matching)
			if (p.emc_mq <= par.RPC_XY_CUT) continue;                   // track pointing to the cluster
			if (r.trkAng < par.TRACK_ANGLE_MIN) continue;               // close to a used track (direction at the vertex)
			if (e <= par.ENERGY_CUT || e >= 2000) continue;
			const Float_t ns = betaCut.nSigma(sec * 163 + cell, e, p.beta, p.beamTime);
			hNSigmaBeta->Fill(e, ns);
			if (ns >= TMath::Max(par.BETA_CUT, kLooseBeta)) continue;
			Photon g;
			g.e = e; g.tight = ns < par.BETA_CUT; g.size = size;
			TVector3 d = depth.point(sec, p.xpos, p.ypos, p.zpos, e); // shower depth (EcalDepth.h, if enabled)
			d.SetMag(e);
			g.v.SetVectM(d, 0);
			g.weight = isSim ? 1. : 1. / effRatio.ratio(cent, e, par.EFF_PER_SECTOR ? sec : -1);
			g.psi = p.RPlanePhi; g.sector = sec;
			if (!isSim && g.psi > -999) g.wEP = epEff.weight(cent, g.v.Theta() * TMath::RadToDeg(), g.v.Phi() - g.psi * TMath::DegToRad());
			g.track = (Int_t) p.track; g.trackParent = (Int_t) p.trackParent; g.idParent = (Int_t) p.idParent;
			loose.push_back(g);
			// efficiency numerator with the loose beta window: embedded photons have simulated timing, so the beta-cut
			// efficiency is measured separately with tag and probe (yields.C); this ratio describes occupancy effects
			if (isSim && g.track > 0 && g.idParent == 7 && g.trackParent > 0 && p.mom_kine > 0 &&
			    TMath::Abs(e - p.mom_kine) < par.EMB_ESIGMA * 1.866 * TMath::Sqrt(p.mom_kine) && std::find(seen.begin(), seen.end(), g.track) == seen.end()) {
				seen.push_back(g.track);
				hRecPhot->Fill(p.mom_kine, cent); hRecPhotSec->Fill(p.mom_kine, cent, sec);
				if (p.RPlanePhi > -999) for (Int_t n = 0; n < 2; n++) {
					const Double_t cn = TMath::Cos((n + 1) * (g.v.Phi() - p.RPlanePhi * TMath::DegToRad()));
					hEmbV[cent][n]->Fill(g.v.Theta() * TMath::RadToDeg(), p.mom_kine, cn); hEmbVT[cent][n]->Fill(g.v.Theta() * TMath::RadToDeg(), cn);
					hEmbC[cent][n]->Fill(g.v.Theta() * TMath::RadToDeg(), TMath::Cos((n + 1) * g.v.Phi())); hEmbS[cent][n]->Fill(g.v.Theta() * TMath::RadToDeg(), TMath::Sin((n + 1) * g.v.Phi()));
				}
			}
			if (!g.tight) continue;
			photons.push_back(g);
			hPhotonE->Fill(e, cent); hPhotonCell->Fill(sec * 163 + cell, cent);
		}
		for (size_t i = 0; i < loose.size(); i++) for (size_t j = 0; j < loose.size(); j++) if (i != j) fillTP(loose[i], loose[j], cent, 0);
		if (!loose.empty()) mixerTP.mixNorm(cent + 10 * ((Int_t) ev.targetBin + 1) + 1000 * TMath::Min((Int_t) loose.size(), 40) + 10000000LL * quality.mixKey(), loose,
		                                   [&](const Photon & a, const Photon & b, Double_t w) { fillTP(a, b, cent, 1, w); fillTP(b, a, cent, 1, w); });
		if (photons.empty()) continue;
		const Float_t psi = photons[0].psi;
		if (psi > -999) for (auto & g : photons) {
			const Double_t d = g.v.Phi() - psi * TMath::DegToRad();
			hPV[cent][0]->Fill(g.v.Rapidity(), g.v.Pt(), TMath::Cos(d)); hPV[cent][1]->Fill(g.v.Rapidity(), g.v.Pt(), TMath::Cos(2 * d));
		}
		for (size_t i = 0; i + 1 < photons.size(); i++) for (size_t j = i + 1; j < photons.size(); j++) {
			same.fill(photons[i], photons[j], cent, psi, par.ANGLE_CUT, par.MIDRAPIDITY);
			if (isSim) fillCls(0, photons[i], photons[j], cent, 1);
			if (isSim && isTruePair(photons[i], photons[j], 7)) truth->fill(photons[i], photons[j], cent, psi, par.ANGLE_CUT, par.MIDRAPIDITY);
			if (isSim && isTruePair(photons[i], photons[j], 17)) trueEta->fill(photons[i], photons[j], cent, psi, par.ANGLE_CUT, par.MIDRAPIDITY);
			const Photon & a = photons[i], & b = photons[j];
			if (isSim && isTruePair(a, b, 7) && a.v.Angle(b.v.Vect()) * TMath::RadToDeg() >= par.ANGLE_CUT) hTruePairE[cent]->Fill((a.v + b.v).Pt(), TMath::Min(a.e, b.e), TMath::Max(a.e, b.e));
		}
		// mixing classes: centrality, target segment, photon multiplicity, event-plane angle (30 deg; 12 = no event plane)
		const Int_t epBin = psi < -999 ? 12 : TMath::Min((Int_t) ((psi + 180.) / 30.), 11);
		const Long64_t key = cent + 10 * ((Int_t) ev.targetBin + 1) + 1000 * TMath::Min((Int_t) photons.size(), 30) + 100000 * epBin
		                   + 10000000LL * quality.mixKey(); // 0 without a quality list
		mixer.mixNorm(key, photons, [&](const Photon & a, const Photon & b, Double_t w) {
			mix.fill(a, b, cent, a.psi < -999 ? -1000 : meanPsi(a.psi, b.psi), par.ANGLE_CUT, par.MIDRAPIDITY, w);
			if (isSim) fillCls(1, a, b, cent, w);
		}, kTRUE);
	}
	out->cd();
	if (hAccPhot && isSim) { // filled in the tree step for every event: keep the fraction of the events that pass the event cuts (one embedded decay per event;
	                         // events without ECAL cluster hold no reconstructable photon and stay in)
		hAccPhot->SetDirectory(out);
		for (Int_t c = 0; c < kCent; c++) { const Double_t all = hEventsRead->GetBinContent(c + 1), f = all > 0 ? hEventsPass->GetBinContent(c + 1) / all : 0.;
			for (Int_t b = 0; b <= hAccPhot->GetNbinsX() + 1; b++) { const Int_t g = hAccPhot->GetBin(b, c + 1); hAccPhot->SetBinContent(g, hAccPhot->GetBinContent(g) * f); hAccPhot->SetBinError(g, hAccPhot->GetBinError(g) * f); } }
	}
	for (const char * name : { "hGenPi0", "hGenEta", "hGenV1_cent0", "hGenV1_cent1", "hGenV1_cent2", "hGenV2_cent0", "hGenV2_cent1", "hGenV2_cent2",
	                           "hDeltaABcent10_0", "hDeltaABcent10_1", "hDeltaABcent10_2" }) {
		TH1 * h = tree.sum(name);
		if (h) { h->SetDirectory(out); }
	}
	out->cd(); // THn is not attached to a directory
	for (Hists * h : { &same, &mix, truth, trueEta }) if (h) for (Int_t c = 0; c < kCent; c++) { out->WriteTObject(h->flow[c]); out->WriteTObject(h->eta[c]); out->WriteTObject(h->etaFlow[c]); }
	out->Write();
	out->Close();
	return 0;
}
