#include <array>

#include "hades.h"
#include "htool.h"
#include "hphysicsconstants.h"
#include "hrootsource.h"
#include "hiterator.h"
#include "hloop.h"
#include "hgeantkine.h"
#include "TH1.h"
#include "TH2.h"
#include "TCanvas.h"
#include "hemcclustersim.h"
#include "TLorentzVector.h"
#include "hcategorymanager.h"
#include "TMacro.h"
#include "hparticledef.h"
#include "hparticlestructs.h"
#include "hparticlecand.h"
#include "hparticlecandsim.h"
#include "hcategorymanager.h"
#include "hparticletracksorter.h"
#include "hparticleevtinfo.h"

#include "hstart2cal.h"
#include "hstart2hit.h"

#include "hmdcdef.h"
#include "hmdctrackddef.h"
#include "hmdctrackgdef.h"
#include "hstartdef.h"
#include "richdef.h"
#include "rpcdef.h"
#include "showerdef.h"
#include "hrpccluster.h"
#include "tofdef.h"
#include "walldef.h"
#include "hemccluster.h"
#include "hemccal.h"
#include "hemccalibrater.h"
#include "emcdef.h"

#include "TLorentzVector.h"
#include "TROOT.h"
#include "TVector3.h"
#include "TSystem.h"
#include "TString.h"
#include "TTree.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TCanvas.h"
#include "TH1F.h"
#include "TLorentzVector.h"
#include "TMath.h"
#include "TFile.h"
#include "TStopwatch.h"
#include "TCutG.h"
#include "TF1.h"
#include "TH3F.h"
#include "TProfile2D.h"
#include "TLegend.h"
#include "TLegendEntry.h"

#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
//
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TStyle.h"
#include "TLatex.h"
#include "TColor.h"
#include "TH2F.h"
#include "TH3F.h"
#include "TLine.h"
#include "hparticlebooker.h"
#include "htime.h"
#include "hparticleanglecor.h"

#include "hparticleevtchara.h"
// embedding: real Forward Wall hits -> event plane with the data charge calibration (init() selects simulation by GeantKine;
// the flag is private: set through the dictionary)
void evtCharaDataMode(HParticleEvtChara & e)
{
	const Long_t off = HParticleEvtChara::Class()->GetDataMemberOffset("isSimulation");
	if (off > 0) *(Bool_t *) ((Char_t *) &e + off) = kFALSE; else cout << "HParticleEvtChara: isSimulation not found" << endl;
}

#include "exp_setup_cells.h"
#include "eventclassifier.h"
#include "EcalCellPar.h"
#include "../common/GlobalParameters.h"

EcalCellPar ecalCellPars[6][163];

TH1D* h_energy_correction_exp;
Int_t setupEnergyCorrectionExp(TString pathEnegryCorrectionExp="")
{
	TFile *fileEnergyCorrectionExp= new TFile(pathEnegryCorrectionExp);
	if (fileEnergyCorrectionExp)
	{
		h_energy_correction_exp = (TH1D*) fileEnergyCorrectionExp->Get("AllCorrFactors1D");;
		if (!h_energy_correction_exp)
		{
			std::cout << "No histogram with exp energy correction found in file. Exitting..." << std::endl;
			return 1;
		}
	}
	else
	{
		std::cout << "No file with with exp energy correction found. Exitting..." << std::endl;
		return 2;
	}
	return 0;
}



const Int_t kMaxCells = 32;
struct ClusterCells { // per-cell raw info: E = sum_i [a0 + exp(a1 + a2*tot_i)] * c(lead cell)
	Int_t nc = 0;
	Float_t tot[kMaxCells], cell[kMaxCells];
	Float_t edst = 0; // cluster energy as stored in DST
};

void recalibrate(HEmcCluster * cls, HCategory * emcCalCat, ClusterCells & cc)
{
	cc.nc = 0;
	cc.edst = cls->getEnergy();
	Float_t energySum = 0.;
	Int_t sector      = cls->getSector();
	Int_t clusterSize = cls->getNCells();
	for (int i = 0; i < clusterSize; i++) {
		UChar_t c1 = cls->getCell(i);
		Int_t cell = getSystemMap(c1);
		HLocation loc;
		loc.set(2, 0, 0); // set location of cluster
		loc[0] = sector;
		loc[1] = c1;
		HEmcCal * cal = (HEmcCal *) emcCalCat->getObject(loc);
		if (!cal) continue;
		Float_t TOT   = cal->getWidth();
		if (cc.nc < kMaxCells) { cc.tot[cc.nc] = TOT; cc.cell[cc.nc] = cell; cc.nc++; }
		Params newParams = ecalCellPars[sector][cell].newParams;
		Float_t newEnergy = newParams.adc0 + exp(newParams.adc1 + newParams.adc2 * TOT); // recalibration of a single module energy within cluster
		energySum += newEnergy;
	}
	energySum*=h_energy_correction_exp->GetBinContent(sector*163+getSystemMap(cls->getCell())+1);

	cls->setEnergy(energySum);
}


typedef struct {
	Float_t newEvent, multTofRpc, multEmc, multPhoton, centBin,
	        targetBin, beamTime, RPlanePhi, impPar, emc_mq, qualityDTime, betaCand,
	        sector, cell, size, beta, energy, time, xpos, ypos, zpos, track, trackParent, mom_kine, idParent;
} PID;
struct Candidate {
	Candidate(const Int_t & _emc_index, const Float_t & _emc_mq, const Float_t & _beta)
		: emc_index(_emc_index), emc_mq(_emc_mq), beta(_beta){
	};
	Int_t emc_index;
	Float_t emc_mq, beta;
};
const Float_t impact_bins[] = { 0., 3.8, 5.4, 6.6, 7.6 }; // latest version from WIKI

Int_t getCentBin(const Double_t & b)
{
	Int_t impBin = 5; // Hades binning

	if (b >= impact_bins[0] && b < impact_bins[1]) impBin = 1;
	if (b >= impact_bins[1] && b < impact_bins[2]) impBin = 2;
	if (b >= impact_bins[2] && b < impact_bins[3]) impBin = 3;
	if (b >= impact_bins[3] && b < impact_bins[4]) impBin = 4;
	return impBin;
}


// exclude days
Bool_t isGoodBeamTime(const Float_t & beamtime){
	if(beamtime >=68.1 && beamtime <68.2) return kFALSE;
	if(beamtime >=69.1 && beamtime <69.6) return kFALSE;
	if(beamtime >=70.3 && beamtime <70.4) return kFALSE;
	if(beamtime >=70.6 && beamtime <72.6) return kFALSE;
	if(beamtime >=73.5 && beamtime <73.6) return kFALSE;
	if(beamtime >=80.1 && beamtime <80.5) return kFALSE;
	if(beamtime >=82.5 && beamtime <85.6) return kFALSE;
	if(beamtime >=85.8 && beamtime <86.4) return kFALSE;
	return kTRUE;
}


// mode: 0 simulation / embedding, 1 experiment, 2 experiment, leptons only (calibration samples: other fields, beam
// energies and days; no sector / pile-up selection, no photon tree)
Int_t exp_sim_to_photons(TString infileList, TString outputFile, Int_t mode=1, Int_t nEventsToAnalyze=-1)
{
	const Bool_t isExperiment = mode != 0, leptonsOnly = mode == 2;

	GlobalParameters par("../parameters.conf");
	if (std::isnan(par.MIDRAPIDITY)) return 6;
	HLoop  loop(kTRUE);// create HADES (needed if one wants to use gHades)
	gHades->setBeamTimeID(HADES::kMar19);
	Bool_t ret = kFALSE;
	if (infileList.Contains(",")) {
		ret = loop.addMultFiles(infileList); // file1,file2,file3
	} else {
		ret = loop.addFiles(infileList); // myroot*.root
	}
	if (ret == 0) {
		cout << "READBACK: ERROR : cannot find inputfiles : " << infileList.Data() << endl;
		return 1;
	}

	if (!loop.setInput("-*,+HGeantKine,+HEmcCal,+HEmcCluster,+HParticleEvtInfo, +HParticleCand, +HWallHit, +HStart2Hit")) {
		cout << "READBACK: ERROR : cannot read input !" << endl;
		exit(1);
	}
	loop.printCategories();
	loop.printChain();

	HCategory * candCat       = (HCategory *) HCategoryManager::getCategory(catParticleCand);
	HCategory * emcClusterCat = (HCategory *) HCategoryManager::getCategory(catEmcCluster);
	HCategory * geantKineCat  = (HCategory *) HCategoryManager::getCategory(catGeantKine);
	HCategory * emcCalCat     = (HCategory *) HCategoryManager::getCategory(catEmcCal);
	HCategory * start2HitCat  = (HCategory *) HCategoryManager::getCategory(catStart2Hit);
	HGeantHeader * fSubHeader = NULL;
	HPartialEvent * fSimul    = NULL;

	Bool_t isSimulation = !isExperiment;
	// PLUTO pi0 Dalitz decays (gamma e+ e-, one per event; generator info 507, parent 7 / 7051) embedded into real events:
	// Geant info as in simulation, event selection as in experiment. Gives the single-photon efficiency in real events.
	const Bool_t isEmbedding = infileList.Contains("embedding");
	// gen6: sectors switched off per file (exp only; sim file names do not match the list)
	if (!geantKineCat && isExperiment && !leptonsOnly) loop.readSectorFileList(par.PATH_TO_SECTOR_LIST, kFALSE, kFALSE);
	// embedding: the list key is the HLD name (be + yydddhhmmss, 13 characters) of the embedded event file
	std::map<TString, std::array<Int_t, 6>> embSectors;
	if (isEmbedding) {
		std::ifstream fl(par.PATH_TO_SECTOR_LIST); std::string line;
		while (std::getline(fl, line)) { if (line.empty() || line[0] == '#') continue; std::istringstream is(line); std::string k; std::array<Int_t, 6> a;
			if (is >> k >> a[0] >> a[1] >> a[2] >> a[3] >> a[4] >> a[5]) embSectors[k.c_str()] = a; }
		if (embSectors.empty()) { cout << "no sector list " << par.PATH_TO_SECTOR_LIST << endl; return 5; }
	}
	std::array<Int_t, 6> embSec = { 0, 0, 0, 0, 0, 0 };
	if (geantKineCat) { isSimulation = kTRUE;  Info("init()", "GeantKine found - is Simulation"); } else {
		isSimulation = kFALSE;
		Info("init()", "GeantKine not found - is not Simulation");
	}

	if(!isSimulation) {
		if(readParams(Form("%s/mar19EmcCalParNewEnergy.txt",par.PATH_TO_CORRECTION_DATA),ecalCellPars)>0) return 3;
		if(setupEnergyCorrectionExp(Form("%s/CorrFactorsPi0Peak.root",par.PATH_TO_CORRECTION_DATA))>0) return 4;
	}

	TFile * out = new TFile(outputFile, "RECREATE");
	out->cd();


	PID pid;
	TTree nt("nt", "pid");

	nt.Branch("pid", &pid, "newEvent:multTofRpc:multEmc:multPhoton:centBin:targetBin:beamTime:RPlanePhi:impPar:emc_mq:qualityDTime:betaCand:"
	          "sector:cell:size:beta:energy:time:xpos:ypos:zpos:track:trackParent:mom_kine:idParent");

	ClusterCells cc;
	Float_t psiGen = -1000;
	nt.Branch("nc", &cc.nc, "nc/I");
	nt.Branch("ctot", cc.tot, "ctot[nc]/F");
	nt.Branch("ccell", cc.cell, "ccell[nc]/F");
	nt.Branch("edst", &cc.edst, "edst/F");
	nt.Branch("psiGen", &psiGen, "psiGen/F"); // generator reaction plane (sim), deg
	Float_t ppar[3] = { 0, 0, 0 };            // momentum of the primary pi0/eta the photon comes from (sim; 0 if none) [MeV/c]
	nt.Branch("ppar", ppar, "ppar[3]/F");
	// event: HParticleEvtInfo selector word (Particle::eEventSelect bits, e.g. kNoSTART, kNoFlashMDC) and getNStartCluster()
	// (= number of ADDITIONAL START clusters); not used for the selection here
	UInt_t evtSel = 0; Int_t nStart = -1;
	nt.Branch("evtSel", &evtSel, "evtSel/i");
	nt.Branch("nStart", &nStart, "nStart/I");
	// photon: smallest angle [deg] between the cluster (seen from the vertex) and a used track (kIsUsed after the track sorter,
	// direction at the vertex); 180 if none, -1 in rows of events without photons
	Float_t trkAng = -1;
	nt.Branch("trkAng", &trkAng, "trkAng/F");

	// leptons for the ToT -> energy calibration (thesis 3.4.1-3.4.2)
	// separate file <out>_lep.root; also holds what the time-walk calibration needs (thesis 3.4.5):
	// t_ECAL = t_RPC + dDist + a0 + a1/sqrt(E - a2); expected t_ECAL ~ tof * emcDist / pathMeta (+ per-cell const)
	// (no HRpcCluster in gen6 DST: META time and path from the candidate; rawTime = leading edge)
	struct { Float_t sector, cell, size, tot, mom, beta, charge, sys, richQa, richR, emc_mq, mm_qa,
		         energy, maxenergy, theta, phi, beamTime, centBin, emc_path, dtime,
		         time, rawTime, startTime, tof, pathMeta, emcDist, cell2, tot2, rawTime2,
		         momTrue, idTrue; } lep; // simulation: Geant momentum and particle id of the track that made the cluster
	TString lepFile = outputFile;
	lepFile.ReplaceAll(".root", "_lep.root");
	TFile * outLep = new TFile(lepFile, "RECREATE");
	TTree ntLep("lep", "leptons in ECAL");
	ntLep.Branch("lep", &lep, "sector:cell:size:tot:mom:beta:charge:sys:richQa:richR:emc_mq:mm_qa:"
	             "energy:maxenergy:theta:phi:beamTime:centBin:emc_path:dtime:"
	             "time:rawTime:startTime:tof:pathMeta:emcDist:cell2:tot2:rawTime2:momTrue:idTrue");
	out->cd();
	// ToT of all cells: thresholds
	TH2F * hTotCell = new TH2F("hTotCell", ";200*sector+cell;ToT", 1200, 0, 1200, 350, 100, 1500);
	// generated primary pi0 (sim): acc x eff denominator with the same centrality as reco
	// single-photon efficiency denominator (thesis 4.6): photons from pi0 pointing to the ECAL setup, vs true energy
	TH2F * hAccPhot = new TH2F("hAccPhot", ";E_{true} [MeV];centBin", 100, 0, 1000, 4, 0, 4);
	TH2D * hAcceptance = NULL;
	if (isSimulation) {
		TFile * fAcc = TFile::Open(Form("%s/acceptancePhiThetaMar19.root", par.PATH_TO_CORRECTION_DATA));
		if (fAcc) hAcceptance = (TH2D *) fAcc->Get("acceptancePhiThetaMar19");
		if (!hAcceptance) { cout << "no acceptancePhiThetaMar19" << endl; return 5; }
		out->cd();
	}
	// binning: edges of the analysis bins (common/Binning.h) are multiples of these
	TH3F * hGenPi0 = new TH3F("hGenPi0", ";p_{t} [MeV/c];y_{cm};centBin", 240, 0, 1200, 220, -1.1, 1.1, 4, 0, 4);
	TH3F * hGenEta = new TH3F("hGenEta", ";p_{t} [MeV/c];y_{cm};centBin", 240, 0, 1200, 220, -1.1, 1.1, 4, 0, 4); // primary eta
	TProfile2D * hGenV1[4], * hGenV2[4];
	for (Int_t k = 0; k < 4; k++) {
		hGenV1[k] = new TProfile2D(Form("hGenV1_cent%d", k), ";p_{t};y_{cm}", 16, 100, 900, 16, 0.1, 0.9);
		hGenV2[k] = new TProfile2D(Form("hGenV2_cent%d", k), ";p_{t};y_{cm}", 16, 100, 900, 16, 0.1, 0.9);
	}

	enum Counters_cent { cent0_10, cent10_20, cent20_30, cent30_40, all_cents, cNumCounters_cent };
	TH1D * Counter_cent = new TH1D("Counter_cent", "Counter_cent", cNumCounters_cent, 0, cNumCounters_cent);

	Counter_cent->GetXaxis()->SetBinLabel(5, "all_cent");
	Counter_cent->GetXaxis()->SetBinLabel(1, "cent0_10");
	Counter_cent->GetXaxis()->SetBinLabel(2, "cent10_20");
	Counter_cent->GetXaxis()->SetBinLabel(3, "cent20_30");
	Counter_cent->GetXaxis()->SetBinLabel(4, "cent30_40");

	TH1D * Counter_cent_cut = new TH1D("Counter_cent_cut", "Counter_cent_cut", cNumCounters_cent, 0, cNumCounters_cent);
	Counter_cent_cut->GetXaxis()->SetBinLabel(5, "all_cent");
	Counter_cent_cut->GetXaxis()->SetBinLabel(1, "cent0_10");
	Counter_cent_cut->GetXaxis()->SetBinLabel(2, "cent10_20");
	Counter_cent_cut->GetXaxis()->SetBinLabel(3, "cent20_30");
	Counter_cent_cut->GetXaxis()->SetBinLabel(4, "cent30_40");


	TH2D * Counter_cent_beamtime = new TH2D("Counter_cent_beamtime", "Counter_cent_beamtime", 200, 68,88, cNumCounters_cent, 0, cNumCounters_cent);
	Counter_cent_beamtime->GetYaxis()->SetBinLabel(5, "all_cent");
	Counter_cent_beamtime->GetYaxis()->SetBinLabel(1, "cent0_10");
	Counter_cent_beamtime->GetYaxis()->SetBinLabel(2, "cent10_20");
	Counter_cent_beamtime->GetYaxis()->SetBinLabel(3, "cent20_30");
	Counter_cent_beamtime->GetYaxis()->SetBinLabel(4, "cent30_40");



	TH1D * hDeltaTimeEcalRpc = new TH1D("hDeltaTimeEcalRpc", "", 200, -4, 4);
	TH2D * hDeltaTimeEcalRpcCells = new TH2D("hDeltaTimeEcalRpcCells", "",1200,0,1200, 200, -4, 4);

	TH1D * hEcalMatchQuality = new TH1D("hEcalMatchQuality", "", 200, 0, 10);
	TH2D * hEcalMatchQualityCells = new TH2D("hEcalMatchQualityCells", "", 1200,0,1200,200, 0, 10);

	TH1D * hBetaEcal = new TH1D("hBetaEcal", "", 200, 0.8, 1.5);
	TH2D * hBetaEcalCells = new TH2D("hBetaEcalCells", "",1200,0,1200, 200, 0.8, 1.5);

	TH1D * hEnergyEcal = new TH1D("hEnergyEcal", "", 300, 0, 1500);
	TH2D * hEnergyEcalCells = new TH2D("hEnergyEcalCells", "",1200,0,1200, 300, 0, 1500);

	TH1D * hSizeEcal = new TH1D("hSizeEcal", "", 10, 0, 10);
	TH2D * hSizeEcalCells = new TH2D("hSizeEcalCells", "",1200,0,1200, 10, 0, 10);

	TH2D * hSizeEnergyEcal = new TH2D("hSizeEnergyEcal", "",300, 0, 1500, 10, 0, 10);


	TH1F *hEventPlaneCharaAll = new TH1F("hEventPlaneCharaAll", ";#Psi_{RP}[#circ];Counts", 200, -200, 200);
	TH1F *hEventPlaneInfo = new TH1F("hEventPlaneInfo", ";#Psi_{RP}[#circ];Counts", 200, -200, 200 );

	const Int_t nCentralityClasses=4;
	TH1F *hDeltaABcent10[nCentralityClasses];
	TH1F *hDeltaABcent5[nCentralityClasses*2];
	TH1F *hEventPlaneChara[nCentralityClasses];

	for (Int_t k = 0; k < nCentralityClasses; k++)
	{
		hDeltaABcent10[k] = new TH1F(Form("hDeltaABcent10_%d", k), ";#Delta#Psi=#Psi_{A}-#Psi_{B},[#circ];Counts", 180, 0, 180);
		hEventPlaneChara[k] = new TH1F(Form("hEventPlaneChara%d", k), ";#Psi_{RP}[#circ];Counts", 200, -200, 200);

	}
	for (Int_t k = 0; k < nCentralityClasses*2; k++)
	{   hDeltaABcent5[k] = new TH1F(Form("hDeltaABcent5_%d", k), ";#Delta#Psi=#Psi_{A}-#Psi_{B},[#circ];Counts", 180, 0, 180);}


	// --------------------------CONFIGURATION---------------------------------------------------
	// At begin of the program (outside the event loop)
	HParticleTrackSorter sorter;
	sorter.setIgnoreInnerMDC(); // do not reject Double_t inner MDC hits
	sorter.init();            // get catgegory pointers etc...
	// =======================================================================

	Int_t nEntriesInFile = loop.getEntries();
	Int_t nEvents = (nEventsToAnalyze>nEntriesInFile ? nEntriesInFile : nEventsToAnalyze);
	if(nEventsToAnalyze<0) nEvents=nEntriesInFile;

	printf("nEventsToAnalyze = %i\n",nEventsToAnalyze);
	printf("nEntriesInFile = %i\n",nEntriesInFile);
	printf("nEvents = %i\n",nEvents);
	printf(isExperiment ? "Experiment\n" : "Simulation\n");

	HParticleEvtChara evtChara;
	if (!evtChara.setParameterFile(par.CENTRALITY_FILE))
	{
		cout << "HParticleEvtChara: file not found!!! " << endl;
	}
	if (!evtChara.init()) {
		cout << "HParticleEvtChara not init!!! " << endl;
	}
	if (isEmbedding) evtCharaDataMode(evtChara);
	evtChara.printCentralityClass(HParticleEvtChara::kTOFRPC, HParticleEvtChara::k10);

	TString tempFileName, currentFileName;
	Int_t dayOfYear, hour, min, second;



	for (Int_t i = 0; i < nEvents; i++) {
		Int_t nbytes = loop.nextEvent(i); // get next event. categories will be cleared before
		pid.newEvent = 1;
		if (nbytes <= 0) { cout << nbytes << endl; break; } // last event reached
		if (loop.isNewFile(tempFileName)) {
			TString type;
			Int_t year;
			Int_t eb;
			currentFileName = tempFileName;
			HTime::splitFileName(HTime::stripFileName(tempFileName), type, year, dayOfYear, hour, min, second, eb);
			if (isEmbedding) { // be1907600004301.hld_embedding_dst_mar19.root: time and sectors of the real event file
				const TString key = TString(gSystem->BaseName(tempFileName)).operator()(0, 13);
				Int_t yy = 0; sscanf(key.Data() + 2, "%2d%3d%2d%2d%2d", &yy, &dayOfYear, &hour, &min, &second);
				auto it = embSectors.find(key); embSec = { 0, 0, 0, 0, 0, 0 }; if (it != embSectors.end()) embSec = it->second;
				else cout << "embedding: " << key << " not in the sector list, file skipped" << endl;
			}
		}
		Float_t valueMinute = dayOfYear + hour / 24. + min / 24. / 60.;
		Float_t beamTime = valueMinute + second / 24. / 60. / 60.;
		pid.beamTime = beamTime;
		if (isSimulation && !isEmbedding) pid.beamTime = 0;

		HTool::printProgress(i, nEvents, 1, "Analyze pairs :");
		Float_t VertexZ = gHades->getCurrentEvent()->getHeader()->getVertexReco().getZ();
		if (VertexZ < -70) continue;

		HParticleEvtInfo * evtInfo = HCategoryManager::getObject(evtInfo, catParticleEvtInfo, 0);
		if (leptonsOnly) {
			if (!evtInfo->isGoodEvent(Particle::kGoodTRIGGER | Particle::kGoodVertexClust | Particle::kGoodVertexCand | Particle::kGoodSTART)) continue;
		} else if (!isSimulation || isEmbedding) { // gen6 event selection (thesis Fig. 4.2)
			Int_t sectors[6];
			loop.getSectors(sectors);
			if (isEmbedding) for (Int_t s = 0; s < 6; s++) sectors[s] = embSec[s];
			Bool_t allSectors = kTRUE;
			for (Int_t s = 0; s < 6; s++) if (!sectors[s]) allSectors = kFALSE;
			if (!allSectors) continue;
			const UInt_t evtSel = Particle::kGoodTRIGGER | Particle::kGoodVertexClust | Particle::kGoodVertexCand |
			                      Particle::kGoodSTART | Particle::kNoPileUpSTART | Particle::kNoVETO |
			                      Particle::kGoodSTARTVETO | Particle::kGoodSTARTMETA;
			if (!evtInfo->isGoodEvent(evtSel)) continue;
		}
		evtSel = evtInfo->getEventSelector();
		nStart = evtInfo->getNStartCluster();
		Int_t mult_tofrpc = evtInfo->getSumTofMultCut() + evtInfo->getSumRpcMultHitCut();
		Int_t cent_bin    = evtChara.getCentralityClass(HParticleEvtChara::kTOFRPC, HParticleEvtChara::k10);
		Int_t cent_bin5    = evtChara.getCentralityClass(HParticleEvtChara::kTOFRPC, HParticleEvtChara::k5);
		Int_t target_bin  = getTargetBin();
		if (leptonsOnly) cent_bin = TMath::Min(TMath::Max(cent_bin, 1), 4); // centrality is irrelevant (and not defined for other beams)
		if (cent_bin == 0) continue; // exclude underflow bin


		// Extracting event plane
		Float_t eventPlaneInfo = evtInfo->getRPlanePhi();
		hEventPlaneInfo->Fill(eventPlaneInfo);

		pid.impPar    = 0;
		psiGen        = -1000;

		if (isSimulation) {
			fSimul     = ( (HRecEvent *) gHades->getCurrentEvent())->getPartialEvent(catSimul);
			fSubHeader = (HGeantHeader *) (fSimul->getSubHeader());
			if (fSubHeader) {
				psiGen     = fSubHeader->getEventPlane();
				pid.impPar = fSubHeader->getImpactParameter();
				//cent_bin      = getCentBin(pid.impPar);
			}
		}

		// HParticleEvtChara returns -1 (rad) if no event plane
		const Float_t epRaw = evtChara.getEventPlane(HParticleEvtChara::kDefault);
		const Float_t epRawA = evtChara.getEventPlane(HParticleEvtChara::kDefault, 1);
		const Float_t epRawB = evtChara.getEventPlane(HParticleEvtChara::kDefault, 2);
		const Bool_t epValid = epRaw >= 0 && epRawA >= 0 && epRawB >= 0;
		Float_t eventPlaneChara = epRaw * TMath::RadToDeg();
		if (eventPlaneChara > 180.) eventPlaneChara -= 360.;
		if (!epValid) eventPlaneChara = -1000;
		pid.RPlanePhi = eventPlaneChara;
		if (isSimulation && !isEmbedding && psiGen > -999) { // sim: true reaction plane (resolution = 1); embedding: event plane of the real event
			pid.RPlanePhi = psiGen > 180. ? psiGen - 360. : psiGen;
		}
		if (cent_bin > 4) continue;
		cent_bin = cent_bin - 1; // starting from 0, not 1

		if (epValid) {
			Float_t deltaPhiAB = TMath::Abs(epRawA - epRawB) * TMath::RadToDeg();
			if (deltaPhiAB > 180.) deltaPhiAB = 360. - deltaPhiAB; // (0,180)
			hDeltaABcent10[cent_bin]->Fill(deltaPhiAB);
			if (cent_bin5 >= 1 && cent_bin5 <= nCentralityClasses * 2) hDeltaABcent5[cent_bin5 - 1]->Fill(deltaPhiAB);
		}

		hEventPlaneCharaAll->Fill(eventPlaneChara);
		hEventPlaneChara[cent_bin]->Fill(eventPlaneChara);

		if(isGoodBeamTime(pid.beamTime))
		{
			Counter_cent_cut->Fill(cent_bin);
			Counter_cent_cut->Fill(4);
		}

		Counter_cent->Fill(cent_bin);
		Counter_cent->Fill(4);

		Counter_cent_beamtime->Fill(pid.beamTime,cent_bin);
		Counter_cent_beamtime->Fill(pid.beamTime,4);

		std::map<Int_t, TLorentzVector> injEta; // injected thermal eta -> gamma gamma (primary photons, generator info 600 + index): eta 4-momentum [MeV]
		if (isSimulation) {
			for (Int_t k = 0; k < geantKineCat->getEntries(); k++) {
				HGeantKine * kine = (HGeantKine *) geantKineCat->getObject(k);
				if (!isEmbedding && kine->getID() == 1 && kine->isPrimary() && kine->getGeneratorInfo() >= 600) {
					Float_t gx, gy, gz; kine->getMomentum(gx, gy, gz);
					injEta[kine->getGeneratorInfo()] += TLorentzVector(gx, gy, gz, TMath::Sqrt(gx * gx + gy * gy + gz * gz));
					continue;
				}

				// photon from a primary pi0 (transport model), or embedded primary photon (PLUTO pi0 -> gamma e+ e-)
				if (kine->getID() == 1) {
					HGeantKine * mother = kine->getParentTrack() > 0 ? (HGeantKine *) geantKineCat->getObject(kine->getParentTrack() - 1) : NULL;
					const Bool_t fromPi0 = isEmbedding ? (kine->isPrimary() && kine->getGeneratorInfo() >= 500)
					                                   : (mother && mother->getID() == 7 && mother->getParentTrack() == 0);
					Float_t th, ph;
					kine->getPhiThetaDeg(th, ph);
					if (fromPi0 && th > 16.5 && th < 50. && hAcceptance->GetBinContent(hAcceptance->FindBin(ph, th)) > 0)
						hAccPhot->Fill(kine->getTotalMomentum(), cent_bin);
				}
				if ((kine->getID() != 7 && kine->getID() != 17) || kine->getParentTrack() != 0) continue;
				Float_t px, py, pz;
				kine->getMomentum(px, py, pz);
				const Double_t m = kine->getID() == 7 ? 134.977 : 547.862, e = TMath::Sqrt(px * px + py * py + pz * pz + m * m);
				const Double_t pt = TMath::Sqrt(px * px + py * py), y = 0.5 * TMath::Log((e + pz) / (e - pz)) - par.MIDRAPIDITY;
				if (kine->getID() == 17) { hGenEta->Fill(pt, y, cent_bin); continue; }
				hGenPi0->Fill(pt, y, cent_bin);
				const Double_t dphi = TMath::ATan2(py, px) - psiGen * TMath::DegToRad();
				hGenV1[cent_bin]->Fill(pt, y, TMath::Cos(dphi));
				hGenV2[cent_bin]->Fill(pt, y, TMath::Cos(2 * dphi));
			}
			for (auto & e : injEta) hGenEta->Fill(e.second.Pt(), e.second.Rapidity() - par.MIDRAPIDITY, cent_bin);
		} else {
			for (Int_t k = 0; k < emcCalCat->getEntries(); k++) {
				HEmcCal * cal = (HEmcCal *) emcCalCat->getObject(k);
				if (cal) hTotCell->Fill(cal->getSector() * 200 + getSystemMap(cal->getCell()), cal->getWidth());
			}
		}

		Int_t emc_ModMult[6][163] = { 0 };
		vector < Candidate > candidates;
		vector < TVector3 > usedTracks; // directions of the used tracks

		sorter.cleanUp();
		sorter.resetFlags(kTRUE, kTRUE, kTRUE, kTRUE); // reset all flags for flags (0-28) ,reject,used,lepton
		sorter.fill(HParticleTrackSorter::selectLeptons); // fill only good leptons
		sorter.selectBest(Particle::kIsBestRKSorter, Particle::kIsLeptonSorter);
		sorter.fill(HParticleTrackSorter::selectHadrons); // fill only good hadrons (already marked good leptons will be skipped)
		sorter.selectBest(Particle::kIsBestRKSorter, Particle::kIsHadronSorter);

		for (Int_t j = 0; j < candCat->getEntries(); j++) { // loop over Particlecand to see if there is a match
			HParticleCand * cand = HCategoryManager::getObject(cand, candCat, j);
			if (!cand->isFlagBit(kIsUsed)) continue;
			{ TVector3 u; u.SetMagThetaPhi(1., cand->getTheta() * TMath::DegToRad(), cand->getPhi() * TMath::DegToRad()); usedTracks.push_back(u); }
			Int_t emc_index = cand->getEmcInd();
			Float_t beta    = cand->getBeta();
			if (emc_index >= 0) {
				HEmcCluster * cls    = (HEmcCluster *) emcClusterCat->getObject(emc_index);
				Int_t sector         = cls->getSector();
				Int_t cell           = getSystemMap(cls->getCell());
				Float_t qualityDTime = cls->getQualDTime();
				Float_t emc_mq       = cand->getMetaMatchQualityEmc();
				Int_t cell1200 = sector*200+cell;

				hDeltaTimeEcalRpc->Fill(qualityDTime);
				hDeltaTimeEcalRpcCells->Fill(cell1200,qualityDTime);

				hEcalMatchQuality->Fill(emc_mq);
				hEcalMatchQualityCells->Fill(cell1200,emc_mq);


				if (cand->isFlagBit(Particle::kIsLepton) && emc_mq < 2.5 && cls->getNCells() <= 2 &&
				    cand->getRichMatchingQuality() >= 0 && cand->getRichMatchingQuality() < 1.5 && cand->getRingRadius() >= 17) {
					HLocation loc;
					loc.set(2, sector, (Int_t) cls->getCell(0));
					HEmcCal * cal = (HEmcCal *) emcCalCat->getObject(loc);
					if (cal) {
						lep.sector = sector; lep.cell = getSystemMap(cls->getCell(0)); lep.size = cls->getNCells();
						lep.tot = cal->getWidth(); lep.mom = cand->getMomentum(); lep.beta = beta;
						lep.charge = cand->getCharge(); lep.sys = cand->getSystemUsed();
						lep.richQa = cand->getRichMatchingQuality(); lep.richR = cand->getRingRadius();
						lep.emc_mq = emc_mq; lep.mm_qa = cand->getMetaMatchQuality();
						lep.energy = cls->getEnergy(); lep.maxenergy = cls->getMaxEnergy();
						lep.theta = cand->getTheta(); lep.phi = cand->getPhi(); lep.beamTime = beamTime;
						lep.centBin = cent_bin; lep.emc_path = cand->getEmcCellPath(); lep.dtime = qualityDTime;
						HStart2Hit * start = start2HitCat && start2HitCat->getEntries() > 0 ? (HStart2Hit *) start2HitCat->getObject(0) : NULL;
						lep.startTime = start ? start->getTime() : -1000;
						lep.time = cls->getTime(); lep.rawTime = cal->getLead();
						lep.tof = cand->getTof(); lep.pathMeta = cand->getDistanceToMetaHit();
						lep.emcDist = TMath::Sqrt(cls->getXLab() * cls->getXLab() + cls->getYLab() * cls->getYLab() + (cls->getZLab() - VertexZ) * (cls->getZLab() - VertexZ));
						lep.momTrue = 0; lep.idTrue = 0;
						HEmcClusterSim * cs = isSimulation ? dynamic_cast < HEmcClusterSim * > (cls) : NULL;
						if (cs && cs->getTrack() > 0) {
							HGeantKine * k = (HGeantKine *) geantKineCat->getObject(cs->getTrack() - 1);
							if (k) { lep.momTrue = k->getTotalMomentum(); lep.idTrue = k->getID(); }
						}
						lep.cell2 = -1; lep.tot2 = -1; lep.rawTime2 = -1000;
						if (cls->getNCells() == 2) {
							loc.set(2, sector, (Int_t) cls->getCell(1));
							HEmcCal * cal2 = (HEmcCal *) emcCalCat->getObject(loc);
							if (cal2) { lep.cell2 = getSystemMap(cls->getCell(1)); lep.tot2 = cal2->getWidth(); lep.rawTime2 = cal2->getLead(); }
						}
						ntLep.Fill();
					}
				}
				if ( emc_mq < 2.5) emc_ModMult[sector][cell]++;
				else candidates.push_back({ emc_index, emc_mq, beta });
			}
		}
		candCat->Clear();

		if (leptonsOnly) continue;
		Int_t nEmcCluster = emcClusterCat->getEntries();
		pid.multTofRpc = mult_tofrpc;
		pid.multEmc    = nEmcCluster;
		pid.centBin    = cent_bin;
		pid.targetBin  = target_bin;


		vector < PID > photons;
		vector < ClusterCells > photonCells;
		vector < std::array<Float_t, 3> > photonPar; // parent momentum per photon
		vector < Float_t > photonTrk;                // trkAng per photon
		for (Int_t e = 0; e < nEmcCluster; e++) { // loop over all clusters in emc for finding photons
			HEmcCluster * cls       = (HEmcCluster *) emcClusterCat->getObject(e);
			HEmcClusterSim * clsSim = dynamic_cast < HEmcClusterSim * > (cls);

			Float_t qualityDTime = cls->getQualDTime();
			Int_t sector         = cls->getSector();
			Int_t cell = getSystemMap(cls->getCell());
			Int_t cell1200 = sector*200+cell;
			if (!isGoodCell(sector, cell)) continue;

			Int_t matchedPart = emc_ModMult[sector][cell];
			Float_t time      = cls->getTime();
			HGeomVector trackVec(cls->getXLab(), cls->getYLab(), cls->getZLab() - VertexZ);
			Double_t trackLength = trackVec.length();
			Double_t beta        = (trackLength / 1000.) / (time * 1.e-9) / TMath::C();
			Int_t size = cls->getNCells();


			if (matchedPart > 0 || beta < 0.8 || beta > 1.5) continue;
			ClusterCells cells;
			cells.edst = cls->getEnergy();
			if (!isSimulation) recalibrate(cls, emcCalCat, cells);
			else { // simulation / embedding: calibrated cell energies (ctot = E_cell), for a common cluster definition
				for (Int_t ic = 0; ic < cls->getNCells() && cells.nc < kMaxCells; ic++) {
					HLocation locc;
					locc.set(2, sector, (Int_t) cls->getCell(ic));
					HEmcCal * cal = (HEmcCal *) emcCalCat->getObject(locc);
					if (!cal) continue;
					cells.tot[cells.nc] = cal->getEnergy(); cells.cell[cells.nc] = getSystemMap(cls->getCell(ic)); cells.nc++;
				}
			}
			Float_t energy = cls->getEnergy();
			// sim: raw DST energy; exp: gen5-era recalibration. Final energy is recomputed offline (common/Calib.h)

			pid.emc_mq       = 1000;
			pid.betaCand     = 0;
			pid.qualityDTime = qualityDTime;

			for (Int_t i = 0; i < candidates.size(); i++) {
				if (candidates[i].emc_index == e && pid.emc_mq > candidates[i].emc_mq) {
					pid.emc_mq   = candidates[i].emc_mq;
					pid.betaCand = candidates[i].beta;
				}
			}

			if(pid.emc_mq>20&&abs(pid.qualityDTime)>10) {
				hBetaEcal->Fill(beta);
				hBetaEcalCells->Fill(cell1200,beta);

				hEnergyEcal->Fill(energy);
				hEnergyEcalCells->Fill(cell1200,energy);

				hSizeEcal->Fill(size);
				hSizeEcalCells->Fill(cell1200,size);

				hSizeEnergyEcal->Fill(energy,size);
			}
			if (energy < 40 && cells.edst < 40) continue;

			pid.sector      = sector;
			pid.cell        = cell;
			pid.size        = size;
			pid.time        = time;
			pid.energy      = energy;
			pid.beta        = beta;
			pid.xpos        = cls->getXLab();
			pid.ypos        = cls->getYLab();
			pid.zpos        = cls->getZLab() - VertexZ;
			pid.track       = 0;
			pid.trackParent = 0;
			pid.mom_kine    = 0;
			pid.idParent    = 0;

			std::array<Float_t, 3> par3 = { 0, 0, 0 };
			// truth: track = photon that made the cluster (directly or via conversion e+-), trackParent = its primary pi0/eta
			const Int_t track  = isSimulation && clsSim ? clsSim->getTrack() : 0;
			HGeantKine * pKine = track > 0 ? (HGeantKine *) geantKineCat->getObject(track - 1) : NULL; // embedding: real hits have track < 0
			if (pKine) {
				const Int_t id    = pKine->getID();
				HGeantKine * prnt = pKine->getParent(track);
				const Int_t idp   = prnt ? prnt->getID() : 0;
				HGeantKine * grandprnt = prnt ? prnt->getParent(prnt->getTrack()) : NULL;
				const Int_t idgrandp   = grandprnt ? grandprnt->getID() : 0;
				auto embedded = [&](HGeantKine * k) { return isEmbedding && k && k->getID() == 1 && k->isPrimary() && k->getGeneratorInfo() >= 500; };

				pid.track       = id == 1 ? track : (-100);
				pid.idParent    = idp;
				pid.trackParent = prnt && (idp == 7 || idp == 17) && prnt->isPrimary() ? prnt->getTrack() : (-100);
				pid.mom_kine    = pKine->getTotalMomentum();
				if (pid.trackParent > 0) prnt->getMomentum(par3[0], par3[1], par3[2]);
				if (embedded(pKine)) { pid.idParent = 7; pid.trackParent = 1; } // PLUTO pi0 Dalitz: the photon is a primary
				auto injected = [&](HGeantKine * k) { return !isEmbedding && k && k->getID() == 1 && k->isPrimary() && k->getGeneratorInfo() >= 600; };
				auto injSet = [&](HGeantKine * g) { const TLorentzVector & e = injEta[g->getGeneratorInfo()]; pid.idParent = 17; pid.trackParent = 100000 + g->getGeneratorInfo();
					par3 = { (Float_t) e.Px(), (Float_t) e.Py(), (Float_t) e.Pz() }; };
				if (injected(pKine)) injSet(pKine);
				if ((id == 2 || id == 3) && injected(prnt)) { pid.track = prnt->getTrack(); pid.mom_kine = prnt->getTotalMomentum(); injSet(prnt); }
				if ((id == 2 || id == 3) && idp == 1 && (idgrandp == 7 || idgrandp == 17 || embedded(prnt))) {
					pid.track       = prnt->getTrack();
					pid.trackParent = grandprnt ? grandprnt->getTrack() : 1;
					pid.idParent    = grandprnt ? idgrandp : 7;
					pid.mom_kine    = prnt->getTotalMomentum();
					if (grandprnt) grandprnt->getMomentum(par3[0], par3[1], par3[2]);
				}
			}
			Float_t ang = 180;
			const TVector3 dir(pid.xpos, pid.ypos, pid.zpos);
			for (auto & u : usedTracks) ang = TMath::Min(ang, (Float_t) (dir.Angle(u) * TMath::RadToDeg()));
			photons.push_back(pid);
			photonPar.push_back(par3);
			photonTrk.push_back(ang);
			photonCells.push_back(cells);
		} // loop over emc

		Bool_t isFirstEvent = kTRUE;
		for (size_t ip = 0; ip < photons.size(); ip++) {
			pid = photons[ip];
			cc  = photonCells[ip];
			for (Int_t k = 0; k < 3; k++) ppar[k] = photonPar[ip][k];
			trkAng = photonTrk[ip];
			if (isFirstEvent) { pid.newEvent = 1; isFirstEvent = kFALSE; } else { pid.newEvent = 0; }
			pid.multPhoton = photons.size();
			nt.Fill();
		}

		if(photons.size()==0) {
			cc.nc = 0; cc.edst = 0; ppar[0] = ppar[1] = ppar[2] = 0; trkAng = -1;
			pid.newEvent    = 1;
			pid.multPhoton  = 0;
			pid.emc_mq      = 0;
			pid.betaCand    = 0;
			pid.qualityDTime= 0;
			pid.sector      = 0;
			pid.cell        = 0;
			pid.size        = 0;
			pid.time        = 0;
			pid.energy      = 0;
			pid.beta        = 0;
			pid.xpos        = 0;
			pid.ypos        = 0;
			pid.zpos        = 0;
			pid.track       = 0;
			pid.trackParent = 0;
			pid.mom_kine    = 0;
			pid.idParent    = 0;
			nt.Fill();
		}



	} // event loop
	if (outLep) { outLep->cd(); ntLep.SetDirectory(outLep); ntLep.Write(); outLep->Close(); }
	else ntLep.SetDirectory(0);
	out->cd();
	out->GetList()->Write();
	TMacro * m = new TMacro("exp_sim_to_photons.C");
	TTree macros("macros", "macros");
	macros.GetUserInfo()->Add(m);
	macros.Write();





	out->Save();
	out->Close();
	return 0;
} /* fill_ttree_diphoton */
