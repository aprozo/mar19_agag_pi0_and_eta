// fixed-weight integrated flow: mean of the pt bins with the weights 1/sigma^2 of REF (same weights for all sets and estimators),
// so that cut variations do not change the result through the pt composition of the merged bin
//   root -l -b -q 'flowDerive.C("flowint dir")'      adds v{1,2}fix_{std,quad} (classes 0-2, 0-30 %) and v{1,2}confix_{std,quad} to every file
void flowDerive(TString dir)
{
	TFile * fr = TFile::Open(dir + "/REF.root");
	std::vector<std::vector<Double_t>> w(8);
	for (Int_t h = 1; h <= 2; h++) for (Int_t c = 0; c < 4; c++) { TH1 * r = (TH1 *) fr->Get(Form("v%dpt_std_c%d", h, c)); for (Int_t b = 1; b <= 4; b++) w[(h - 1) * 4 + c].push_back(r->GetBinError(b) > 0 ? 1 / TMath::Power(r->GetBinError(b), 2) : 0); }
	std::vector<std::vector<Double_t>> wc(2); // contrast groups: bins (1,2),(5,6),(9,10),(13,14)
	for (Int_t h = 1; h <= 2; h++) { TH1 * r = (TH1 *) fr->Get(Form("v%dcon_std", h)); for (Int_t b = 1; b <= 16; b++) wc[h - 1].push_back(r->GetBinError(b) > 0 ? 1 / TMath::Power(r->GetBinError(b), 2) : 0); }
	fr->Close();
	void * d = gSystem->OpenDirectory(dir); const char * e;
	while ((e = gSystem->GetDirEntry(d))) { TString s = e; if (!s.EndsWith(".root") || s.BeginsWith("flowsys")) continue;
		TFile * f = TFile::Open(dir + "/" + s, "UPDATE"); if (!f || f->IsZombie()) continue;
		for (const char * mn : { "std", "quad" }) for (Int_t h = 1; h <= 2; h++) {
			TH1D * o = new TH1D(Form("v%dfix_%s", h, mn), ";class;v", 4, 0, 4);
			for (Int_t c = 0; c < 4; c++) { TH1 * v = (TH1 *) f->Get(Form("v%dpt_%s_c%d", h, mn, c)); if (!v) continue; Double_t sw = 0, sv = 0, se = 0;
				for (Int_t b = 1; b <= 4; b++) { if (v->GetBinError(b) <= 0) continue; const Double_t x = w[(h - 1) * 4 + c][b - 1]; sw += x; sv += x * v->GetBinContent(b); se += x * x * TMath::Power(v->GetBinError(b), 2); }
				if (sw > 0) { o->SetBinContent(c + 1, sv / sw); o->SetBinError(c + 1, TMath::Sqrt(se) / sw); } }
			TH1D * oc = new TH1D(Form("v%dconfix_%s", h, mn), ";group;v", 4, 0, 4); TH1 * v = (TH1 *) f->Get(Form("v%dcon_%s", h, mn));
			for (Int_t g = 0; v && g < 4; g++) { Double_t sw = 0, sv = 0, se = 0; for (Int_t b : { 4 * g + 1, 4 * g + 2 }) { if (v->GetBinError(b) <= 0) continue; const Double_t x = wc[h - 1][b - 1]; sw += x; sv += x * v->GetBinContent(b); se += x * x * TMath::Power(v->GetBinError(b), 2); }
				if (sw > 0) { oc->SetBinContent(g + 1, sv / sw); oc->SetBinError(g + 1, TMath::Sqrt(se) / sw); } }
			o->Write("", TObject::kOverwrite); oc->Write("", TObject::kOverwrite);
		}
		f->Close(); }
}
