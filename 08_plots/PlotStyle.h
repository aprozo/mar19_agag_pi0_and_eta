// Common style of the final plots (thesis ch. 5): colours, frames, systematic boxes, legends.
#pragma once
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TH3F.h"
#include "TProfile.h"
#include "TProfile2D.h"
#include "TGraphErrors.h"
#include "TGraphAsymmErrors.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TVectorD.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLatex.h"
#include "TLine.h"
#include "TBox.h"
#include "TColor.h"
#include "TStyle.h"
#include "TSystem.h"
#include "TMath.h"
#include <vector>
#include <iostream>
#include <sstream>

const Int_t kC = 3;
const char * cName[kC] = { "0-10%", "10-20%", "20-30%" };
// data set (datasets/<ds>.conf, exported by common/paths.sh; defaults 1.58A GeV): label, beam energy, Glauber participants 0-10, 10-20, 20-30 %
const TString kLabel = gSystem->Getenv("LABEL") ? gSystem->Getenv("LABEL") : "Ag+Ag 1.58A GeV";
const TString kSimLabel = gSystem->Getenv("SIM_LABEL") ? gSystem->Getenv("SIM_LABEL") : "SMASH"; // reference simulation
const Double_t kEbeam = gSystem->Getenv("EBEAM") ? atof(gSystem->Getenv("EBEAM")) : 1.58;
Double_t envAPart(Int_t i, Double_t def) { std::istringstream in(gSystem->Getenv("APART") ? gSystem->Getenv("APART") : ""); Double_t v = def; for (Int_t k = 0; k <= i; k++) if (!(in >> v)) return def; return v; }
const Double_t aPart[kC] = { envAPart(0, 160.9), envAPart(1, 114.5), envAPart(2, 81.1) }, eAPart[kC] = { 6.9, 6.2, 5.1 };
const Double_t kMPi = 134.977;
const Double_t kChg[kC] = { 11.8, 8.2, 5.9 }, kChgE[kC] = { 1.3, 0.9, 0.7 }; // (pi+ + pi-)/2, 4pi, 1.58A GeV data (preliminary, gen5): cross-check, drawn with a charged-pion dir
Int_t colC(Int_t i) { const char * h[3] = { "#3f6fe6", "#ee5a45", "#26a326" }; return TColor::GetColor(h[i % 3]); }
Int_t colPt(Int_t i) { const char * h[4] = { "#3f6fe6", "#ee5a45", "#26a326", "#9b4fd1" }; return TColor::GetColor(h[i % 4]); }
Int_t colY(Int_t i) { const char * h[10] = { "#8c5a00", "#b8860b", "#d9a441", "#e6850e", "#f2b84b", "#c79a2e", "#f5c518", "#a0522d", "#cd853f", "#daa520" }; return TColor::GetColor(h[i % 10]); }

TString gOut;
inline void save(TCanvas & c, const char * name) { c.SaveAs(gOut + "/" + name + ".pdf"); c.SaveAs(gOut + "/" + name + ".png"); }
void st(TH1 * h, Int_t col, Int_t mk, Double_t ms = 1.0) { h->SetLineColor(col); h->SetMarkerColor(col); h->SetMarkerStyle(mk); h->SetMarkerSize(ms); h->SetStats(0); }
void stg(TGraph * g, Int_t col, Int_t mk, Double_t ms = 1.0) { g->SetLineColor(col); g->SetMarkerColor(col); g->SetMarkerStyle(mk); g->SetMarkerSize(ms); }
TH1D * frame(const char * name, const char * titles, Double_t x0, Double_t x1, Double_t y0, Double_t y1)
{
	TH1D * f = new TH1D(name, titles, 10, x0, x1); f->SetMinimum(y0); f->SetMaximum(y1); f->SetStats(0);
	for (TAxis * a : { f->GetXaxis(), f->GetYaxis() }) { a->SetTitleSize(0.05); a->SetLabelSize(0.045); a->SetTitleFont(42); a->SetLabelFont(42); }
	f->GetYaxis()->SetTitleOffset(1.35); f->GetXaxis()->SetTitleOffset(1.1); f->Draw(); return f;
}
void pad(Double_t l = 0.15, Double_t b = 0.13, Double_t r = 0.04, Double_t t = 0.05) { gPad->SetLeftMargin(l); gPad->SetBottomMargin(b); gPad->SetRightMargin(r); gPad->SetTopMargin(t); gPad->SetTicks(1, 1); }
// systematic boxes: filled (yields) or open (flow)
void box(Double_t x, Double_t y, Double_t dx, Double_t dy, Int_t col, Bool_t filled)
{
	TBox * b = new TBox(x - dx, y - dy, x + dx, y + dy);
	if (filled) { b->SetFillColorAlpha(col, 0.3); b->SetLineWidth(0); b->Draw(); }
	else { b->SetFillStyle(0); b->SetLineColor(col); b->Draw("l"); }
}
TLegend * leg(Double_t x0, Double_t y0, Double_t x1, Double_t y1, Double_t ts = 0.04) { TLegend * l = new TLegend(x0, y0, x1, y1); l->SetBorderSize(0); l->SetFillStyle(0); l->SetTextSize(ts); l->SetTextFont(42); return l; }
TLatex * gTex = nullptr;
void text(Double_t x, Double_t y, const char * s, Double_t size = 0.045, Int_t align = 11) { gTex->SetTextSize(size); gTex->SetTextAlign(align); gTex->DrawLatex(x, y, s); }

