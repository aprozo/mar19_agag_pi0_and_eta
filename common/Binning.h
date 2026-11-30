#ifndef __BINNING__
#define __BINNING__
// Fine binning of the diphoton histograms; yields and flow are rebinned from these, so binning variations need no re-run.
const Int_t kCent = 3;                                           // 0-10, 10-20, 20-30 %
const Int_t kMassBins = 200; const Double_t kMassMin = 0, kMassMax = 800;      // 4 MeV
const Int_t kPtBins = 48;    const Double_t kPtMin = 0, kPtMax = 1200;        // 25 MeV/c
const Int_t kYBins = 20;     const Double_t kYMin = 0.05, kYMax = 1.05;       // 0.05 (y_cm)
// flow: THnF (mass, dphi, pt, y_cm)
const Int_t kFlowDim = 4;
const Int_t kFlowBins[kFlowDim]   = { 100, 24, 16, 16 };
const Double_t kFlowMin[kFlowDim] = { 0, -180, 100, 0.1 };
const Double_t kFlowMax[kFlowDim] = { 400, 180, 900, 0.9 };
#endif
