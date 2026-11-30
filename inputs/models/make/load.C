// load the UniGen classes ($UNIGEN, common/paths.sh) and modelFlow.C (ACLiC)
//   root -l -b -q 'load.C("<build dir>")' 'modelFlow.C+(...)'
void load(const char * bd = "") {
	if (bd[0]) gSystem->SetBuildDir(bd, kTRUE);
	const TString u = gSystem->Getenv("UNIGEN");
	gSystem->AddIncludePath("-I" + u + " -I" + TString(gSystem->DirName(u)));
	for (const char * c : { "UParticle", "UEvent", "URun" }) gROOT->ProcessLine(Form(".L %s/%s.cxx+", u.Data(), c));
	gROOT->ProcessLine(".L modelFlow.C+");
}
