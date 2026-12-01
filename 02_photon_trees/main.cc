#include "TString.h"
#include "TROOT.h"
#include <iostream>

#include "exp_sim_to_photons.C"

int main(int argc, char **argv)
{
    TROOT Analysis("exp_sim_to_photons","Compiled analysis macro filling the photon tree");
    
    std::cout<<argc<<" Arguments: "<<std::endl;
    if(argc>1) std::cout<<"input filename   = "<<argv[1]<<std::endl;
    if(argc>2) std::cout<<"output filename  = "<<argv[2]<<std::endl;
    if(argc>3) std::cout<<"sim/exp          = "<<(atoi(argv[3])==0?"SIMULATION":(atoi(argv[3])==2?"EXPERIMENT, leptons only":"EXPERIMENT"))<<std::endl;
    if(argc>4) std::cout<<"number of events = "<<argv[4]<<std::endl;
    
    
    TString nEvents       ;
    TString isExperiment  ;
    switch (argc)
    {
        case 3:
            return exp_sim_to_photons(TString(argv[1]), TString(argv[2]), 1, -1);
            break;
        case 4:       // just inputfile name + nEvents
            isExperiment = argv[3];
            return exp_sim_to_photons(TString(argv[1]), TString(argv[2]), atoi(isExperiment.Data()), -1);
            break;
        case 5:       // inputfile name + nEvents + isExperiment
            isExperiment = argv[3];
            nEvents      = argv[4];
            return exp_sim_to_photons(TString(argv[1]), TString(argv[2]), atoi(isExperiment.Data()), atoi(nEvents.Data()));
            break;
        default:
            cerr<<"ERROR: exp_sim_to_photons() : WRONG NUMBER OF ARGUMENTS! TString infile="",TString outfile="", isExperiment=1, nevents=-1"<<std::endl;
            return 1; // fail
    }
}

