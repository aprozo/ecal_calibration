// calibration <step> <arguments>: one fit step, writes its table into the corr dir
//   totcurves   <tree list> <out dir> <summary.root> <day0,day1> [loss table]   tot_base.txt, tot_base_periods_orig.txt
//   gainperiods <corr>                                     tot_base_periods.txt, gain_period_exclusions.txt
//   centrality  <fill> <corr> [sim]                        centrality.txt (sim: centrality_sim.txt)
//   status      <fill> <corr>                              cell_status.txt (information only)
//   pi0         <fill> <corr> <summary.root> [rel|check]   pi0_cell_factors.txt (check: summary only)
//   timedep     <fill> <corr> <summary.root>               time_dependence_sector.txt
//   simscale    <fill> <corr> <1|2>                        sim_cell_scale.txt (1), sim_response.txt (2)
//   escale      <data fill> <sim fill> <corr> <summary.root>   nonlinearity_sim.txt
#include "TROOT.h"
#include "TError.h"
#include "TString.h"
#include "fitCalibration.cpp"
#include "../common/PhotonTree.h"
#include "TChain.h"
#include "TGraphErrors.h"
#include "TFitResult.h"
#include "fitToTCurves.cpp"
#include <iostream>
using namespace std;

int main(int argc, char **argv)
{
    TROOT Analysis("Analysis","compiled analysis macro");
    gErrorIgnoreLevel = kError;

    const TString step = argc > 1 ? argv[1] : "";
    const Int_t nArguments = argc - 2;
    TString argument[5];
    for (Int_t index = 0; index < nArguments && index < 5; index++) argument[index] = argv[2 + index];

    if (step == "totcurves"   && nArguments >= 4) return fitToTCurves(argument[0], argument[1], argument[2], argument[3], argument[4]);
    if (step == "gainperiods" && nArguments >= 1) return gainPeriods(argument[0]);
    if (step == "centrality"  && nArguments >= 2) return fitCentrality(argument[0], argument[1], nArguments > 2 && argument[2].Atoi());
    if (step == "status"      && nArguments >= 2) return fitCellStatus(argument[0], argument[1]);
    if (step == "pi0"         && nArguments >= 3) return fitCellFactors(argument[0], argument[1], argument[2], argument[3] == "rel", argument[3] == "check");
    if (step == "timedep"     && nArguments >= 3) return fitTimeDependence(argument[0], argument[1], argument[2]);
    if (step == "simscale"    && nArguments >= 3) return fitSimulation(argument[0], argument[1], argument[2].Atoi());
    if (step == "escale"      && nArguments >= 4) return fitEnergyScale(argument[0], argument[1], argument[2], argument[3]);

    cerr<<"usage: calibration <totcurves|gainperiods|centrality|status|pi0|timedep|simscale|escale> <arguments> (see analysis.cc)"<<endl;
    return 1;
}
