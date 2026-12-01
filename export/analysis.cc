// exportCalibration <mode> <arguments>: export of a finished calibration
//   hydra  <allParam.root> <dst1,dst2,...> <corr dir> <out dir> <name> <beam time>   HEmcCalPar ASCII with the pi0 factors
//   tables <corr dir> <hydra dir> <out>/<name>                                      text tables and <out>/<name>.root
//   qa     <calwork dir> <corr dir> <simulation fill> <qa dir> <beam time> <tie passes>   QA plots and qa_summary.pdf
#include "TROOT.h"
#include "TError.h"
#include "TString.h"
#include "exportParameters.cpp"
#include "makeQaPlots.cpp"
#include <iostream>
using namespace std;

int main(int argc, char **argv)
{
    TROOT Analysis("Analysis","compiled analysis macro");
    gErrorIgnoreLevel = kError;

    const TString mode = argc > 1 ? argv[1] : "";
    if (mode == "hydra" && argc == 8) return exportHydra(argv[2], argv[3], argv[4], argv[5], argv[6], argv[7]);
    if (mode == "tables" && argc == 5) return exportParameters(argv[2], argv[3], argv[4]);
    if (mode == "qa" && argc == 8) return makeQaPlots(argv[2], argv[3], argv[4], argv[5], argv[6], TString(argv[7]).Atoi());

    cerr<<"usage: exportCalibration hydra|tables|qa <arguments> (see analysis.cc)"<<endl;
    return 1;
}
