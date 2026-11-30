// betaWindows <fill> <corr> [sim]: photon beta windows per cell, energy bin and beam-time period
//   fill   pair-histogram fill made without a beta cut (histogram hBeta)
//   corr   table directory; writes beta_windows.txt (sim: beta_windows_sim.txt)
#include "TROOT.h"
#include "TError.h"
#include "TString.h"
#include "fitBetaWindows.cpp"
#include <iostream>
using namespace std;

int main(int argc, char **argv)
{
    TROOT Analysis("Analysis","compiled analysis macro");
    gErrorIgnoreLevel = kError;

    if (argc < 3) {
        cerr<<"usage: betaWindows <fill> <corr> [sim]"<<endl;
        return 1;
    }
    const Bool_t sim = argc > 3 && TString(argv[3]).Atoi();
    return fitBetaWindows(argv[1], argv[2], sim);
}
