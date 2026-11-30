// makePhotonTrees <dst1,dst2,...> <out.root> <nEvents> <beam time> <keep mask | convert>
// keep mask: HParticleEvtInfo bits an event needs to be stored; convert (mar19): inputs are photon trees of the Ag+Ag analysis
#include "TROOT.h"
#include "TString.h"
#include "makePhotonTrees.cpp"
#include "convertSimTrees.cpp"
#include <cstdlib>
#include <iostream>
using namespace std;

int main(int argc, char **argv)
{
    TROOT Analysis("Analysis","compiled analysis macro");

    if (argc != 6) {
        cerr<<"usage: makePhotonTrees <dst1,dst2,...> <out.root> <nEvents> <mar19|feb22|feb24|apr25> <keep mask | convert>"<<endl;
        return 1;
    }
    const TString keepMask = argv[5];
    if (keepMask == "convert") return convertMar19SimTrees(argv[1], argv[2]);
    return makePhotonTrees(argv[1], argv[2], argv[4], TString(argv[3]).Atoi(), strtoul(keepMask.Data(), nullptr, 0));
}
