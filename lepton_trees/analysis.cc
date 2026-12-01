// makeLeptonTrees <dst1,dst2,...> <out.root> <nEvents> <beam time> <keep mask>
// keep mask: HParticleEvtInfo bits an event needs to be used
#include "TROOT.h"
#include "TString.h"
#include "makeLeptonTrees.cpp"
#include <cstdlib>
#include <iostream>
using namespace std;

int main(int argc, char **argv)
{
    TROOT Analysis("Analysis","compiled analysis macro");

    if (argc != 6) {
        cerr<<"usage: makeLeptonTrees <dst1,dst2,...> <out.root> <nEvents> <mar19|feb22|feb24|apr25> <keep mask>"<<endl;
        return 1;
    }
    return makeLeptonTrees(argv[1], argv[2], argv[4], TString(argv[3]).Atoi(), strtoul(argv[5], nullptr, 0));
}
