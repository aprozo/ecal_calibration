// fillHistograms <tree list | tree1.root,tree2.root,...> <out.root> <corr dir> [key=value ...]
// options may also come joined by "+" (one job-array field); keys: fillHistograms.cpp
#include "TROOT.h"
#include "TError.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "fillHistograms.cpp"
#include <iostream>
#include <map>
using namespace std;

int main(int argc, char **argv)
{
    TROOT Analysis("Analysis","compiled analysis macro");
    gErrorIgnoreLevel = kError;

    if (argc < 4) {
        cerr<<"usage: fillHistograms <tree list | tree1.root,tree2.root,...> <out.root> <corr dir> [key=value ...]"<<endl;
        return 1;
    }
    map<TString, TString> options;
    for (Int_t index = 4; index < argc; index++) {
        TObjArray * words = TString(argv[index]).Tokenize("+");
        for (Int_t word = 0; word < words->GetEntries(); word++) {
            const TString option = ((TObjString *) words->At(word))->GetString();
            const Int_t equal = option.Index("=");
            if (equal > 0) options[option(0, equal)] = option(equal + 1, option.Length());
        }
        delete words;
    }
    return fillHistograms(argv[1], argv[2], argv[3], options);
}
