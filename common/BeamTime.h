#ifndef ECAL_BEAM_TIME_H
#define ECAL_BEAM_TIME_H
// HADES beam-time id of a beam-time name, -1 if unknown.
#include "hades.h"
#include "TString.h"

Int_t beamTimeId(TString beamTime)
{
	if (beamTime == "mar19") return HADES::kMar19;
	if (beamTime == "feb22") return HADES::kFeb22;
	if (beamTime == "feb24") return HADES::kFeb24;
	if (beamTime == "apr25") return HADES::kApr25;
	return -1;
}
#endif
