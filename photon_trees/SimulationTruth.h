#ifndef ECAL_SIMULATION_TRUTH_H
#define ECAL_SIMULATION_TRUTH_H
// Simulation truth of the photon trees: Geant photon of a cluster, primary pi0 / eta of the event.
#include "hcategory.h"
#include "hgeantkine.h"
#include "hades.h"
#include "../common/PhotonTree.h"

// photon of a pluto pi0/eta decay in the embedding (its parent is not a Geant track)
Bool_t isEmbeddedPhoton(HGeantKine * kine)
{
	if (kine->getParentTrack() != 0 || kine->getID() != 1) return kFALSE;
	return kine->getGeneratorInfo1() == 7 || kine->getGeneratorInfo1() == 17;
}

// photon behind a cluster track (directly or via a conversion e+-), nullptr if none
HGeantKine * photonOfTrack(HCategory * kineCategory, Int_t track)
{
	if (track <= 0) return nullptr;
	HGeantKine * kine = (HGeantKine *) kineCategory->getObject(track - 1);
	if (!kine) return nullptr;
	if (kine->getID() == 1) return kine;

	if ((kine->getID() == 2 || kine->getID() == 3) && kine->getParentTrack() > 0) {
		HGeantKine * parent = (HGeantKine *) kineCategory->getObject(kine->getParentTrack() - 1);
		if (parent && parent->getID() == 1) return parent;
	}
	return nullptr;
}

// primary pi0 / eta of the event (embedding: sum of the pluto decay photons, generatedTrack = -(pluto index + 1))
void storeGenerated(EventRow & row, HCategory * kineCategory)
{
	for (Int_t kineIndex = 0; kineIndex < kineCategory->getEntries() && row.nGenerated < kMaxGenerated; kineIndex++) {
		HGeantKine * kine = (HGeantKine *) kineCategory->getObject(kineIndex);
		if (kine->getParentTrack() != 0) continue;
		Float_t px, py, pz;
		kine->getMomentum(px, py, pz);

		if (kine->getID() == 7 || kine->getID() == 17) {
			row.generatedId[row.nGenerated] = kine->getID();
			row.generatedTrack[row.nGenerated] = kine->getTrack();
			row.generatedPx[row.nGenerated] = px;
			row.generatedPy[row.nGenerated] = py;
			row.generatedPz[row.nGenerated] = pz;
			row.nGenerated++;
		} else if (kine->getID() == 1 && isEmbeddedPhoton(kine)) {
			const Int_t track = -(kine->getGeneratorInfo2() + 1);
			Int_t generated = 0;
			while (generated < row.nGenerated && row.generatedTrack[generated] != track) generated++;
			if (generated == row.nGenerated) {
				row.generatedId[generated] = kine->getGeneratorInfo1();
				row.generatedTrack[generated] = track;
				row.generatedPx[generated] = 0;
				row.generatedPy[generated] = 0;
				row.generatedPz[generated] = 0;
				row.nGenerated++;
			}
			row.generatedPx[generated] += px;
			row.generatedPy[generated] += py;
			row.generatedPz[generated] += pz;
		}
	}
}

#endif
