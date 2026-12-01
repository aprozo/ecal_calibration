// Lepton trees from data DSTs: one entry per identified lepton with an ECAL cluster of one or two cells (ToT curves).
// keepMask: HParticleEvtInfo bits an event needs to be used.
#include "hades.h"
#include "hloop.h"
#include "htime.h"
#include "hcategorymanager.h"
#include "hcategory.h"
#include "hevent.h"
#include "heventheader.h"
#include "hparticledef.h"
#include "hparticlecand.h"
#include "hparticleevtinfo.h"
#include "hparticletracksorter.h"
#include "hemccal.h"
#include "hemccluster.h"
#include "hemcdetector.h"
#include "emcdef.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TMath.h"
#include "../common/PhotonTree.h"
#include "../common/BeamTime.h"
#include <iostream>

using namespace std;

// stored leptons
const Float_t kLeptonMatchQualityMax = 2.5;
const Float_t kLeptonRichQualityMax = 1.5;
const Float_t kLeptonRingRadiusMin = 17;

Int_t makeLeptonTrees(TString input, TString outFile, TString beamTime, Int_t nEvents, UInt_t keepMask)
{
	HEmcDetector emcDetector;   // fills the static cell -> position map
	HLoop loop(kTRUE);
	if (beamTimeId(beamTime) < 0) {
		cerr << "unknown beam time " << beamTime << endl;
		return 3;
	}
	gHades->setBeamTimeID((HADES::eBeamTime) beamTimeId(beamTime));

	Bool_t inputOk;
	if (input.Contains(",")) inputOk = loop.addMultFiles(input);
	else inputOk = loop.addFiles(input);
	if (!inputOk) {
		cerr << "no input " << input << endl;
		return 1;
	}
	if (!loop.setInput("-*,+HEmcCal,+HEmcCluster,+HParticleEvtInfo,+HParticleCand")) {
		cerr << "setInput failed" << endl;
		return 2;
	}
	HCategory * calCategory = HCategoryManager::getCategory(catEmcCal);
	HCategory * clusterCategory = HCategoryManager::getCategory(catEmcCluster);
	HCategory * candCategory = HCategoryManager::getCategory(catParticleCand);

	TFile * out = TFile::Open(outFile, "RECREATE");
	TTree * tree = new TTree("lep", "leptons with an ECAL cluster");   // owned by the output file
	tree->SetAutoSave(0);
	LeptonRow lepton;
	lepton.branch(*tree);
	HParticleTrackSorter sorter;
	sorter.setIgnoreInnerMDC();
	sorter.init();
	TH1D * hEvents = new TH1D("hEvents", ";;events", 2, 0, 2);   // all, used
	TH1D * hBeam = new TH1D("hBeam", ";beam time [day];used events", 20000, 0, 365);

	Long64_t nEntries = loop.getEntries();
	if (nEvents > 0) nEntries = TMath::Min((Long64_t) nEvents, nEntries);
	TString fileName;
	Float_t fileTime = 0;
	Long64_t nLeptons = 0;

	for (Long64_t entry = 0; entry < nEntries; entry++) {
		if (loop.nextEvent(entry) <= 0) break;
		hEvents->Fill(0);

		// beam time from the HLD file name
		if (loop.isNewFile(fileName)) {
			TString type;
			Int_t year, day, hour, minute, second, eventBuilder;
			HTime::splitFileName(HTime::stripFileName(fileName), type, year, day, hour, minute, second, eventBuilder);
			fileTime = day + (hour + (minute + second / 60.) / 60.) / 24.;
		}

		// event
		HParticleEvtInfo * eventInfo = (HParticleEvtInfo *) HCategoryManager::getObject(eventInfo, catParticleEvtInfo, 0);
		if (!eventInfo) continue;
		UInt_t flags = 0;
		for (Int_t bit = 0; bit < 18; bit++) {
			if (eventInfo->isGoodEvent(1u << bit)) flags |= 1u << bit;
		}
		if ((flags & keepMask) != keepMask) continue;
		const Float_t vertexZ = gHades->getCurrentEvent()->getHeader()->getVertexReco().getZ();

		// best leptons of the track sorter
		sorter.cleanUp();
		sorter.resetFlags(kTRUE, kTRUE, kTRUE, kTRUE);
		sorter.fill(HParticleTrackSorter::selectLeptons);
		sorter.selectBest(Particle::kIsBestRKSorter, Particle::kIsLeptonSorter);

		// leptons with a cluster of one or two cells
		for (Int_t candIndex = 0; candIndex < candCategory->getEntries(); candIndex++) {
			HParticleCand * cand = (HParticleCand *) candCategory->getObject(candIndex);
			if (!cand->isFlagBit(Particle::kIsLepton) || cand->getEmcInd() < 0) continue;
			if (cand->getMetaMatchQualityEmc() >= kLeptonMatchQualityMax) continue;
			if (cand->getRichMatchingQuality() < 0 || cand->getRichMatchingQuality() >= kLeptonRichQualityMax) continue;
			if (cand->getRingRadius() < kLeptonRingRadiusMin) continue;
			HEmcCluster * cluster = (HEmcCluster *) clusterCategory->getObject(cand->getEmcInd());
			if (!cluster || cluster->getNCells() > 2) continue;
			HLocation location;
			location.set(2, cluster->getSector(), (Int_t) cluster->getCell(0));
			HEmcCal * cal = (HEmcCal *) calCategory->getObject(location);
			if (!cal) continue;

			lepton.beamTime = fileTime;
			lepton.sector = cluster->getSector();
			lepton.cell = HEmcDetector::getPositionFromCell(cluster->getCell(0));
			lepton.size = cluster->getNCells();
			lepton.charge = cand->getCharge();
			lepton.tot = cal->getWidth();
			lepton.momentum = cand->getMomentum();
			lepton.energy = cluster->getEnergy();
			lepton.matchQuality = cand->getMetaMatchQualityEmc();
			lepton.richQuality = cand->getRichMatchingQuality();
			lepton.time = cluster->getTime();
			lepton.tof = cand->getTof();
			lepton.pathMeta = cand->getDistanceToMetaHit();
			const Double_t dx = cluster->getXLab(), dy = cluster->getYLab(), dz = cluster->getZLab() - vertexZ;
			lepton.emcDistance = TMath::Sqrt(dx * dx + dy * dy + dz * dz);
			tree->Fill();
			nLeptons++;
		}
		hEvents->Fill(1);
		hBeam->Fill(fileTime);
	}

	out->cd();
	tree->Write();
	hEvents->Write();
	hBeam->Write();
	printf("makeLeptonTrees: %.0f events read, %.0f used, %lld leptons\n", hEvents->GetBinContent(1), hEvents->GetBinContent(2), nLeptons);
	out->Close();
	return 0;
}
