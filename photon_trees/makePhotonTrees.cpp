// Photon trees from DSTs (data or simulation): one entry per event, neutral ECAL clusters with their cells.
// leptonsOnly (data): the lepton tree for the ToT curves instead.
// keepMask: HParticleEvtInfo bits an event needs to be stored (data only).
#include "hades.h"
#include "hloop.h"
#include "htime.h"
#include "htool.h"
#include "hcategorymanager.h"
#include "hcategory.h"
#include "hevent.h"
#include "heventheader.h"
#include "hrecevent.h"
#include "hparticledef.h"
#include "hparticlecand.h"
#include "hparticleevtinfo.h"
#include "hparticletracksorter.h"
#include "hemccal.h"
#include "hemccluster.h"
#include "hemcclustersim.h"
#include "hemcdetector.h"
#include "hgeantkine.h"
#include "emcdef.h"
#include "hgeantdef.h"
#include "TFile.h"
#include "TTree.h"
#include "TH1D.h"
#include "TMath.h"
#include "TSystem.h"
#include "../common/PhotonTree.h"
#include "../common/BeamTime.h"
#include "SimulationTruth.h"
#include <iostream>
#include <vector>

using namespace std;

// stored clusters
const Float_t kClusterEnergyMin = 30;   // [MeV]
const Float_t kBetaMin = 0.7;
const Float_t kBetaMax = 1.4;

// stored leptons
const Float_t kLeptonMatchQualityMax = 2.5;
const Float_t kLeptonRichQualityMax = 1.5;
const Float_t kLeptonRingRadiusMin = 17;

Int_t makePhotonTrees(TString input, TString outFile, TString beamTime, Int_t nEvents, UInt_t keepMask, Bool_t leptonsOnly)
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
	if (!loop.setInput("-*,+HEmcCal,+HEmcCluster,+HParticleEvtInfo,+HParticleCand,+HGeantKine")) {
		cerr << "setInput failed" << endl;
		return 2;
	}
	HCategory * calCategory = HCategoryManager::getCategory(catEmcCal);
	HCategory * clusterCategory = HCategoryManager::getCategory(catEmcCluster);
	HCategory * candCategory = HCategoryManager::getCategory(catParticleCand);
	HCategory * kineCategory = HCategoryManager::getCategory(catGeantKine, kFALSE);
	const Bool_t sim = kineCategory != nullptr;

	TFile * out = TFile::Open(outFile, "RECREATE");
	TTree * tree = new TTree("ev", "ECAL calibration events");   // owned by the output file
	tree->SetAutoSave(0);
	EventRow row;
	row.branch(*tree, sim);
	TTree * leptonTree = nullptr;
	LeptonRow lepton;
	HParticleTrackSorter sorter;
	if (leptonsOnly && !sim) {
		leptonTree = new TTree("lep", "leptons with an ECAL cluster");
		leptonTree->SetAutoSave(0);
		lepton.branch(*leptonTree);
		sorter.setIgnoreInnerMDC();
		sorter.init();
	}
	TH1D * hEvents = new TH1D("hEvents", ";;events", 3, 0, 3);   // all, stored, with clusters
	TH1D * hBeam = new TH1D("hBeam", ";beam time [day];stored events", 20000, 0, 365);

	Long64_t nEntries = loop.getEntries();
	if (nEvents > 0) nEntries = TMath::Min((Long64_t) nEvents, nEntries);
	TString fileName;
	Float_t fileTime = 0;
	vector<Float_t> matchQuality;
	Long64_t nPhotons = 0;

	for (Long64_t entry = 0; entry < nEntries; entry++) {
		if (loop.nextEvent(entry) <= 0) break;
		hEvents->Fill(0);

		// beam time from the HLD file name (data, embedding)
		if (loop.isNewFile(fileName)) {
			fileTime = 0;
			if (!sim || TString(gSystem->BaseName(fileName)).BeginsWith("be")) {
				TString type;
				Int_t year, day, hour, minute, second, eventBuilder;
				HTime::splitFileName(HTime::stripFileName(fileName), type, year, day, hour, minute, second, eventBuilder);
				fileTime = day + (hour + (minute + second / 60.) / 60.) / 24.;
			}
		}

		// event
		HParticleEvtInfo * eventInfo = (HParticleEvtInfo *) HCategoryManager::getObject(eventInfo, catParticleEvtInfo, 0);
		if (!eventInfo) continue;
		row.flags = 0;
		for (Int_t bit = 0; bit < 18; bit++) {
			if (eventInfo->isGoodEvent(1u << bit)) row.flags |= 1u << bit;
		}
		if (!sim && (row.flags & keepMask) != keepMask) continue;
		row.beamTime = fileTime;
		row.vertexZ = gHades->getCurrentEvent()->getHeader()->getVertexReco().getZ();
		row.multiplicity = eventInfo->getSumTofMultCut() + eventInfo->getSumRpcMultHitCut();
		for (Int_t sector = 0; sector < 6; sector++) row.tracksPerSector[sector] = 0;

		// leptons with a cluster of one or two cells
		if (leptonTree) {
			sorter.cleanUp();
			sorter.resetFlags(kTRUE, kTRUE, kTRUE, kTRUE);
			sorter.fill(HParticleTrackSorter::selectLeptons);
			sorter.selectBest(Particle::kIsBestRKSorter, Particle::kIsLeptonSorter);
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
				leptonTree->Fill();
			}
			hEvents->Fill(1);
			continue;
		}

		// best EMC match quality of a charged candidate per cluster
		const Int_t nClusters = clusterCategory->getEntries();
		matchQuality.assign(nClusters, 99.f);
		for (Int_t candIndex = 0; candIndex < candCategory->getEntries(); candIndex++) {
			HParticleCand * cand = (HParticleCand *) candCategory->getObject(candIndex);
			if (cand->getSector() >= 0 && cand->getSector() < 6 && row.tracksPerSector[cand->getSector()] < 255) row.tracksPerSector[cand->getSector()]++;
			const Int_t emcIndex = cand->getEmcInd();
			if (emcIndex >= 0 && emcIndex < nClusters) matchQuality[emcIndex] = TMath::Min(matchQuality[emcIndex], cand->getMetaMatchQualityEmc());
		}
		row.nClustersAll = nClusters;
		row.nClusters = 0;
		row.nCells = 0;
		row.nGenerated = 0;

		// simulation: primary pi0 / eta
		if (sim) storeGenerated(row, kineCategory);

		// neutral clusters (no RPC match) with their cells
		for (Int_t clusterIndex = 0; clusterIndex < nClusters && row.nClusters < kMaxClusters; clusterIndex++) {
			HEmcCluster * cluster = (HEmcCluster *) clusterCategory->getObject(clusterIndex);
			if (cluster->getRpcIndex() >= 0 || cluster->getEnergy() < kClusterEnergyMin) continue;

			const Double_t px = cluster->getXLab(), py = cluster->getYLab(), pz = cluster->getZLab() - row.vertexZ;
			const Double_t path = TMath::Sqrt(px * px + py * py + pz * pz);
			Double_t beta = 0;
			if (cluster->getTime() > 0) beta = path / (cluster->getTime() * TMath::C() * 1e-6);   // mm / (ns * mm/ns)
			if (beta < kBetaMin || beta > kBetaMax) continue;

			const Int_t nCells = cluster->getNCells();
			if (row.nCells + nCells > kMaxCells) break;

			const Int_t sector = cluster->getSector(), stored = row.nClusters;
			row.sector[stored] = sector;
			row.cell[stored] = HEmcDetector::getPositionFromCell(cluster->getCell());
			row.size[stored] = nCells;
			row.energy[stored] = cluster->getEnergy();
			row.time[stored] = cluster->getTime();
			row.beta[stored] = beta;
			row.positionX[stored] = px;
			row.positionY[stored] = py;
			row.positionZ[stored] = pz;
			row.matchQuality[stored] = matchQuality[clusterIndex];
			row.rpcTimeQuality[stored] = cluster->getQualDTime();
			row.firstCell[stored] = row.nCells;

			for (Int_t cell = 0; cell < nCells; cell++) {
				const Int_t cellIndex = cluster->getCell(cell);
				HLocation location;
				location.set(2, sector, cellIndex);
				HEmcCal * cal = (HEmcCal *) calCategory->getObject(location);
				if (!cal) continue;
				row.cellPosition[row.nCells] = HEmcDetector::getPositionFromCell(cellIndex);
				row.cellEnergy[row.nCells] = cal->getEnergy();
				row.cellToT[row.nCells] = cal->getWidth();
				row.nCells++;
			}
			if (row.nCells == row.firstCell[stored]) continue;   // no cal objects

			// leading (seed) cell first
			for (Int_t cell = row.firstCell[stored] + 1; cell < row.nCells; cell++) {
				if (row.cellPosition[cell] != row.cell[stored]) continue;
				std::swap(row.cellPosition[cell], row.cellPosition[row.firstCell[stored]]);
				std::swap(row.cellEnergy[cell], row.cellEnergy[row.firstCell[stored]]);
				std::swap(row.cellToT[cell], row.cellToT[row.firstCell[stored]]);
			}

			// simulation truth
			row.trueEnergy[stored] = 0;
			row.parentId[stored] = 0;
			row.primary[stored] = 0;
			row.parentTrack[stored] = 0;
			if (sim) {
				HEmcClusterSim * clusterSim = dynamic_cast<HEmcClusterSim *>(cluster);
				HGeantKine * photon = clusterSim ? photonOfTrack(kineCategory, clusterSim->getTrack()) : nullptr;
				if (photon) {
					row.trueEnergy[stored] = photon->getTotalMomentum();
					HGeantKine * parent = nullptr;
					if (photon->getParentTrack() > 0) parent = (HGeantKine *) kineCategory->getObject(photon->getParentTrack() - 1);
					row.parentId[stored] = parent ? parent->getID() : 0;
					row.parentTrack[stored] = parent ? parent->getTrack() : 0;
					row.primary[stored] = parent && (parent->getID() == 7 || parent->getID() == 17) && parent->getParentTrack() == 0;
					if (isEmbeddedPhoton(photon)) {
						row.parentId[stored] = photon->getGeneratorInfo1();
						row.parentTrack[stored] = -(photon->getGeneratorInfo2() + 1);
						row.primary[stored] = 1;
					}
				}
			}
			row.nClusters++;
		}

		hEvents->Fill(1);
		if (row.nClusters) hEvents->Fill(2);
		nPhotons += row.nClusters;
		hBeam->Fill(row.beamTime);
		tree->Fill();
	}

	out->cd();
	if (leptonTree) leptonTree->Write();
	else tree->Write();
	hEvents->Write();
	hBeam->Write();
	printf("makePhotonTrees: %.0f events read, %.0f stored, %lld neutral clusters\n", hEvents->GetBinContent(1), hEvents->GetBinContent(2), nPhotons);
	out->Close();
	return 0;
}
