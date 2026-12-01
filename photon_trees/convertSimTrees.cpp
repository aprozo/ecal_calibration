// mar19 only: photon trees of the Ag+Ag analysis simulation (SMASH events, DSTs with the data ECAL cluster finder;
// exp_sim_to_photons: tree "nt", one row per photon, ctot = calibrated DST cell energy) -> photon trees of this package.
// Differences to makePhotonTrees: clusters with a matched charged candidate already removed, beta 0.8-1.5, cells of the
// good-cell map of that analysis only; vertex not stored (vz set to -35 mm, inside the Ag target).
#include "../common/PhotonTree.h"
#include "TFile.h"
#include "TChain.h"
#include "TH1D.h"
#include "TString.h"
#include "TObjArray.h"
#include "TObjString.h"
#include <iostream>

// one photon of the input tree (leaf names of its branch "pid")
struct PhotonRow {
	Float_t newEvent, multTofRpc, multEmc, multPhoton, centBin, targetBin, beamTime, RPlanePhi, impPar, emc_mq, qualityDTime, betaCand,
	        sector, cell, size, beta, energy, time, xpos, ypos, zpos, track, trackParent, mom_kine, idParent;
};

Int_t convertMar19SimTrees(TString inputs, TString outFile)
{
	TChain input("nt");
	TObjArray * names = inputs.Tokenize(",");
	for (Int_t index = 0; index < names->GetEntries(); index++) input.Add(((TObjString *) names->At(index))->GetString());

	// cells per photon: the input arrays are read into fixed buffers
	const Int_t kInputCells = 32;
	const Int_t largestCells = (Int_t) input.GetMaximum("nc");
	if (largestCells > kInputCells) {
		std::cerr << "convertMar19SimTrees: " << largestCells << " cells in a photon, buffers hold " << kInputCells << std::endl;
		return 1;
	}

	PhotonRow photonRow;
	Int_t nCells = 0;
	Float_t cellEnergy[kInputCells], cellPosition[kInputCells];
	input.SetBranchAddress("pid", &photonRow.newEvent);
	input.SetBranchAddress("nc", &nCells);
	input.SetBranchAddress("ctot", cellEnergy);
	input.SetBranchAddress("ccell", cellPosition);

	TFile * out = TFile::Open(outFile, "RECREATE");
	TTree * tree = new TTree("ev", "ECAL calibration events (converted mar19 simulation photon trees)");   // owned by the output file
	tree->SetAutoSave(0);
	EventRow row;
	row.branch(*tree, kTRUE);
	TH1D * hEvents = new TH1D("hEvents", ";;events", 3, 0, 3);
	row.nGenerated = 0;

	Long64_t nEvents = 0, nPhotons = 0;
	const Long64_t nRows = input.GetEntries();
	for (Long64_t entry = 0; entry <= nRows; entry++) {
		if (entry < nRows) input.GetEntry(entry);

		// new event (or end of input): store the previous one
		if (entry == nRows || photonRow.newEvent > 0.5) {
			if (nEvents > 0) {
				hEvents->Fill(0);
				hEvents->Fill(1);
				if (row.nClusters) hEvents->Fill(2);
				tree->Fill();
			}
			if (entry == nRows) break;

			nEvents++;
			row.beamTime = 0;
			row.flags = 0xffffffff;
			row.vertexZ = -35;
			row.multiplicity = (Short_t) photonRow.multTofRpc;
			row.nClustersAll = (Short_t) photonRow.multEmc;
			for (Int_t sector = 0; sector < 6; sector++) row.tracksPerSector[sector] = 0;
			row.nClusters = 0;
			row.nCells = 0;
		}

		if (photonRow.multPhoton < 0.5 || nCells <= 0) continue;
		if (row.nClusters >= kMaxClusters || row.nCells + nCells > kMaxCells) continue;

		// cluster
		const Int_t cluster = row.nClusters;
		row.sector[cluster] = (Char_t) photonRow.sector;
		row.cell[cluster] = (UChar_t) photonRow.cell;
		row.size[cluster] = (UChar_t) photonRow.size;
		row.energy[cluster] = photonRow.energy;
		row.time[cluster] = photonRow.time;
		row.beta[cluster] = photonRow.beta;
		row.positionX[cluster] = photonRow.xpos;
		row.positionY[cluster] = photonRow.ypos;
		row.positionZ[cluster] = photonRow.zpos;
		row.matchQuality[cluster] = photonRow.emc_mq >= 999 ? 99 : photonRow.emc_mq;
		row.rpcTimeQuality[cluster] = photonRow.qualityDTime;
		row.firstCell[cluster] = row.nCells;

		// cells, leading cell first
		Int_t leadingCell = 0;
		for (Int_t cell = 0; cell < nCells; cell++) {
			if ((Int_t) cellPosition[cell] == (Int_t) photonRow.cell) {
				leadingCell = cell;
				break;
			}
		}
		for (Int_t index = 0; index < nCells; index++) {
			// order: leading cell, cells before it, cells after it
			Int_t cell = index;
			if (index == 0) cell = leadingCell;
			else if (index <= leadingCell) cell = index - 1;

			row.cellPosition[row.nCells] = (UChar_t) cellPosition[cell];
			row.cellEnergy[row.nCells] = cellEnergy[cell];
			row.cellToT[row.nCells] = 0;
			row.nCells++;
		}

		// truth
		const Bool_t photon = photonRow.track > 0;
		const Bool_t primary = photon && photonRow.trackParent > 0 && (photonRow.idParent == 7 || photonRow.idParent == 17);
		row.trueEnergy[cluster] = photon ? photonRow.mom_kine : 0;
		row.parentId[cluster] = photon ? (Short_t) photonRow.idParent : 0;
		row.primary[cluster] = primary;
		row.parentTrack[cluster] = primary ? (Int_t) photonRow.trackParent : 0;

		row.nClusters++;
		nPhotons++;
	}

	out->cd();
	tree->Write();
	hEvents->Write();
	out->Close();
	std::cout << "convertMar19SimTrees: " << nEvents << " events, " << nPhotons << " photons -> " << outFile << std::endl;
	return 0;
}
