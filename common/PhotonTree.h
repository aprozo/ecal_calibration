#ifndef ECAL_EVENT_TREE_H
#define ECAL_EVENT_TREE_H
// Photon tree: one entry per event, event info + neutral ECAL clusters (no RPC match) with their cells.
// Cell = hydra mounting position 0..162 (HEmcCalPar ASCII "position"), cell id = 163*sector + position.
#include "TTree.h"

const Int_t kMaxClusters  = 200;
const Int_t kMaxCells     = 2000;
const Int_t kMaxGenerated = 200;

struct EventRow {
	// event
	Float_t beamTime = 0;                          // day of year + time of day (from the HLD file name); 0 in simulation
	UInt_t flags = 0;                              // bit k set: HParticleEvtInfo::isGoodEvent(1 << k)
	Float_t vertexZ = 0;                           // reconstructed vertex z [mm]
	Short_t multiplicity = 0;                      // TOF + RPC hit multiplicity
	UChar_t tracksPerSector[6];                    // particle candidates per sector
	Short_t nClustersAll = 0;                      // all ECAL clusters

	// clusters
	Int_t nClusters = 0;
	Char_t sector[kMaxClusters];
	UChar_t cell[kMaxClusters], size[kMaxClusters];
	Float_t energy[kMaxClusters], time[kMaxClusters], beta[kMaxClusters];
	Float_t positionX[kMaxClusters], positionY[kMaxClusters], positionZ[kMaxClusters];   // position relative to the vertex [mm]
	Float_t matchQuality[kMaxClusters];            // best EMC match quality of a candidate pointing to the cluster (99: none)
	Float_t rpcTimeQuality[kMaxClusters];          // cluster quality in time to RPC
	Short_t firstCell[kMaxClusters];               // index of the first cell of the cluster in the cell arrays (leading cell first)

	// cells
	Int_t nCells = 0;
	UChar_t cellPosition[kMaxCells];               // cell position
	Float_t cellEnergy[kMaxCells];                 // DST cell energy [MeV]
	Float_t cellToT[kMaxCells];                    // ToT (HEmcCal::getWidth)

	// simulation truth
	Float_t trueEnergy[kMaxClusters];              // energy of the photon that made the cluster (conversion e+- -> their photon), 0 if none
	Short_t parentId[kMaxClusters];                // Geant id of the parent of that photon, 0 if none
	Char_t primary[kMaxClusters];                  // 1: photon from a primary pi0/eta decay
	Int_t parentTrack[kMaxClusters];               // Geant track of that parent (both photons of a decay: same parentTrack); embedding: -(pluto index + 1)
	Int_t nGenerated = 0;                          // primary pi0 / eta
	Short_t generatedId[kMaxGenerated];
	Int_t generatedTrack[kMaxGenerated];
	Float_t generatedPx[kMaxGenerated], generatedPy[kMaxGenerated], generatedPz[kMaxGenerated];

	void branch(TTree & tree, Bool_t sim)
	{
		tree.Branch("beam", &beamTime, "beam/F");
		tree.Branch("flags", &flags, "flags/i");
		tree.Branch("vz", &vertexZ, "vz/F");
		tree.Branch("mult", &multiplicity, "mult/S");
		tree.Branch("secTrk", tracksPerSector, "secTrk[6]/b");
		tree.Branch("nAll", &nClustersAll, "nAll/S");

		tree.Branch("n", &nClusters, "n/I");
		tree.Branch("sec", sector, "sec[n]/B");
		tree.Branch("cell", cell, "cell[n]/b");
		tree.Branch("size", size, "size[n]/b");
		tree.Branch("e", energy, "e[n]/F");
		tree.Branch("t", time, "t[n]/F");
		tree.Branch("beta", beta, "beta[n]/F");
		tree.Branch("x", positionX, "x[n]/F");
		tree.Branch("y", positionY, "y[n]/F");
		tree.Branch("z", positionZ, "z[n]/F");
		tree.Branch("mq", matchQuality, "mq[n]/F");
		tree.Branch("dt", rpcTimeQuality, "dt[n]/F");
		tree.Branch("c0", firstCell, "c0[n]/S");

		tree.Branch("nc", &nCells, "nc/I");
		tree.Branch("cp", cellPosition, "cp[nc]/b");
		tree.Branch("ce", cellEnergy, "ce[nc]/F");
		tree.Branch("ctot", cellToT, "ctot[nc]/F");

		if (!sim) return;
		tree.Branch("eTrue", trueEnergy, "eTrue[n]/F");
		tree.Branch("idPar", parentId, "idPar[n]/S");
		tree.Branch("prim", primary, "prim[n]/B");
		tree.Branch("tPar", parentTrack, "tPar[n]/I");
		tree.Branch("ng", &nGenerated, "ng/I");
		tree.Branch("gid", generatedId, "gid[ng]/S");
		tree.Branch("gtr", generatedTrack, "gtr[ng]/I");
		tree.Branch("gpx", generatedPx, "gpx[ng]/F");
		tree.Branch("gpy", generatedPy, "gpy[ng]/F");
		tree.Branch("gpz", generatedPz, "gpz[ng]/F");
	}

	// returns kTRUE for simulation trees
	Bool_t read(TTree & tree)
	{
		tree.SetBranchAddress("beam", &beamTime);
		tree.SetBranchAddress("flags", &flags);
		tree.SetBranchAddress("vz", &vertexZ);
		tree.SetBranchAddress("mult", &multiplicity);
		tree.SetBranchAddress("secTrk", tracksPerSector);
		tree.SetBranchAddress("nAll", &nClustersAll);

		tree.SetBranchAddress("n", &nClusters);
		tree.SetBranchAddress("sec", sector);
		tree.SetBranchAddress("cell", cell);
		tree.SetBranchAddress("size", size);
		tree.SetBranchAddress("e", energy);
		tree.SetBranchAddress("t", time);
		tree.SetBranchAddress("beta", beta);
		tree.SetBranchAddress("x", positionX);
		tree.SetBranchAddress("y", positionY);
		tree.SetBranchAddress("z", positionZ);
		tree.SetBranchAddress("mq", matchQuality);
		tree.SetBranchAddress("dt", rpcTimeQuality);
		tree.SetBranchAddress("c0", firstCell);

		tree.SetBranchAddress("nc", &nCells);
		tree.SetBranchAddress("cp", cellPosition);
		tree.SetBranchAddress("ce", cellEnergy);
		tree.SetBranchAddress("ctot", cellToT);

		for (Int_t cluster = 0; cluster < kMaxClusters; cluster++) parentTrack[cluster] = 0;
		const Bool_t sim = tree.GetBranch("eTrue") != nullptr;
		if (!sim) return kFALSE;

		tree.SetBranchAddress("eTrue", trueEnergy);
		tree.SetBranchAddress("idPar", parentId);
		tree.SetBranchAddress("prim", primary);
		if (tree.GetBranch("tPar")) {   // generator truth (optional)
			tree.SetBranchAddress("tPar", parentTrack);
			tree.SetBranchAddress("ng", &nGenerated);
			tree.SetBranchAddress("gid", generatedId);
			tree.SetBranchAddress("gtr", generatedTrack);
			tree.SetBranchAddress("gpx", generatedPx);
			tree.SetBranchAddress("gpy", generatedPy);
			tree.SetBranchAddress("gpz", generatedPz);
		}
		return kTRUE;
	}

	// number of cells of a cluster
	Int_t clusterCells(Int_t cluster) const
	{
		if (cluster + 1 < nClusters) return firstCell[cluster + 1] - firstCell[cluster];
		return nCells - firstCell[cluster];
	}
};

// Lepton tree "lep" (lepton_trees): one entry per identified lepton with an ECAL cluster of at most two cells.
struct LeptonRow {
	Float_t beamTime = 0;
	UChar_t sector = 0, cell = 0, size = 0;        // cell = leading cell of the cluster
	Char_t charge = 0;
	Float_t tot = 0;                               // ToT of the leading cell
	Float_t momentum = 0;                          // [MeV/c]
	Float_t energy = 0;                            // DST cluster energy [MeV]
	Float_t matchQuality = 0;                      // track to ECAL cluster
	Float_t richQuality = 0;                       // track to RICH ring
	Float_t time = 0;                              // ECAL cluster time [ns]
	Float_t tof = 0;                               // candidate time of flight to META [ns]
	Float_t pathMeta = 0;                          // track length to the META hit [mm]
	Float_t emcDistance = 0;                       // vertex to ECAL cluster [mm]

	void branch(TTree & tree)
	{
		tree.Branch("beam", &beamTime, "beam/F");
		tree.Branch("sec", &sector, "sec/b");
		tree.Branch("cell", &cell, "cell/b");
		tree.Branch("size", &size, "size/b");
		tree.Branch("charge", &charge, "charge/B");
		tree.Branch("tot", &tot, "tot/F");
		tree.Branch("p", &momentum, "p/F");
		tree.Branch("e", &energy, "e/F");
		tree.Branch("mq", &matchQuality, "mq/F");
		tree.Branch("rich", &richQuality, "rich/F");
		tree.Branch("t", &time, "t/F");
		tree.Branch("tof", &tof, "tof/F");
		tree.Branch("pathMeta", &pathMeta, "pathMeta/F");
		tree.Branch("emcDist", &emcDistance, "emcDist/F");
	}

	// only the branches the tree has (trees without t, tof, pathMeta, emcDist: these stay 0)
	void read(TTree & tree)
	{
		auto address = [&](const char * name, void * value) {
			if (tree.GetBranch(name)) tree.SetBranchAddress(name, value);
		};
		address("beam", &beamTime);
		address("sec", &sector);
		address("cell", &cell);
		address("size", &size);
		address("charge", &charge);
		address("tot", &tot);
		address("p", &momentum);
		address("e", &energy);
		address("mq", &matchQuality);
		address("rich", &richQuality);
		address("t", &time);
		address("tof", &tof);
		address("pathMeta", &pathMeta);
		address("emcDist", &emcDistance);
	}
};
#endif
