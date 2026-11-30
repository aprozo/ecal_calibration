// Calibration fills from the photon trees: same-event and mixed-event photon pairs.
// keys: evsel=<HParticleEvtInfo bits>  vz=low,high      event selection and vertex range of the beam time
//       sim=0|1  t0= t1=                               simulation; beam-time axis [day]
//       beta=0|1                                       photon beta window from beta_windows.txt (0: |beta - 1| < 0.1)
//       cells=0|1  time=0|1  nonlin=0|1                which corrections are applied
//       cent=low,high                                  multiplicity classes of the cell fills
//       first=  n=                                     event range
//       depth=<fraction>                               simulation: cluster moved along the cell axis by fraction x shower depth
//       smear=<a>[,<E0>]                               extra Gaussian energy resolution: sigma/E = a (1 - E/E0) below E0 [MeV],
//                                                      or a / sqrt(E/GeV) without E0 (data resolution matched to the simulation)
#include "../common/PhotonTree.h"
#include "../common/CalibrationTools.h"
#include "TChain.h"
#include "TH2F.h"
#include "TH3F.h"
#include "TVector3.h"
#include "TLorentzVector.h"
#include "TObjArray.h"
#include "TObjString.h"
#include "TRandom3.h"
#include <deque>


// ---------------------------------------------------------------------------------------------------------------------
// photon

struct Photon {
	TLorentzVector momentum;
	Int_t cell;                  // leading cell id
	Double_t energy;
	Float_t beamTime;
	Char_t primary;              // simulation: from a primary pi0/eta
	Int_t nUsed;                 // cells used
	Int_t parentTrack;           // simulation: track of the parent pi0/eta
	Double_t softFraction;       // energy fraction of soft non-leading cells
};

// Shower-depth placement of simulated clusters. In the simulation geometry the cluster sits at the cell front face; the
// cells are non-projective (module tilt 29-31 deg) and the shower centroid lies 80-120 mm deep, so simulated opening angles
// come out too large. The data cell positions are aligned to tracks (already at the shower): no correction there.
// Point moved along the cell axis by fraction * t(E), t(E) = X0 (ln(E/Ec) + 0.5), X0 = 25.1 mm, Ec = 15 MeV (lead glass).
Double_t showerDepth(Double_t energy)
{
	if (energy <= 15.) return 0.;
	return 25.1 * (TMath::Log(energy / 15.) + 0.5);
}

// cell axis (module normal) per sector in the lab (mar19 simulation geometry; same modules in all beam times)
TVector3 ecalAxis(Int_t sector)
{
	const Double_t axis[6][3] = { { 0.0008918, 0.4885865, 0.8725154 },   { -0.4468865, 0.2451408, 0.8603482 }, { -0.4191897, -0.2369997, 0.8764202 },
	                              { -0.0029308, -0.4922998, 0.8704211 }, { 0.4482089, -0.2442534, 0.8599126 }, { 0.4346685, 0.2471383, 0.8660176 } };
	if (sector < 0 || sector > 5) return TVector3(0, 0, 0);
	return TVector3(axis[sector][0], axis[sector][1], axis[sector][2]);
}


// ---------------------------------------------------------------------------------------------------------------------
// histograms filled per photon pair, [kSame] and [kMixed]

const Int_t kSame  = 0;
const Int_t kMixed = 1;

class PairHistograms {
public:
	TH2F * cent[2];      // M vs multiplicity class
	TH2F * eta[2];       // both E > 250 MeV
	TH2F * etaClean[2];  // both E > 200 MeV, clusters of <= 2 cells
	TH3F * time[2];      // beam time x sector x M
	TH2F * cell[2];      // cell id x M (both photons enter)
	TH2F * sym[2];       // symmetric pairs: E x M
	TH2F * low[2];       // softer photon 100-200 MeV with a partner at 220-450 MeV
	TH2F * asym[2];      // harder photon above 1.5 x a partner at 180-450 MeV
	TH3F * energyBins[2];// (E_min bin, E_max bin) x M
	TH2F * pt[2];
	TH2F * angle[2];
	TH3F * angleSectors[2];// sector pair (6 * lower + higher sector) x opening angle x M
	TH2F * soft[2];      // M vs soft-cell energy fraction of the pair
	TH2F * size[2];      // M vs cells used (both photons)

	// simulation: both photons of the same primary pi0/eta
	TH3F * energyBinsTrue;
	TH2F * softTrue, * angleTrue, * ptTrue, * cellTrue;
	TH3F * angleSectorsTrue;

	// multiplicity classes of the cell, energy-scale and check fills
	Int_t centLow, centHigh;

	void book(Int_t nTimeBins, Double_t timeStart, Double_t timeEnd)
	{
		cell[kSame] = new TH2F("hSame", ";cell id;M_{#gamma#gamma} [MeV]", kCells, 0, kCells, 150, 0, 300);
		cell[kMixed] = (TH2F *) cell[kSame]->Clone("hMix");

		time[kSame] = new TH3F("hTimeSame", ";beam time [day];sector;M_{#gamma#gamma} [MeV]", nTimeBins, timeStart, timeEnd, 6, 0, 6, 75, 0, 300);
		time[kMixed] = (TH3F *) time[kSame]->Clone("hTimeMix");

		sym[kSame] = new TH2F("hSymSame", ";E_{#gamma} [MeV];M_{#gamma#gamma} [MeV]", 30, 0, 1200, 150, 0, 300);
		sym[kMixed] = (TH2F *) sym[kSame]->Clone("hSymMix");

		low[kSame] = new TH2F("hLowSame", ";E_{min} [MeV];M_{#gamma#gamma} [MeV]", 10, 100, 200, 150, 0, 300);
		low[kMixed] = (TH2F *) low[kSame]->Clone("hLowMix");

		asym[kSame] = new TH2F("hAsymSame", ";E_{max} [MeV];M_{#gamma#gamma} [MeV]", 30, 0, 1500, 150, 0, 300);
		asym[kMixed] = (TH2F *) asym[kSame]->Clone("hAsymMix");

		energyBins[kSame] = new TH3F("hEESame", ";E_{min} bin;E_{max} bin;M_{#gamma#gamma} [MeV]", kEnergyBins, 0, kEnergyBins, kEnergyBins, 0, kEnergyBins, 150, 0, 300);
		energyBins[kMixed] = (TH3F *) energyBins[kSame]->Clone("hEEMix");
		energyBinsTrue = (TH3F *) energyBins[kSame]->Clone("hEETrue");

		soft[kSame] = new TH2F("hSoftSame", ";soft-cell energy fraction of the pair;M_{#gamma#gamma} [MeV]", 20, 0, 0.4, 150, 0, 300);
		soft[kMixed] = (TH2F *) soft[kSame]->Clone("hSoftMix");
		softTrue = (TH2F *) soft[kSame]->Clone("hSoftTrue");

		angle[kSame] = new TH2F("hAngSame", ";opening angle [deg];M_{#gamma#gamma} [MeV]", 90, 0, 90, 150, 0, 300);
		angle[kMixed] = (TH2F *) angle[kSame]->Clone("hAngMix");
		angleTrue = (TH2F *) angle[kSame]->Clone("hAngTrue");
		angleSectors[kSame] = new TH3F("hAngSecSame", ";sector pair 6 s_{1} + s_{2};opening angle [deg];M_{#gamma#gamma} [MeV]", 36, 0, 36, 45, 0, 90, 150, 0, 300);
		angleSectors[kMixed] = (TH3F *) angleSectors[kSame]->Clone("hAngSecMix");
		angleSectorsTrue = (TH3F *) angleSectors[kSame]->Clone("hAngSecTrue");
		cellTrue = (TH2F *) cell[kSame]->Clone("hCellTrue");

		ptTrue = new TH2F("hPtTrue", ";p_{t} [MeV/c];M_{#gamma#gamma} [MeV]", 20, 0, 1000, 150, 0, 300);
		pt[kSame] = new TH2F("hPtSame", ";p_{t} [MeV/c];M_{#gamma#gamma} [MeV]", 20, 0, 1000, 150, 0, 300);
		pt[kMixed] = (TH2F *) pt[kSame]->Clone("hPtMix");

		cent[kSame] = new TH2F("hCentSame", ";centrality class;M_{#gamma#gamma} [MeV]", 10, 0, 10, 200, 0, 800);
		cent[kMixed] = (TH2F *) cent[kSame]->Clone("hCentMix");

		size[kSame] = new TH2F("hSizeSame", ";cells used (both photons);M_{#gamma#gamma} [MeV]", 10, 0, 10, 150, 0, 300);
		size[kMixed] = (TH2F *) size[kSame]->Clone("hSizeMix");

		eta[kSame] = new TH2F("hEtaSame", ";centrality class;M_{#gamma#gamma} [MeV]", 10, 0, 10, 200, 0, 1000);
		eta[kMixed] = (TH2F *) eta[kSame]->Clone("hEtaMix");

		etaClean[kSame] = new TH2F("hEtaCleanSame", ";centrality class;M_{#gamma#gamma} [MeV]", 10, 0, 10, 200, 0, 1000);
		etaClean[kMixed] = (TH2F *) etaClean[kSame]->Clone("hEtaCleanMix");
	}

	void fill(const Photon & first, const Photon & second, Double_t weight, Int_t type, Int_t centClass)
	{
		const Double_t openingAngle = first.momentum.Angle(second.momentum.Vect()) * TMath::RadToDeg();
		if (openingAngle < kOpeningAngleMin) return;

		const TLorentzVector pair = first.momentum + second.momentum;
		const Double_t mass = pair.M();

		cent[type]->Fill(centClass, mass, weight);
		if (first.energy > 250 && second.energy > 250) eta[type]->Fill(centClass, mass, weight);
		if (first.energy > 200 && second.energy > 200 && first.nUsed <= 2 && second.nUsed <= 2) etaClean[type]->Fill(centClass, mass, weight);
		if (mass > 300) return;

		time[type]->Fill(first.beamTime, first.cell / kCellsPerSector, mass, weight);
		time[type]->Fill(second.beamTime, second.cell / kCellsPerSector, mass, weight);

		// cell, energy-scale and check fills: multiplicity classes of the conf only
		if (centClass < centLow || centClass > centHigh) return;

		cell[type]->Fill(first.cell, mass, weight);
		cell[type]->Fill(second.cell, mass, weight);

		if (TMath::Abs(first.energy - second.energy) < 0.05 * (first.energy + second.energy)) sym[type]->Fill(0.5 * (first.energy + second.energy), mass, weight);

		const Double_t energyMin = TMath::Min(first.energy, second.energy), energyMax = TMath::Max(first.energy, second.energy);
		if (energyMin < 200 && energyMax > 220 && energyMax < 450) low[type]->Fill(energyMin, mass, weight);
		if (energyMin > 180 && energyMin < 450 && energyMax > 1.5 * energyMin) asym[type]->Fill(energyMax, mass, weight);

		const Bool_t truePair = type == kSame && first.primary && second.primary && first.parentTrack == second.parentTrack && first.parentTrack != 0;

		const Int_t minBin = binIndex(kEnergyEdges, kEnergyBins, energyMin), maxBin = binIndex(kEnergyEdges, kEnergyBins, energyMax);
		if (minBin >= 0 && maxBin >= 0) {
			energyBins[type]->Fill(minBin, maxBin, mass, weight);
			if (truePair) energyBinsTrue->Fill(minBin, maxBin, mass);
		}

		const Double_t softFraction = (first.softFraction * first.energy + second.softFraction * second.energy) / (first.energy + second.energy);
		pt[type]->Fill(pair.Pt(), mass, weight);
		angle[type]->Fill(openingAngle, mass, weight);
		const Int_t sectorLow = TMath::Min(first.cell, second.cell) / kCellsPerSector, sectorHigh = TMath::Max(first.cell, second.cell) / kCellsPerSector;
		angleSectors[type]->Fill(6 * sectorLow + sectorHigh, openingAngle, mass, weight);
		soft[type]->Fill(softFraction, mass, weight);
		size[type]->Fill(first.nUsed + second.nUsed, mass, weight);

		if (truePair) {
			softTrue->Fill(softFraction, mass);
			angleTrue->Fill(openingAngle, mass);
			angleSectorsTrue->Fill(6 * sectorLow + sectorHigh, openingAngle, mass);
			cellTrue->Fill(first.cell, mass);
			cellTrue->Fill(second.cell, mass);
			ptTrue->Fill(pair.Pt(), mass);
		}
	}
};


// ---------------------------------------------------------------------------------------------------------------------
// fill

// "low,high" -> two numbers
void parsePair(const TString & text, Double_t & low, Double_t & high)
{
	const Int_t comma = text.Index(",");
	low = TString(text(0, comma)).Atof();
	high = TString(text(comma + 1, text.Length())).Atof();
}

Int_t fillHistograms(TString input, TString outFile, TString corr, std::map<TString, TString> options)
{
	// options with defaults
	std::map<TString, TString> option;
	option["sim"] = "0";     option["t0"] = "0";       option["t1"] = "1";
	option["beta"] = "1";    option["cells"] = "1";    option["time"] = "1";      option["nonlin"] = "1";
	option["cent"] = "0,9";  option["first"] = "0";    option["n"] = "-1";
	option["evsel"] = "0x400";                         option["vz"] = "-90,0";    option["depth"] = "0";
	for (const std::pair<const TString, TString> & given : options) option[given.first] = given.second;

	const Bool_t sim = option["sim"].Atoi();
	const Bool_t useBeta = option["beta"].Atoi();
	const Double_t depthFraction = sim ? option["depth"].Atof() : 0;
	Double_t smearing = 0, smearingEnd = 0;
	if (option.count("smear")) {
		if (option["smear"].Contains(",")) parsePair(option["smear"], smearing, smearingEnd);
		else smearing = option["smear"].Atof();
	}
	TRandom3 random(4357);
	const Double_t timeStart = option["t0"].Atof(), timeEnd = option["t1"].Atof();
	const UInt_t eventSelection = strtoul(option["evsel"].Data(), nullptr, 0);
	Double_t vertexMin, vertexMax, centLow, centHigh;
	parsePair(option["vz"], vertexMin, vertexMax);
	parsePair(option["cent"], centLow, centHigh);

	// trees: a list file, or tree files separated by commas
	TChain chain("ev");
	if (input.EndsWith(".root")) {
		TObjArray * files = input.Tokenize(",");
		for (Int_t index = 0; index < files->GetEntries(); index++) chain.AddFile(((TObjString *) files->At(index))->GetString());
	} else {
		std::ifstream list(input.Data());
		std::string treeFile;
		while (list >> treeFile) chain.AddFile(treeFile.c_str());
	}
	EventRow row;
	if (row.read(chain) != sim) std::cerr << "fill: tree type does not match sim=" << sim << std::endl;

	Corrections corrections(corr, sim, option["cells"].Atoi(), option["time"].Atoi(), option["nonlin"].Atoi());

	// multiplicity classes: deciles of the TOF+RPC multiplicity, class 0 = highest (centrality.txt)
	std::vector<Double_t> centEdges;
	for (const std::vector<Double_t> & centRow : readTable(corr + (sim ? "/centrality_sim.txt" : "/centrality.txt"))) centEdges.push_back(centRow[1]);

	// beta windows (mean, sigma) per cell, energy bin and period: key ((cell * 100 + energy bin) * 100 + period)
	std::map<Long64_t, std::pair<Double_t, Double_t>> betaWindows;
	if (useBeta) {
		for (const std::vector<Double_t> & window : readTable(corr + (sim ? "/beta_windows_sim.txt" : "/beta_windows.txt"))) {
			if (window.size() < 6) continue;
			const Long64_t key = ((Long64_t) (kCellsPerSector * window[0] + window[1]) * 100 + (Long64_t) window[2]) * 100 + (Long64_t) window[3];
			betaWindows[key] = std::make_pair(window[4], window[5]);
		}
	}
	std::vector<Double_t> betaPeriods;
	for (const std::vector<Double_t> & periodRow : readTable(corr + "/beta_periods.txt")) betaPeriods.push_back(periodRow[0]);

	// histograms
	TFile * out = TFile::Open(outFile, "RECREATE");
	TH1::SetDefaultSumw2(kFALSE);
	const Int_t nTimeBins = TMath::Max(1, (Int_t) TMath::Nint((timeEnd - timeStart) / 0.02));   // 29 min bins
	TH1D * hEvents = new TH1D("hEvents", ";;events", 4, 0, 4);
	TH1D * hMult = new TH1D("hMult", ";TOF+RPC multiplicity;events", 400, 0, 400);
	TH1D * hVz = new TH1D("hVz", ";vertex z [mm];events", 200, -150, 50);
	TH1D * hFlags = new TH1D("hFlags", ";event selection bit;events", 20, 0, 20);
	TH2F * hEventsTime = new TH2F("hEvT", ";beam time [day];centrality class;events", nTimeBins, timeStart, timeEnd, 10, 0, 10);
	TH2F * hOccupancy = new TH2F("hOcc", ";cell id;beam time [day];photons E > 100 MeV", kCells, 0, kCells, nTimeBins, timeStart, timeEnd);
	TH2F * hOccupancyAll = new TH2F("hOccAll", ";cell id;E_{DST} [MeV];clusters (before photon cuts)", kCells, 0, kCells, 50, 0, 1000);
	TH2F * hMatch = new TH2F("hMq", ";E [MeV];match quality", 50, 0, 1000, 100, 0, 20);

	// beta vs cell, energy bin + period (up to 10 periods)
	TH3F * hBeta = new TH3F("hBeta", ";cell id;energy bin + 10*period;#beta", kCells, 0, kCells, 10 * kBetaEnergyBins, 0, 10 * kBetaEnergyBins, 120, 0.7, 1.3);

	PairHistograms pairs;
	pairs.centLow = (Int_t) centLow;
	pairs.centHigh = (Int_t) centHigh;
	pairs.book(nTimeBins, timeStart, timeEnd);

	// simulation response: E / E_true of primary photons
	TH2F * hResponse = new TH2F("hResp", ";E_{true} [MeV];E/E_{true}", 60, 0, 1200, 200, 0, 2);
	TH2F * hResponseCell = new TH2F("hRespCell", ";cell id;E/E_{true} (E_{true} 150-600 MeV)", kCells, 0, kCells, 200, 0, 2);

	// event mixing: the last kMixingDepth events with photons per event class
	std::map<Long64_t, std::deque<std::vector<Photon>>> mixingPools;
	std::vector<Photon> photons;

	const Long64_t firstEvent = option["first"].Atoll();
	Long64_t lastEvent = chain.GetEntries();
	if (option["n"].Atoll() > 0) lastEvent = TMath::Min(lastEvent, firstEvent + option["n"].Atoll());

	for (Long64_t entry = firstEvent; entry < lastEvent; entry++) {
		chain.GetEntry(entry);

		// event selection
		hEvents->Fill(0);
		for (Int_t bit = 0; bit < 20; bit++) {
			if (row.flags & (1u << bit)) hFlags->Fill(bit);
		}
		if (!sim && (row.flags & eventSelection) != eventSelection) continue;
		hVz->Fill(row.vertexZ);
		if (row.vertexZ < vertexMin || row.vertexZ > vertexMax) continue;
		hEvents->Fill(1);
		hMult->Fill(row.multiplicity);

		Int_t centClass = 9;
		if (centEdges.empty()) centClass = 1;
		for (size_t centBin = 0; centBin < centEdges.size(); centBin++) {
			if (row.multiplicity >= centEdges[centBin]) {
				centClass = centBin;
				break;
			}
		}
		const Double_t beamTime = sim ? timeStart : row.beamTime;   // beam-time axis of the histograms
		hEventsTime->Fill(beamTime, centClass);
		hEvents->Fill(2);

		// beta-window period of the event
		Int_t period = 0;
		while (period < (Int_t) betaPeriods.size() && row.beamTime >= betaPeriods[period]) period++;
		if (sim) period = 0;

		// photons
		photons.clear();
		for (Int_t cluster = 0; cluster < row.nClusters; cluster++) {
			const Int_t cell = kCellsPerSector * row.sector[cluster] + row.cell[cluster];
			hOccupancyAll->Fill(cell, row.energy[cluster]);

			Photon photon;
			const Int_t firstCell = row.firstCell[cluster];
			Double_t energy = corrections.energy(row.sector[cluster], row.clusterCells(cluster), row.cellPosition + firstCell, row.cellEnergy + firstCell,
			                                           row.cellToT + firstCell, row.beamTime, photon.nUsed, photon.softFraction);
			if (energy < 0) continue;   // a cell without usable calibration at this time (own ToT base)
			if (smearing > 0) {
				const Double_t relative = smearingEnd > 0 ? smearing * TMath::Max(0., 1 - energy / smearingEnd) : smearing / TMath::Sqrt(TMath::Max(energy, 10.) / 1000);
				energy *= 1 + random.Gaus(0, relative);
			}

			if (row.matchQuality[cluster] < 99) hMatch->Fill(energy, row.matchQuality[cluster]);
			if (row.matchQuality[cluster] < kMatchQualityCut) continue;

			const Int_t betaBin = binIndex(kBetaEnergyEdges, kBetaEnergyBins, energy);
			if (energy > 50 && betaBin >= 0 && period < 10) hBeta->Fill(cell, betaBin + kBetaEnergyBins * period, row.beta[cluster]);
			if (useBeta) {
				std::map<Long64_t, std::pair<Double_t, Double_t>>::iterator window = betaWindows.find(((Long64_t) cell * 100 + betaBin) * 100 + period);
				if (window == betaWindows.end()) continue;
				if (TMath::Abs(row.beta[cluster] - window->second.first) > 2 * window->second.second) continue;
			} else if (TMath::Abs(row.beta[cluster] - 1) > 0.1) continue;

			if (sim && row.primary[cluster] && row.trueEnergy[cluster] > 50) {
				hResponse->Fill(row.trueEnergy[cluster], energy / row.trueEnergy[cluster]);
				if (row.trueEnergy[cluster] > 150 && row.trueEnergy[cluster] < 600) hResponseCell->Fill(cell, energy / row.trueEnergy[cluster]);
			}

			if (energy < kPhotonEnergyMin) continue;
			hOccupancy->Fill(cell, beamTime);

			TVector3 direction(row.positionX[cluster], row.positionY[cluster], row.positionZ[cluster]);
			if (depthFraction != 0) direction += depthFraction * showerDepth(energy) * ecalAxis(row.sector[cluster]);
			direction.SetMag(energy);

			photon.momentum = TLorentzVector(direction, energy);
			photon.cell = cell;
			photon.energy = energy;
			photon.beamTime = beamTime;
			photon.primary = sim ? row.primary[cluster] : (Char_t) 0;
			photon.parentTrack = sim ? row.parentTrack[cluster] : 0;
			photons.push_back(photon);
		}

		// same-event pairs
		for (size_t first = 0; first + 1 < photons.size(); first++) {
			for (size_t second = first + 1; second < photons.size(); second++) pairs.fill(photons[first], photons[second], 1, kSame, centClass);
		}

		// mixed pairs with the earlier events of the same class (multiplicity class, vertex bin, photon multiplicity).
		// Weight (n - 1) / (2 P) (n photons in the event, P in the pool): the mixed sample then has the class composition
		// of the same-event pairs.
		if (photons.empty()) continue;
		const Int_t vertexBin = TMath::Min(9, TMath::Max(0, (Int_t) (10 * (row.vertexZ - vertexMin) / (vertexMax - vertexMin))));
		const Long64_t eventClass = 1000 * centClass + 100 * vertexBin + TMath::Min((Int_t) photons.size(), 20);
		std::deque<std::vector<Photon>> & pool = mixingPools[eventClass];

		size_t poolPhotons = 0;
		for (const std::vector<Photon> & poolEvent : pool) poolPhotons += poolEvent.size();

		if (poolPhotons > 0 && photons.size() > 1) {
			const Double_t weight = 0.5 * (photons.size() - 1.) / poolPhotons;
			for (const std::vector<Photon> & poolEvent : pool) {
				for (const Photon & photon : photons) {
					for (const Photon & poolPhoton : poolEvent) pairs.fill(photon, poolPhoton, weight, kMixed, centClass);
				}
			}
		}

		pool.push_back(photons);
		if ((Int_t) pool.size() > kMixingDepth) pool.pop_front();
	}

	out->Write();
	out->Close();
	return 0;
}
