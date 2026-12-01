#ifndef ECAL_CALIBRATION_TOOLS_H
#define ECAL_CALIBRATION_TOOLS_H
// Shared parts of the calibration program: constants, text tables, the photon energy from the correction tables and
// the pi0 peak fits. Beam-time settings are in beamtimes/<bt>.conf.
#include "TFile.h"
#include "TH1D.h"
#include "TF1.h"
#include "TFitResult.h"
#include "TString.h"
#include "TMath.h"
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>


// ---------------------------------------------------------------------------------------------------------------------
// constants

// ECAL: 6 sectors x 163 cells, cell id = 163*sector + position (hydra HEmcCalPar mounting position 0..162)
const Int_t kCellsPerSector = 163;
const Int_t kCells = 978;
const Int_t kRows = 15;                                   // rows (polar angle), inner row first
const Int_t kRowLength[kRows] = { 5, 5, 7, 7, 9, 9, 9, 11, 11, 13, 13, 15, 15, 17, 17 };

const Double_t kMassPi0 = 134.977;                        // [MeV]

// photon selection
const Double_t kMatchQualityCut = 5;                      // EMC match quality to the closest charged candidate
const Double_t kPhotonEnergyMin = 100;                    // [MeV]
const Double_t kOpeningAngleMin = 8;                      // [deg]

// (E_min, E_max) bins of the energy-scale tie [MeV]
const Int_t kEnergyBins = 9;
const Double_t kEnergyEdges[kEnergyBins + 1] = { 100, 150, 200, 250, 300, 400, 500, 650, 850, 1300 };

// energy bins of the beta windows [MeV]
const Int_t kBetaEnergyBins = 8;
const Double_t kBetaEnergyEdges[kBetaEnergyBins + 1] = { 0, 100, 150, 200, 300, 400, 550, 800, 5000 };

// event mixing: events per pool
const Int_t kMixingDepth = 5;


// ---------------------------------------------------------------------------------------------------------------------
// text tables and small helpers

typedef std::vector<std::vector<Double_t>> Table;

// numbers of the non-comment lines of a text file (after the line containing startAfter, if given); empty if the file is missing
Table readTable(const TString & fileName, const char * startAfter = nullptr)
{
	Table rows;
	std::ifstream file(fileName.Data());
	std::string line;
	Bool_t inTable = startAfter == nullptr;

	while (std::getline(file, line)) {
		if (!inTable) {
			inTable = line.find(startAfter) != std::string::npos;
			continue;
		}
		if (line.empty() || line[0] == '#') continue;

		std::istringstream columns(line);
		std::vector<Double_t> row;
		Double_t value;
		while (columns >> value) row.push_back(value);
		if (!row.empty()) rows.push_back(row);
	}
	return rows;
}

// per-cell table "sector position value ...": positive values into values[cell id], other cells stay
void readCellValues(const TString & fileName, Double_t * values)
{
	for (const std::vector<Double_t> & row : readTable(fileName)) {
		if (row.size() >= 3 && row[2] > 0) values[(Int_t) (kCellsPerSector * row[0] + row[1])] = row[2];
	}
}

// (x, y) table, linear interpolation, constant outside; 1 if empty
class Curve {
public:
	std::vector<Double_t> xValues, yValues;

	void read(const TString & fileName)
	{
		for (const std::vector<Double_t> & row : readTable(fileName)) {
			if (row.size() < 2) continue;
			xValues.push_back(row[0]);
			yValues.push_back(row[1]);
		}
	}

	Double_t value(Double_t xValue) const
	{
		if (xValues.empty()) return 1;
		if (xValue <= xValues.front()) return yValues.front();
		if (xValue >= xValues.back()) return yValues.back();

		size_t point = 1;
		while (xValues[point] < xValue) point++;
		return yValues[point - 1] + (yValues[point] - yValues[point - 1]) * (xValue - xValues[point - 1]) / (xValues[point] - xValues[point - 1]);
	}
};

Int_t rowOfPosition(Int_t position)
{
	Int_t row = 0, first = 0;
	while (row < kRows && position >= first + kRowLength[row]) {
		first += kRowLength[row];
		row++;
	}
	return row;
}

// index of the bin of value in edges[0..nBins], -1 outside
Int_t binIndex(const Double_t * edges, Int_t nBins, Double_t value)
{
	if (value < edges[0] || value >= edges[nBins]) return -1;
	Int_t bin = 0;
	while (value >= edges[bin + 1]) bin++;
	return bin;
}

// geometric centre of an energy bin of the tie (upper edge at most 1000 MeV)
Double_t binEnergy(Int_t bin)
{
	return TMath::Sqrt(kEnergyEdges[bin] * TMath::Min(kEnergyEdges[bin + 1], 1000.));
}

Double_t median(std::vector<Double_t> values)
{
	if (values.empty()) return 0;
	std::sort(values.begin(), values.end());
	return values[values.size() / 2];
}

// first number of a one-value table written by the scripts (conf values); stops the program if it is missing
Double_t requiredValue(const TString & fileName)
{
	const Table rows = readTable(fileName);
	if (rows.empty()) {
		std::cerr << "missing " << fileName << " (written from the conf by pair_histograms/run.sh)" << std::endl;
		exit(2);
	}
	return rows[0][0];
}

// object from a fill; stops the program if it is missing
TObject * getObject(TFile * file, const char * name)
{
	TObject * object = file ? file->Get(name) : nullptr;
	if (!object) {
		std::cerr << "fit: no " << name << std::endl;
		exit(2);
	}
	return object;
}


// ---------------------------------------------------------------------------------------------------------------------
// Correction tables (text files in one directory) and the photon energy built from them. A missing file = no correction.
//   data: E = f(E0) * E0,  E0 = g(sector, t) * sum_k c(cell_k) * E_cell(k)
//         E_cell = DST cell energy, or with an own ToT base (tot_base.txt): p0 + exp(p1 + p2*ToT)
//   sim : E = r(E1) * E1,  E1 = sum_k E_DST(cell_k) / s(cell_k)

// cell curve of the own ToT base in one gain period [timeStart, timeEnd); parameter[2] = 0: no usable calibration then
struct GainPeriod {
	Double_t timeStart, timeEnd, parameter[3];
};

// sector scale in one beam-time bin
struct TimeBin {
	Int_t sector;
	Double_t timeStart, timeEnd, scale;
};

class Corrections {
public:
	Bool_t sim = kFALSE;
	Double_t cellFactor[kCells];          // data: pi0-peak factor per cell
	Double_t simScale[kCells];            // simulation: E_DST / E_true per cell
	std::vector<TimeBin> timeBins;        // sector scale vs beam time
	Curve nonlinearity;                   // data: f(E)
	Curve simResponse;                    // simulation: r(E)
	Double_t cellThreshold = 0;           // non-leading cells below this energy [MeV] are dropped (cell_threshold.txt)
	Double_t lowCellAlpha = 0;            // non-leading data cells < 150 MeV: E*(1 - alpha*(1 - E/150)) (low_cell_alpha.txt, data only)

	// own ToT base (mar19): tot_base.txt (HEmcCalPar ASCII), tot_base_periods.txt (gain periods)
	Bool_t hasBase = kFALSE;
	Double_t totBase[kCells][3];
	std::map<Int_t, std::vector<GainPeriod>> gainPeriods;

	Corrections(const TString & directory, Bool_t isSim, Bool_t useCells = kTRUE, Bool_t useTime = kTRUE, Bool_t useNonlinearity = kTRUE)
	{
		sim = isSim;
		for (Int_t cell = 0; cell < kCells; cell++) {
			cellFactor[cell] = 1;
			simScale[cell] = 1;
			for (Int_t index = 0; index < 3; index++) totBase[cell][index] = 0;
		}

		cellThreshold = requiredValue(directory + "/cell_threshold.txt");

		if (sim) {
			readCellValues(directory + "/sim_cell_scale.txt", simScale);
			simResponse.read(directory + "/sim_response.txt");
			return;
		}

		readToTBase(directory);

		lowCellAlpha = requiredValue(directory + "/low_cell_alpha.txt");

		if (useCells) readCellValues(directory + "/pi0_cell_factors.txt", cellFactor);

		if (useTime) {
			for (const std::vector<Double_t> & row : readTable(directory + "/time_dependence_sector.txt")) {
				if (row.size() < 4) continue;
				TimeBin bin = { (Int_t) row[0], row[1], row[2], row[3] };
				timeBins.push_back(bin);
			}
		}

		// non-linearity tied to the simulation
		if (useNonlinearity) nonlinearity.read(directory + "/nonlinearity.txt");
	}

	void readToTBase(const TString & directory)
	{
		// HEmcCalPar ASCII: sector position TdcSlope TdcOffset AdcPar0 AdcPar1 AdcPar2 ...
		for (const std::vector<Double_t> & row : readTable(directory + "/tot_base.txt", "[EmcCalPar]")) {
			if (row.size() < 7) continue;
			const Int_t cell = (Int_t) row[0] * kCellsPerSector + (Int_t) row[1];
			totBase[cell][0] = row[4];
			totBase[cell][1] = row[5];
			totBase[cell][2] = row[6] * row[2];
			hasBase = kTRUE;
		}
		if (!hasBase) return;

		for (const std::vector<Double_t> & row : readTable(directory + "/tot_base_periods.txt")) {
			if (row.size() < 7) continue;
			GainPeriod period = { row[2], row[3], { row[4], row[5], row[6] } };
			gainPeriods[(Int_t) (kCellsPerSector * row[0] + row[1])].push_back(period);
		}
	}

	Double_t sectorScale(Int_t sector, Double_t beamTime) const
	{
		for (const TimeBin & bin : timeBins) {
			if (bin.sector == sector && beamTime >= bin.timeStart && beamTime < bin.timeEnd) return bin.scale;
		}
		return 1;
	}

	// data cell energy from the own ToT base; < -1e5: no usable calibration of the cell at this beam time
	Double_t baseEnergy(Int_t cell, Double_t tot, Double_t beamTime) const
	{
		std::map<Int_t, std::vector<GainPeriod>>::const_iterator found = gainPeriods.find(cell);
		if (found != gainPeriods.end()) {
			for (const GainPeriod & period : found->second) {
				if (beamTime < period.timeStart || beamTime >= period.timeEnd) continue;
				if (period.parameter[2] <= 0) return -1e6;
				return period.parameter[0] + TMath::Exp(period.parameter[1] + period.parameter[2] * tot);
			}
		}
		return totBase[cell][0] + TMath::Exp(totBase[cell][1] + totBase[cell][2] * tot);
	}

	// Cluster energy from its cells (positions, DST energies, ToT; first = leading cell), at the beam time.
	// nUsed: cells used; softFraction: energy fraction of the non-leading cells below 150 MeV.
	// Returns -1 if a cell has no usable calibration then (own ToT base).
	Double_t energy(Int_t sector, Int_t nCells, const UChar_t * positions, const Float_t * dstEnergies, const Float_t * tots, Double_t beamTime,
	                Int_t & nUsed, Double_t & softFraction) const
	{
		Double_t sum = 0, soft = 0;
		nUsed = 0;

		for (Int_t index = 0; index < nCells; index++) {
			const Int_t cell = kCellsPerSector * sector + positions[index];
			Double_t cellEnergy;

			if (sim) {
				cellEnergy = dstEnergies[index] / simScale[cell];
			} else {
				if (hasBase) cellEnergy = baseEnergy(cell, tots[index], beamTime);
				else cellEnergy = dstEnergies[index];
				if (cellEnergy < -1e5) return -1;

				if (index > 0 && lowCellAlpha > 0 && cellEnergy < 150) cellEnergy *= 1 - lowCellAlpha * (1 - cellEnergy / 150);
				cellEnergy *= cellFactor[cell];
			}

			if (index > 0 && cellEnergy < cellThreshold) continue;
			sum += cellEnergy;
			nUsed++;
			if (index > 0 && cellEnergy < 150) soft += cellEnergy;
		}
		softFraction = sum > 0 ? soft / sum : 0;

		if (sim) return sum * simResponse.value(sum);

		sum *= sectorScale(sector, beamTime);
		return sum * nonlinearity.value(sum);
	}
};


// ---------------------------------------------------------------------------------------------------------------------
// pi0 peak fits

struct Peak {
	Double_t mean = 0, meanError = 0;       // peak position and its error [MeV]
	Double_t sigma = 0, sigmaError = 0;     // width and its error [MeV]
	Double_t signalToBackground = 0;        // in +-2 sigma
	Bool_t ok = kFALSE;
};

// pi0 peak in (same - normalised mixed): Gaussian + pol1 in 70-210 MeV, mixed normalised in the 220-290 MeV sideband.
// same, mixed: mass spectra (not modified); rebin: bins merged before the fit
Peak fitPi0(const TH1D * same, const TH1D * mixed, Int_t rebin)
{
	const Double_t fitLow = 70, fitHigh = 210;
	Peak peak;

	TH1D * signal = (TH1D *) same->Clone("fitPi0_signal");
	signal->SetDirectory(0);
	TH1D * background = (TH1D *) mixed->Clone("fitPi0_background");
	background->SetDirectory(0);
	if (signal->GetSumw2N() == 0) signal->Sumw2();
	if (background->GetSumw2N() == 0) background->Sumw2();
	if (rebin > 1) {
		signal->Rebin(rebin);
		background->Rebin(rebin);
	}

	// mixed normalised in the sideband (at least 200 same-event pairs there)
	const Int_t sideFirst = signal->FindBin(220.1), sideLast = signal->FindBin(289.9);
	const Double_t sameSide = signal->Integral(sideFirst, sideLast), mixedSide = background->Integral(sideFirst, sideLast);
	if (mixedSide <= 0 || sameSide < 200) {
		delete signal;
		delete background;
		return peak;
	}
	background->Scale(sameSide / mixedSide);
	signal->Add(background, -1);

	// start values: maximum in 110-170 MeV above the level at the edges of the fit range
	const Double_t level = 0.5 * (signal->GetBinContent(signal->FindBin(fitLow + 5)) + signal->GetBinContent(signal->FindBin(fitHigh - 5)));
	Int_t maxBin = signal->FindBin(110.);
	for (Int_t bin = maxBin; bin <= signal->FindBin(170.); bin++) {
		if (signal->GetBinContent(bin) > signal->GetBinContent(maxBin)) maxBin = bin;
	}
	const Double_t startAmplitude = signal->GetBinContent(maxBin) - level;

	if (startAmplitude > 0) {
		TF1 function("fitPi0_function", "gaus(0)+pol1(3)", fitLow, fitHigh);
		function.SetParameters(startAmplitude, signal->GetBinCenter(maxBin), 14, level, 0);
		Double_t steps[5] = { 0.1 * startAmplitude, 1, 1, 0.1 * TMath::Abs(level) + 1e-3, 1e-3 };
		function.SetParErrors(steps);
		function.SetParLimits(0, 0, 5 * startAmplitude);
		function.SetParLimits(1, 95, 185);
		function.SetParLimits(2, 5, 35);
		TFitResultPtr result = signal->Fit(&function, "QNRS0");

		const Double_t amplitude = function.GetParameter(0);
		peak.mean = function.GetParameter(1);
		peak.meanError = function.GetParError(1);
		peak.sigma = function.GetParameter(2);
		peak.sigmaError = function.GetParError(2);

		const Double_t pairsInPeak = amplitude * peak.sigma * TMath::Sqrt(TMath::TwoPi()) / signal->GetBinWidth(1);
		const Int_t peakFirst = signal->FindBin(peak.mean - 2 * peak.sigma), peakLast = signal->FindBin(peak.mean + 2 * peak.sigma);
		const Double_t backgroundInPeak = background->Integral(peakFirst, peakLast);
		peak.signalToBackground = backgroundInPeak > 0 ? 0.954 * pairsInPeak / backgroundInPeak : 0;

		peak.ok = result.Get() && result->IsValid();
		peak.ok = peak.ok && peak.meanError > 0 && peak.meanError < 3;
		peak.ok = peak.ok && peak.mean > 100 && peak.mean < 180;
		peak.ok = peak.ok && peak.sigma > 5.5 && peak.sigma < 34;
		peak.ok = peak.ok && amplitude > 4 * function.GetParError(0);
	}

	delete signal;
	delete background;
	return peak;
}

// Gaussian core of a simulated true-pair spectrum (4 passes, +-1.5 sigma, at least +-12 MeV)
Peak fitTrueCore(TH1D * histogram)
{
	Peak peak;
	if (histogram->Integral() < 50) return peak;

	histogram->GetXaxis()->SetRangeUser(110, 165);
	Double_t mean = histogram->GetMean(), sigma = 12;
	histogram->GetXaxis()->SetRange();

	TF1 function("fitTrueCore_function", "gaus", 60, 240);
	function.SetParLimits(2, 5, 25);
	for (Int_t pass = 0; pass < 4; pass++) {
		const Double_t width = TMath::Max(1.5 * sigma, 12.);
		function.SetParameters(histogram->GetBinContent(histogram->FindBin(mean)), mean, sigma);
		function.SetParLimits(1, mean - width, mean + width);
		histogram->Fit(&function, "QN0", "", mean - width, mean + width);
		mean = function.GetParameter(1);
		sigma = TMath::Abs(function.GetParameter(2));
	}

	peak.mean = mean;
	peak.meanError = function.GetParError(1);
	peak.sigma = sigma;
	peak.ok = peak.meanError > 0 && mean > 110 && mean < 170;
	return peak;
}
#endif
