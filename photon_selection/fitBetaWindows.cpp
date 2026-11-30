// Photon beta windows from a fill without a beta cut (usage: analysis.cc).
#include "../common/CalibrationTools.h"
#include "TH3F.h"


// ---------------------------------------------------------------------------------------------------------------------
// Photon beta windows per cell x energy bin x beam-time period. Window: |beta - mean| < 2 sigma. A cell without its own
// peak in an energy bin takes its energy-integrated window, else the window of its sector in that energy bin.

// photon peak on the slow-hadron background: maximum searched in 0.95-1.12, Gaussian + line around it (3 passes);
// mean and sigma are changed only if a peak is found (at least 200 entries)
Bool_t betaPeak(TH1D * histogram, Double_t & mean, Double_t & sigma)
{
	if (histogram->Integral(histogram->FindBin(0.95), histogram->FindBin(1.12)) < 200) return kFALSE;

	Int_t maxBin = histogram->FindBin(0.95);
	for (Int_t bin = maxBin; bin <= histogram->FindBin(1.12); bin++) {
		if (histogram->GetBinContent(bin) > histogram->GetBinContent(maxBin)) maxBin = bin;
	}
	Double_t peakMean = histogram->GetBinCenter(maxBin), peakSigma = 0.04;

	TF1 function("betaPeak_function", "gaus(0)+pol1(3)", 0.7, 1.3);
	for (Int_t pass = 0; pass < 3; pass++) {
		const Double_t low = TMath::Max(0.71, peakMean - 2 * peakSigma), high = TMath::Min(1.29, peakMean + 2.5 * peakSigma);
		const Double_t levelLow = histogram->GetBinContent(histogram->FindBin(low)), levelHigh = histogram->GetBinContent(histogram->FindBin(high));
		const Double_t slope = (levelHigh - levelLow) / (high - low);
		function.SetParameters(TMath::Max(1., histogram->GetBinContent(histogram->FindBin(peakMean)) - levelLow), peakMean, peakSigma, levelLow - slope * low, slope);
		function.SetParLimits(0, 0, 10 * histogram->GetMaximum());
		function.SetParLimits(1, 0.9, 1.15);
		function.SetParLimits(2, 0.01, 0.1);

		TFitResultPtr result = histogram->Fit(&function, "QNS", "", low, high);
		if (!(result.Get() && result->IsValid())) return kFALSE;
		peakMean = function.GetParameter(1);
		peakSigma = function.GetParameter(2);
	}

	if (peakMean < 0.92 || peakMean > 1.13 || peakSigma > 0.095) return kFALSE;
	if (function.GetParameter(0) < 3 * function.GetParError(0)) return kFALSE;
	mean = peakMean;
	sigma = peakSigma;
	return kTRUE;
}

Int_t fitBetaWindows(TString fillFile, TString corr, Bool_t sim)
{
	TFile * fill = TFile::Open(fillFile);
	TH3F * hBeta = (TH3F *) getObject(fill, "hBeta");
	const Int_t nPeriods = hBeta->GetNbinsY() / kBetaEnergyBins;

	std::ofstream out((corr + (sim ? "/beta_windows_sim.txt" : "/beta_windows.txt")).Data());
	out << "# photon beta window: |beta - mean| < 2 sigma; energy bins [MeV]: 0-100-150-200-300-400-550-800-inf; period: beta_periods.txt\n"
	       "# sector position ebin period mean sigma status (0: own fit, 1: energy-integrated fit of the cell and period, 2: sector window of the period)\n";
	Int_t nOwn = 0, nIntegrated = 0, nSector = 0, nEmpty = 0;

	for (Int_t period = 0; period < nPeriods; period++) {
		const Int_t firstY = period * kBetaEnergyBins + 1, lastY = (period + 1) * kBetaEnergyBins;
		if (hBeta->Integral(1, kCells, firstY, lastY, 1, hBeta->GetNbinsZ()) <= 0) continue;   // period without data

		// sector windows per energy bin (fallback)
		Double_t sectorMean[6][kBetaEnergyBins], sectorSigma[6][kBetaEnergyBins];
		Bool_t sectorOk[6][kBetaEnergyBins];
		for (Int_t sector = 0; sector < 6; sector++) {
			const Int_t firstCell = sector * kCellsPerSector + 1, lastCell = (sector + 1) * kCellsPerSector;
			TH1D * allEnergies = hBeta->ProjectionZ("betaSectorAll", firstCell, lastCell, firstY, lastY);
			Double_t mean = 1, sigma = 0.05;
			const Bool_t integratedOk = betaPeak(allEnergies, mean, sigma);
			delete allEnergies;

			for (Int_t energyBin = 0; energyBin < kBetaEnergyBins; energyBin++) {
				TH1D * histogram = hBeta->ProjectionZ("betaSector", firstCell, lastCell, firstY + energyBin, firstY + energyBin);
				sectorMean[sector][energyBin] = mean;
				sectorSigma[sector][energyBin] = sigma;
				sectorOk[sector][energyBin] = betaPeak(histogram, sectorMean[sector][energyBin], sectorSigma[sector][energyBin]) || integratedOk;
				delete histogram;
			}
		}

		// cells
		for (Int_t id = 0; id < kCells; id++) {
			const Int_t sector = id / kCellsPerSector, position = id % kCellsPerSector;
			TH1D * allEnergies = hBeta->ProjectionZ("betaCellAll", id + 1, id + 1, firstY, lastY);
			const Double_t entries = allEnergies->Integral();
			Double_t cellMean = 0, cellSigma = 0;
			const Bool_t integratedOk = betaPeak(allEnergies, cellMean, cellSigma);
			delete allEnergies;
			if (entries < 20) {   // no photons from this cell in the period
				nEmpty++;
				continue;
			}

			for (Int_t energyBin = 0; energyBin < kBetaEnergyBins; energyBin++) {
				Double_t mean = cellMean, sigma = cellSigma;
				Int_t status = 1;
				TH1D * histogram = hBeta->ProjectionZ("betaCell", id + 1, id + 1, firstY + energyBin, firstY + energyBin);
				if (betaPeak(histogram, mean, sigma)) {
					status = 0;
					nOwn++;
				} else if (integratedOk) {
					nIntegrated++;
				} else if (sectorOk[sector][energyBin]) {
					mean = sectorMean[sector][energyBin];
					sigma = sectorSigma[sector][energyBin];
					status = 2;
					nSector++;
				} else status = -1;
				delete histogram;

				if (status >= 0) out << Form("%d %d %d %d %.5f %.5f %d\n", sector, position, energyBin, period, mean, sigma, status);
			}
		}
	}

	std::cout << Form("beta: %d own fits, %d energy-integrated, %d sector windows; %d (cell, period) without photons", nOwn, nIntegrated, nSector, nEmpty) << std::endl;
	return 0;
}
