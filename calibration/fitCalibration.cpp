// Fit steps of the calibration: each reads a fill and writes one table of the corr dir (usage: analysis.cc).
#include "../common/CalibrationTools.h"
#include "TSystem.h"
#include "TH2D.h"
#include "TH2F.h"
#include "TH3F.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TMatrixDSym.h"
#include "TVectorD.h"
#include "TDecompChol.h"


// ---------------------------------------------------------------------------------------------------------------------
// Gain periods of an own ToT base (mar19 lepton calibration).
// Input tot_base_periods_orig.txt: sector position t0 t1 a0 a1 a2 (cell curve in [t0, t1)). Windows with a2 = 0 have no
// usable lepton ToT calibration: status 4, photons with the cell are not used there; they are listed.

Int_t gainPeriods(TString corr)
{
	if (gSystem->AccessPathName(corr + "/tot_base_periods_orig.txt")) {
		std::cout << "gainperiods: no tot_base_periods_orig.txt" << std::endl;
		return 1;
	}

	std::ofstream out((corr + "/tot_base_periods.txt").Data());
	out << "# gain periods of the own ToT base: cell curve in [t0, t1)\n"
	       "# sector position t0 t1 a0 a1 a2 status   status: 0 own curve, 4 excluded (no usable lepton ToT calibration in the window)\n";
	std::ofstream excluded((corr + "/gain_period_exclusions.txt").Data());
	excluded << "# INFORMATION: cell windows excluded (photons with the cell dropped there): lepton ToT calibration\n"
	            "# unusable (a2 = 0 in the gain-period table of the lepton fit)\n# sector position t0 t1\n";

	Int_t nOwn = 0, nExcluded = 0;
	Double_t cellDays = 0;
	for (const std::vector<Double_t> & row : readTable(corr + "/tot_base_periods_orig.txt")) {
		if (row.size() < 7) continue;

		const Bool_t bad = row[6] <= 0;
		if (bad) {
			excluded << Form("%d %d %.4f %.4f\n", (Int_t) row[0], (Int_t) row[1], row[2], row[3]);
			cellDays += row[3] - row[2];
			nExcluded++;
		} else nOwn++;
		out << Form("%d %d %.4f %.4f %.8g %.8g %.8g %d\n", (Int_t) row[0], (Int_t) row[1], row[2], row[3], row[4], row[5], row[6], bad ? 4 : 0);
	}

	std::cout << Form("gainperiods: %d windows with their own curve, %d excluded (%.1f cell-days)", nOwn, nExcluded, cellDays) << std::endl;
	return 0;
}


// ---------------------------------------------------------------------------------------------------------------------
// Multiplicity classes: deciles of the TOF+RPC hit multiplicity of the selected events.

Int_t fitCentrality(TString fillFile, TString corr, Bool_t sim)
{
	TFile * fill = TFile::Open(fillFile);
	TH1D * hMult = (TH1D *) getObject(fill, "hMult");
	const Double_t total = hMult->Integral(1, hMult->GetNbinsX());

	std::ofstream out((corr + (sim ? "/centrality_sim.txt" : "/centrality.txt")).Data());
	out << "# multiplicity classes: deciles of the TOF+RPC hit multiplicity (getSumTofMultCut + getSumRpcMultHitCut) of the selected events\n"
	       "# class  lowest multiplicity of the class  (class 0 = highest multiplicity; fractions of the selected PT3 events, not of the cross section)\n";

	// from the highest multiplicity down: a new class every 10 % of the events
	Double_t sum = 0;
	Int_t centClass = 0;
	for (Int_t bin = hMult->GetNbinsX(); bin >= 1 && centClass < 9; bin--) {
		sum += hMult->GetBinContent(bin);
		if (sum >= (centClass + 1) * 0.1 * total) {
			out << Form("%d %.0f\n", centClass, hMult->GetBinLowEdge(bin));
			centClass++;
		}
	}
	out << "9 0\n";

	std::cout << Form("centrality: %.0f events, mean multiplicity %.1f", total, hMult->GetMean()) << std::endl;
	return 0;
}


// ---------------------------------------------------------------------------------------------------------------------
// Cells with an unusual photon occupancy (information only, not applied).
// Reference: median of the same row over the sectors with data (occupancy depends on the polar angle).
// status 2: dead (< 0.2 x row median of clusters > 100 MeV), 3: hot (> 3 x row median).

Int_t fitCellStatus(TString fillFile, TString corr)
{
	TFile * fill = TFile::Open(fillFile);
	TH2F * hOccupancyAll = (TH2F *) getObject(fill, "hOccAll");
	TH1D * occupancy = hOccupancyAll->ProjectionX("occupancy", hOccupancyAll->GetYaxis()->FindBin(100.), hOccupancyAll->GetNbinsY());

	// sectors without data (not equipped) do not enter the reference and are not listed
	Double_t sectorSum[6] = { 0, 0, 0, 0, 0, 0 };
	for (Int_t id = 0; id < kCells; id++) sectorSum[id / kCellsPerSector] += occupancy->GetBinContent(id + 1);

	std::vector<Double_t> rowValues[kRows];
	for (Int_t id = 0; id < kCells; id++) {
		if (sectorSum[id / kCellsPerSector] > 0) rowValues[rowOfPosition(id % kCellsPerSector)].push_back(occupancy->GetBinContent(id + 1));
	}

	std::ofstream out((corr + "/cell_status.txt").Data());
	out << "# INFORMATION ONLY, NOT APPLIED: cells with an unusual occupancy (all cells are calibrated and used)\n"
	       "# sector position status occupancy row_median   status 2: dead (< 0.2 x row median of clusters > 100 MeV), 3: hot (> 3 x row median)\n";

	Int_t nDead = 0, nHot = 0;
	for (Int_t id = 0; id < kCells; id++) {
		if (sectorSum[id / kCellsPerSector] <= 0) continue;
		const Double_t rowMedian = median(rowValues[rowOfPosition(id % kCellsPerSector)]);
		const Double_t value = occupancy->GetBinContent(id + 1);

		Int_t status = 0;
		if (value < 0.2 * rowMedian) status = 2;
		else if (value > 3 * rowMedian) status = 3;
		if (status == 0) continue;

		if (status == 2) nDead++;
		else nHot++;
		out << Form("%d %d %d %.0f %.0f\n", id / kCellsPerSector, id % kCellsPerSector, status, value, rowMedian);
	}

	std::cout << "status: dead " << nDead << ", hot " << nHot << " (information only)" << std::endl;
	return 0;
}


// ---------------------------------------------------------------------------------------------------------------------
// One pi0-peak iteration of the cell factors.
// c_new = c_old * target / m_cell (m_cell: peak of the pairs with the cell as leading cell of either photon).
// target: m_pi0, or (relative) the median cell peak, a relative calibration that keeps the absolute scale.
// check: summary only, no table.
// Cells without a stable fit (peak error >= 2 MeV, e.g. inner rows): median of the fitted cells of the same row in the
// sector (at least 3), else the sector median. Every cell gets a factor; none is excluded.

struct EcalCell {
	Double_t factor = 1;   // pi0-peak factor on the cell energy
	Int_t status = 1;      // 0 own peak fit, 1 row median of the sector, 2 sector median
	Double_t pairs = 0;    // same-event pairs with the cell as leading cell
	Peak peak;
};

Int_t fitCellFactors(TString fillFile, TString corr, TString summaryFile, Bool_t relative, Bool_t check)
{
	TFile * fill = TFile::Open(fillFile);
	TH2F * hSame = (TH2F *) getObject(fill, "hSame");
	TH2F * hMix = (TH2F *) getObject(fill, "hMix");
	Corrections previous(corr, kFALSE);

	TFile * summary = TFile::Open(summaryFile, "RECREATE");
	TH1D * hMean = new TH1D("hMean", ";cell id;#pi^{0} peak [MeV]", kCells, 0, kCells);
	TH1D * hSigma = new TH1D("hSigma", ";cell id;#pi^{0} width [MeV]", kCells, 0, kCells);
	TH1D * hFactor = new TH1D("hFactor", ";cell id;factor", kCells, 0, kCells);
	TH1D * hChange = new TH1D("hChange", ";relative change of the factor;cells", 200, -0.1, 0.1);
	TH1D * hPull = new TH1D("hPull", ";(m_{cell} - m_{#pi^{0}}) / #sigma_{m};cells", 100, -10, 10);

	// peak per cell: bins merged by 2, by 5 if that fails
	std::vector<EcalCell> cells(kCells);
	std::vector<Double_t> fittedMeans;
	for (Int_t id = 0; id < kCells; id++) {
		EcalCell & cell = cells[id];
		cell.factor = previous.cellFactor[id];

		TH1D * same = hSame->ProjectionY("s", id + 1, id + 1);
		TH1D * mixed = hMix->ProjectionY("m", id + 1, id + 1);
		cell.pairs = same->Integral();
		cell.peak = fitPi0(same, mixed, 2);
		if (!cell.peak.ok || cell.peak.meanError > 2) cell.peak = fitPi0(same, mixed, 5);
		delete same;
		delete mixed;

		if (cell.peak.ok && cell.peak.meanError < 2) {
			cell.status = 0;
			fittedMeans.push_back(cell.peak.mean);
		}
	}

	const Double_t target = relative ? median(fittedMeans) : kMassPi0;
	std::cout << Form("pi0: target %.2f MeV (%s)", target, relative ? "median cell peak" : "m_pi0") << std::endl;

	// new factors of the fitted cells
	std::vector<Double_t> sectorFactors[6], rowFactors[6][kRows], changes, absoluteChanges, residuals;
	Double_t pullSquares = 0;
	for (Int_t id = 0; id < kCells; id++) {
		EcalCell & cell = cells[id];
		if (cell.status != 0) continue;
		const Peak & peak = cell.peak;
		const Double_t oldFactor = previous.cellFactor[id];
		cell.factor = oldFactor * target / peak.mean;

		hMean->SetBinContent(id + 1, peak.mean);
		hMean->SetBinError(id + 1, peak.meanError);
		hSigma->SetBinContent(id + 1, peak.sigma);
		hSigma->SetBinError(id + 1, peak.sigmaError);

		const Double_t change = cell.factor / oldFactor - 1;
		const Double_t pull = (peak.mean - target) / peak.meanError;
		hChange->Fill(change);
		hPull->Fill(pull);

		sectorFactors[id / kCellsPerSector].push_back(cell.factor);
		rowFactors[id / kCellsPerSector][rowOfPosition(id % kCellsPerSector)].push_back(cell.factor);
		changes.push_back(change);
		absoluteChanges.push_back(TMath::Abs(change));
		residuals.push_back(peak.mean - target);
		pullSquares += pull * pull;
	}

	// table; cells without a stable fit get the row median, else the sector median
	std::ofstream out((check ? TString("/dev/null") : corr + "/pi0_cell_factors.txt").Data());
	out << "# pi0-peak factor per cell, multiplies the DST cell energy (HEmcCal::getEnergy)\n"
	       "# cell = hydra mounting position 0..162 (HEmcCalPar ASCII 'position'), id = 163*sector + position\n"
	       "# sector position factor status pairs   status: 0 own peak fit, 1 row median of the sector, 2 sector median (no stable fit)\n";

	Int_t nFitted = 0, nRow = 0, nSector = 0;
	for (Int_t id = 0; id < kCells; id++) {
		EcalCell & cell = cells[id];
		const Int_t sector = id / kCellsPerSector, position = id % kCellsPerSector;

		if (cell.status == 0) {
			nFitted++;
		} else if (rowFactors[sector][rowOfPosition(position)].size() >= 3) {
			cell.factor = median(rowFactors[sector][rowOfPosition(position)]);
			cell.status = 1;
			nRow++;
		} else {
			cell.factor = sectorFactors[sector].empty() ? 1 : median(sectorFactors[sector]);
			cell.status = 2;
			nSector++;
		}

		hFactor->SetBinContent(id + 1, cell.factor);
		out << Form("%d %d %.5f %d %.0f\n", sector, position, cell.factor, cell.status, cell.pairs);
	}

	// summary of the iteration (the pipeline reads "|change| median")
	const Double_t largestChange = absoluteChanges.empty() ? 0 : *std::max_element(absoluteChanges.begin(), absoluteChanges.end());
	std::cout << Form("pi0: %d cells fitted, %d row median, %d sector median; residual mean %.2f rms %.2f MeV; |change| median %.4f, max %.4f, rms %.4f; <pull^2> %.2f",
	                  nFitted, nRow, nSector, TMath::Mean(residuals.size(), residuals.data()), TMath::RMS(residuals.size(), residuals.data()),
	                  median(absoluteChanges), largestChange, TMath::RMS(changes.size(), changes.data()), changes.empty() ? 0 : pullSquares / changes.size()) << std::endl;

	// peak of all cells (the two projections are stored in the summary)
	TH1D * sameAll = hSame->ProjectionY("sAll");
	TH1D * mixedAll = hMix->ProjectionY("mAll");
	Peak all = fitPi0(sameAll, mixedAll, 1);
	std::cout << Form("pi0: all cells: peak %.2f +- %.2f MeV, sigma %.2f MeV, S/B %.3f", all.mean, all.meanError, all.sigma, all.signalToBackground) << std::endl;

	summary->Write();
	summary->Close();
	return 0;
}


// ---------------------------------------------------------------------------------------------------------------------
// Sector energy scale vs beam time.
// Scale = sector peak over the whole beam time / peak in the period. Consecutive 29-min bins are merged until the peak is
// known to < 0.3 MeV; periods with a peak error > 1 MeV are interpolated between fitted neighbours (or copied).
// The table holds the product with the scale already applied in the fill.

struct TimePeriod {
	Int_t firstBin, lastBin;
	Double_t scale, error;
	Bool_t fitted;
};

Int_t fitTimeDependence(TString fillFile, TString corr, TString summaryFile)
{
	TFile * fill = TFile::Open(fillFile);
	TH3F * hSame = (TH3F *) getObject(fill, "hTimeSame");
	TH3F * hMix = (TH3F *) getObject(fill, "hTimeMix");
	Corrections current(corr, kFALSE);

	TFile * summary = TFile::Open(summaryFile, "RECREATE");
	const Int_t nBins = hSame->GetNbinsX();
	TH2D * hPeak = new TH2D("hPeak", ";beam time [day];sector;#pi^{0} peak [MeV]", nBins, hSame->GetXaxis()->GetXmin(), hSame->GetXaxis()->GetXmax(), 6, 0, 6);
	TH2D * hScale = (TH2D *) hPeak->Clone("hScale");

	std::ofstream out((corr + "/time_dependence_sector.txt").Data());
	out << "# sector energy scale vs beam time (day of year + time of day), multiplies the cluster energy; relative to the sector mean\n"
	       "# (pi0 peak of all pairs with a photon in the sector over the whole beam time / peak in the period)\n"
	       "# sector t_start t_end scale error status   status: 0 fitted, 1 interpolated between fitted neighbours, 2 copied from the nearest fitted period\n";

	for (Int_t sector = 0; sector < 6; sector++) {
		// reference: whole beam time
		TH1D * sameAll = hSame->ProjectionZ("timeSameAll", 1, nBins, sector + 1, sector + 1);
		TH1D * mixedAll = hMix->ProjectionZ("timeMixedAll", 1, nBins, sector + 1, sector + 1);
		Peak reference = fitPi0(sameAll, mixedAll, 1);
		delete sameAll;
		delete mixedAll;
		if (!reference.ok) {
			std::cout << "timedep: WARNING sector " << sector << ": no reference peak; no time dependence written (scale 1)" << std::endl;
			continue;
		}

		// periods: bins merged until the peak error is < 0.3 MeV (the last period takes what is left)
		std::vector<TimePeriod> periods;
		Int_t firstBin = 1;
		while (firstBin <= nBins) {
			Int_t lastBin = firstBin;
			Peak peak;
			Double_t pairs = 0;
			while (kTRUE) {
				TH1D * same = hSame->ProjectionZ("timeSame", firstBin, lastBin, sector + 1, sector + 1);
				TH1D * mixed = hMix->ProjectionZ("timeMixed", firstBin, lastBin, sector + 1, sector + 1);
				pairs = same->Integral();
				peak = pairs > 0 ? fitPi0(same, mixed, 1) : Peak();
				delete same;
				delete mixed;
				if ((peak.ok && peak.meanError < 0.3) || lastBin == nBins) break;
				lastBin++;
			}

			if (pairs > 0) {
				TimePeriod period;
				period.firstBin = firstBin;
				period.lastBin = lastBin;
				period.scale = peak.ok ? reference.mean / peak.mean : 1;
				period.error = peak.ok ? reference.mean * peak.meanError / (peak.mean * peak.mean) : 0;
				period.fitted = peak.ok && peak.meanError < 1;
				periods.push_back(period);
			}
			firstBin = lastBin + 1;
		}

		// table; periods without a good fit interpolated
		const Int_t nPeriods = periods.size();
		Int_t nFitted = 0, nInterpolated = 0;
		Double_t largestChange = 0;
		for (Int_t index = 0; index < nPeriods; index++) {
			const TimePeriod & period = periods[index];
			Int_t status = 0;
			Double_t scale = period.scale;

			if (period.fitted) nFitted++;
			else {
				Int_t before = index - 1, after = index + 1;
				while (before >= 0 && !periods[before].fitted) before--;
				while (after < nPeriods && !periods[after].fitted) after++;

				if (before >= 0 && after < nPeriods) {
					scale = periods[before].scale + (periods[after].scale - periods[before].scale) * (index - before) / (Double_t) (after - before);
					status = 1;
				} else if (before >= 0) {
					scale = periods[before].scale;
					status = 2;
				} else if (after < nPeriods) {
					scale = periods[after].scale;
					status = 2;
				}
				nInterpolated++;
			}
			largestChange = TMath::Max(largestChange, TMath::Abs(scale - 1));

			const Double_t timeStart = hSame->GetXaxis()->GetBinLowEdge(period.firstBin);
			const Double_t timeEnd = hSame->GetXaxis()->GetBinUpEdge(period.lastBin);
			const Double_t totalScale = scale * current.sectorScale(sector, 0.5 * (timeStart + timeEnd));
			const Double_t tableStart = index == 0 ? timeStart - 1 : timeStart;                 // first and last period open to the outside
			const Double_t tableEnd = index + 1 == nPeriods ? timeEnd + 1 : timeEnd;
			out << Form("%d %.4f %.4f %.5f %.5f %d\n", sector, tableStart, tableEnd, totalScale, period.error, status);

			for (Int_t bin = period.firstBin; bin <= period.lastBin; bin++) {
				hScale->SetBinContent(bin, sector + 1, totalScale);
				if (!period.fitted) continue;
				hPeak->SetBinContent(bin, sector + 1, reference.mean / period.scale);
				hPeak->SetBinError(bin, sector + 1, reference.mean * period.error / period.scale);
			}
		}
		std::cout << Form("timedep: sector %d: reference %.2f MeV; %d periods fitted, %d interpolated; largest change %.2f%%", sector, reference.mean, nFitted, nInterpolated, 100 * largestChange) << std::endl;
	}

	summary->Write();
	summary->Close();
	return 0;
}


// ---------------------------------------------------------------------------------------------------------------------
// Simulation energy scale on the true-photon-energy scale:
//   pass 1: E_DST / E_true per cell (primary photons 150-600 MeV)
//   pass 2: response vs reconstructed energy (after the cell scale)

// peak of an E/E_true distribution: Gaussian, 3 passes in [mean - 1.2 sigma, mean + 1.5 sigma]
Bool_t ratioPeak(TH1D * histogram, Double_t & mean, Double_t & error)
{
	if (histogram->Integral() < 100) return kFALSE;
	mean = histogram->GetBinCenter(histogram->GetMaximumBin());
	Double_t sigma = 0.08;

	TF1 function("ratioPeak_function", "gaus", 0, 2);
	for (Int_t pass = 0; pass < 3; pass++) {
		function.SetParameters(histogram->GetMaximum(), mean, sigma);
		function.SetParLimits(2, 0.01, 0.3);
		TFitResultPtr result = histogram->Fit(&function, "QNLS", "", mean - 1.2 * sigma, mean + 1.5 * sigma);
		if (!(result.Get() && result->IsValid())) return kFALSE;
		mean = function.GetParameter(1);
		sigma = function.GetParameter(2);
		error = function.GetParError(1);
	}
	return mean > 0.3 && mean < 1.7;
}

Int_t fitSimulationCellScale(TFile * fill, TString corr)
{
	TH2F * hResponseCell = (TH2F *) getObject(fill, "hRespCell");
	Corrections current(corr, kTRUE);

	// scale of the fitted cells (0: no fit)
	std::vector<Double_t> sectorScales[6];
	Double_t scale[kCells];
	for (Int_t id = 0; id < kCells; id++) {
		TH1D * histogram = hResponseCell->ProjectionY("response", id + 1, id + 1);
		Double_t mean, error;
		scale[id] = 0;
		if (ratioPeak(histogram, mean, error)) {
			scale[id] = current.simScale[id] * mean;
			sectorScales[id / kCellsPerSector].push_back(scale[id]);
		}
		delete histogram;
	}

	std::ofstream out((corr + "/sim_cell_scale.txt").Data());
	out << "# simulation: E_DST / E_true per cell (peak of the ratio, primary photons 150-600 MeV); cell energies are divided by it\n"
	       "# sector position scale status (0 fitted, 1 sector median)\n";
	for (Int_t id = 0; id < kCells; id++) {
		const Int_t sector = id / kCellsPerSector;
		const Bool_t fitted = scale[id] != 0;
		Double_t value = scale[id];
		if (!fitted) value = sectorScales[sector].empty() ? 1. : median(sectorScales[sector]);
		out << Form("%d %d %.5f %d\n", sector, id % kCellsPerSector, value, fitted ? 0 : 1);
	}

	std::cout << "simscale: per-cell scale, sector medians:";
	for (Int_t sector = 0; sector < 6; sector++) std::cout << Form(" %.4f", median(sectorScales[sector]));
	std::cout << std::endl;
	return 0;
}

Int_t fitSimulationResponse(TFile * fill, TString corr)
{
	TH2F * hResponse = (TH2F *) getObject(fill, "hResp");

	std::ofstream out((corr + "/sim_response.txt").Data());
	out << "# simulation: response correction vs reconstructed cluster energy (1 / peak of E/E_true of primary photons, after the cell scale)\n"
	       "# E_rec[MeV] factor error\n";

	Int_t nPoints = 0;
	for (Int_t bin = 3; bin <= hResponse->GetNbinsX(); bin++) {
		TH1D * histogram = hResponse->ProjectionY("response", bin, bin);
		Double_t mean, error;
		if (ratioPeak(histogram, mean, error)) {
			const Double_t trueEnergy = hResponse->GetXaxis()->GetBinCenter(bin);   // fill made without a response correction
			out << Form("%.1f %.5f %.5f\n", trueEnergy * mean, 1 / mean, error / (mean * mean));
			nPoints++;
		}
		delete histogram;
	}

	std::cout << "simscale: response points " << nPoints << std::endl;
	return 0;
}

Int_t fitSimulation(TString fillFile, TString corr, Int_t pass)
{
	TFile * fill = TFile::Open(fillFile);
	if (pass == 1) return fitSimulationCellScale(fill, corr);
	return fitSimulationResponse(fill, corr);
}


// ---------------------------------------------------------------------------------------------------------------------
// Energy scale tied to the simulation.
// Data / simulation pi0 peak per (E_min, E_max) bin: r = m_data / m_sim - 1, fitted with d(E) = p0 + p1 x + p2 x^2,
// x = ln(E / 300 MeV), each pair bin entering at the mean of x(E_min) and x(E_max). One pass from the applied curve:
// f_sim(E) = f(E) / (1 + d(E f(E))), d constant outside the measured range.
// Data peak: same - mixed; simulated peak: Gaussian core of the true pairs (both photons of the same pi0, hEETrue).

const Int_t kTieParameters = 3;

Double_t logEnergy(Double_t energy)
{
	return TMath::Log(energy / 300.);
}

// d(E) with the fitted parameters, constant outside [energyLow, energyHigh]
Double_t energyOffset(const TVectorD & parameters, Double_t energy, Double_t energyLow, Double_t energyHigh)
{
	energy = TMath::Min(TMath::Max(energy, energyLow), energyHigh);
	Double_t value = 0;
	for (Int_t term = 0; term < kTieParameters; term++) value += parameters[term] * TMath::Power(logEnergy(energy), term);
	return value;
}

Int_t fitEnergyScale(TString dataFile, TString simFile, TString corr, TString summaryFile)
{
	TFile * data = TFile::Open(dataFile);
	TFile * sim = TFile::Open(simFile);
	TH3F * dataSame = (TH3F *) getObject(data, "hEESame");
	TH3F * dataMix = (TH3F *) getObject(data, "hEEMix");
	TH3F * simTrue = (TH3F *) getObject(sim, "hEETrue");
	Corrections current(corr, kFALSE);

	TFile * summary = TFile::Open(summaryFile, "RECREATE");
	TH2D * hData = new TH2D("hPeakData", ";E_{min} bin;E_{max} bin;peak [MeV]", kEnergyBins, 0, kEnergyBins, kEnergyBins, 0, kEnergyBins);
	TH2D * hSim = (TH2D *) hData->Clone("hPeakSim");
	TH2D * hRatio = (TH2D *) hData->Clone("hPeakRatio");

	// weighted least squares of d(E)
	TMatrixDSym matrix(kTieParameters);
	TVectorD rightSide(kTieParameters);
	Int_t nUsed = 0;
	Double_t energyLow = 1e9, energyHigh = 0;   // range of the measured photon energies

	for (Int_t minBin = 0; minBin < kEnergyBins; minBin++) {
		for (Int_t maxBin = minBin; maxBin < kEnergyBins; maxBin++) {
			TH1D * dataSlice = dataSame->ProjectionZ("tieSame", minBin + 1, minBin + 1, maxBin + 1, maxBin + 1);
			TH1D * mixedSlice = dataMix->ProjectionZ("tieMixed", minBin + 1, minBin + 1, maxBin + 1, maxBin + 1);
			TH1D * simSlice = simTrue->ProjectionZ("tieTrue", minBin + 1, minBin + 1, maxBin + 1, maxBin + 1);
			Peak dataPeak = fitPi0(dataSlice, mixedSlice, 2);
			Peak simPeak = fitTrueCore(simSlice);
			delete dataSlice;
			delete mixedSlice;
			delete simSlice;

			if (dataPeak.ok) {
				hData->SetBinContent(minBin + 1, maxBin + 1, dataPeak.mean);
				hData->SetBinError(minBin + 1, maxBin + 1, dataPeak.meanError);
			}
			if (simPeak.ok) {
				hSim->SetBinContent(minBin + 1, maxBin + 1, simPeak.mean);
				hSim->SetBinError(minBin + 1, maxBin + 1, simPeak.meanError);
			}
			if (!(dataPeak.ok && simPeak.ok) || dataPeak.meanError > 1.5 || simPeak.meanError > 1.5) continue;

			const Double_t ratio = dataPeak.mean / simPeak.mean - 1;
			const Double_t error = TMath::Sqrt(TMath::Power(dataPeak.meanError / dataPeak.mean, 2) + TMath::Power(simPeak.meanError / simPeak.mean, 2));
			hRatio->SetBinContent(minBin + 1, maxBin + 1, ratio);
			hRatio->SetBinError(minBin + 1, maxBin + 1, error);

			const Double_t weight = 1 / (error * error + 1e-6);   // floor 0.1 %
			Double_t basis[kTieParameters];
			for (Int_t term = 0; term < kTieParameters; term++) basis[term] = 0.5 * (TMath::Power(logEnergy(binEnergy(minBin)), term) + TMath::Power(logEnergy(binEnergy(maxBin)), term));
			for (Int_t term = 0; term < kTieParameters; term++) {
				rightSide(term) += weight * ratio * basis[term];
				for (Int_t otherTerm = 0; otherTerm < kTieParameters; otherTerm++) matrix(term, otherTerm) += weight * basis[term] * basis[otherTerm];
			}

			nUsed++;
			energyLow = TMath::Min(energyLow, binEnergy(minBin));
			energyHigh = TMath::Max(energyHigh, binEnergy(maxBin));
			std::cout << Form("escale: E %4.0f-%4.0f x %4.0f-%4.0f: data %.2f +- %.2f, sim %.2f +- %.2f MeV, ratio-1 %+.4f", kEnergyEdges[minBin], kEnergyEdges[minBin + 1],
			                  kEnergyEdges[maxBin], kEnergyEdges[maxBin + 1], dataPeak.mean, dataPeak.meanError, simPeak.mean, simPeak.meanError, ratio) << std::endl;
		}
	}
	if (nUsed < kTieParameters + 2) {
		std::cout << "escale: only " << nUsed << " bins, nothing written" << std::endl;
		return 1;
	}

	TDecompChol cholesky(matrix);
	Bool_t solved = kTRUE;
	TVectorD parameters = cholesky.Solve(rightSide, solved);
	if (!solved) {
		std::cout << "escale: solution failed" << std::endl;
		return 1;
	}

	// tied curve
	std::ofstream out((corr + "/nonlinearity_sim.txt").Data());
	out << "# non-linearity tied to the simulated true-pair pi0 peak per (E_min, E_max) (simulation on the true-photon-energy scale),\n"
	       "# one pass from the applied curve (nonlinearity.txt): f_sim(E) = f(E) / (1 + d(E f(E))); constant outside the measured range\n";
	out << Form("# measured range %.0f - %.0f MeV (geometric bin centres of E_min and E_max)\n# E[MeV] f_sim  f_sim/f - 1\n", energyLow, energyHigh);

	TGraphErrors * gTied = new TGraphErrors();
	gTied->SetName("gNonlinSim");
	TGraph * gOffset = new TGraph();
	gOffset->SetName("gOffset");
	gOffset->SetTitle(";E [MeV];d(E)");
	for (Double_t energy = 100; energy <= 1500; energy += 25) {
		const Double_t previous = current.nonlinearity.value(energy);
		const Double_t tied = previous / (1 + energyOffset(parameters, energy * previous, energyLow, energyHigh));
		out << Form("%.0f %.5f %+.5f\n", energy, tied, tied / previous - 1);
		gTied->SetPoint(gTied->GetN(), energy, tied);
		gOffset->SetPoint(gOffset->GetN(), energy, energyOffset(parameters, energy, energyLow, energyHigh));
	}

	// the pipeline reads the values after "d(E):"
	std::cout << Form("escale: %d bins, %.0f-%.0f MeV; data/sim energy offset d(E):", nUsed, energyLow, energyHigh);
	for (Double_t energy : { 120., 150., 200., 300., 450., 700., 1000. }) std::cout << Form(" %.0f:%+.4f", energy, energyOffset(parameters, energy, energyLow, energyHigh));
	std::cout << std::endl;

	gTied->Write();
	gOffset->Write();
	summary->Write();
	summary->Close();
	return 0;
}
