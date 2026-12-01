// QA plots of one calibration into <qa dir>:
//   exportCalibration qa <calwork dir> <corr dir> <simulation fill> <qa dir> <beam time>
// Pages:
// 1 convergence of the cell iterations        qa_convergence.png
// 2 cell peaks before / after, status          qa_cells.png
// 3 sector time dependence                     qa_time.png
// 4 non-linearity and the energy-scale tie     qa_nonlinearity.png
// 5 final pi0 peak vs pt, E_min, opening angle, data vs simulation; spectra; eta      qa_final.png
// 6 one-page summary                           qa_summary.pdf
#include "../common/CalibrationTools.h"
#include "TSystem.h"
#include "TH2D.h"
#include "TH2F.h"
#include "TH3F.h"
#include "TGraph.h"
#include "TGraphErrors.h"
#include "TCanvas.h"
#include "TLegend.h"
#include "TLine.h"
#include "TLatex.h"
#include "TExec.h"
#include "TStyle.h"

const Int_t kColors[6] = { kBlack, kRed + 1, kBlue + 1, kGreen + 2, kMagenta + 1, kOrange + 7 };

// inputs of all pages
TString gWorkDirectory, gCorrDirectory, gSimulationFill;
Int_t gTiePasses = 0;   // tie passes at most (TIE_PASSES)


// ---------------------------------------------------------------------------------------------------------------------
// helpers

void styleGraph(TGraph * graph, Int_t color, Int_t marker)
{
	graph->SetLineColor(color);
	graph->SetMarkerColor(color);
	graph->SetMarkerStyle(marker);
	graph->SetMarkerSize(0.8);
}

void drawFrame(Double_t xLow, Double_t yLow, Double_t xHigh, Double_t yHigh, const char * xTitle, const char * yTitle)
{
	TH1F * frame = gPad->DrawFrame(xLow, yLow, xHigh, yHigh);
	frame->GetXaxis()->SetTitle(xTitle);
	frame->GetYaxis()->SetTitle(yTitle);
}

void drawHorizontalLine(Double_t xLow, Double_t xHigh, Double_t yValue)
{
	TLine * line = new TLine(xLow, yValue, xHigh, yValue);
	line->SetLineStyle(2);
	line->Draw();
}

TLegend * newLegend(Double_t xLow, Double_t yLow, Double_t xHigh, Double_t yHigh)
{
	TLegend * legend = new TLegend(xLow, yLow, xHigh, yHigh);
	legend->SetBorderSize(0);
	return legend;
}

Double_t rootMeanSquare(const std::vector<Double_t> & values)
{
	if (values.empty()) return 0;
	Double_t sum = 0, sumOfSquares = 0;
	for (Double_t value : values) {
		sum += value;
		sumOfSquares += value * value;
	}
	const Double_t mean = sum / values.size();
	return TMath::Sqrt(TMath::Max(0., sumOfSquares / values.size() - mean * mean));
}

// Gaussian core of a true-pair spectrum for the plots (start at 135 MeV, no parameter limits; the tie uses fitTrueCore)
Peak fitCore(TH1D * histogram)
{
	Peak peak;
	if (histogram->Integral() < 50) return peak;
	Double_t mean = 135, sigma = 12;
	TF1 function("fitCore_function", "gaus", 60, 240);
	for (Int_t pass = 0; pass < 4; pass++) {
		const Double_t width = TMath::Max(1.5 * sigma, 12.);
		function.SetParameters(histogram->GetBinContent(histogram->FindBin(mean)), mean, sigma);
		histogram->Fit(&function, "QN0", "", mean - width, mean + width);
		mean = function.GetParameter(1);
		sigma = TMath::Abs(function.GetParameter(2));
	}
	peak.mean = mean;
	peak.meanError = function.GetParError(1);
	peak.sigma = sigma;
	peak.ok = peak.meanError > 0 && peak.meanError < 3 && mean > 110 && mean < 170;
	return peak;
}

// pi0 peak of a mass slice: same - mixed, or (mixedSlice = nullptr) the core of simulated true pairs; deletes the slices
Peak fitSlice(TH1D * sameSlice, TH1D * mixedSlice)
{
	const Peak peak = mixedSlice ? fitPi0(sameSlice, mixedSlice, 2) : fitCore(sameSlice);
	delete sameSlice;
	delete mixedSlice;
	return peak;
}

// pi0 peak vs x of an (x, M) fill in the given x bins; truePairs: simulation true pairs (h<name>True)
TGraphErrors * peakVsX(TFile * file, const char * name, const std::vector<Double_t> & edges, Bool_t truePairs)
{
	TGraphErrors * graph = new TGraphErrors();
	if (!file) return graph;
	TH2F * same = (TH2F *) file->Get(Form("%s%s", name, truePairs ? "True" : "Same"));
	TH2F * mixed = (TH2F *) file->Get(Form("%sMix", name));
	if (!same || (!truePairs && !mixed)) return graph;

	for (size_t bin = 0; bin + 1 < edges.size(); bin++) {
		const Int_t firstBin = same->GetXaxis()->FindBin(edges[bin] + 1e-3), lastBin = same->GetXaxis()->FindBin(edges[bin + 1] - 1e-3);
		TH1D * sameSlice = same->ProjectionY("qaSameSlice", firstBin, lastBin);
		TH1D * mixedSlice = truePairs ? nullptr : mixed->ProjectionY("qaMixedSlice", firstBin, lastBin);
		const Peak peak = fitSlice(sameSlice, mixedSlice);
		if (!peak.ok) continue;
		graph->SetPoint(graph->GetN(), 0.5 * (edges[bin] + edges[bin + 1]), peak.mean);
		graph->SetPointError(graph->GetN() - 1, 0.5 * (edges[bin + 1] - edges[bin]), peak.meanError);
	}
	return graph;
}

// pi0 peak vs E_min bin (all E_max) from the (E_min, E_max) fill
TGraphErrors * peakVsEnergyMin(TFile * file, Bool_t truePairs)
{
	TGraphErrors * graph = new TGraphErrors();
	if (!file) return graph;
	TH3F * same = (TH3F *) file->Get(truePairs ? "hEETrue" : "hEESame");
	TH3F * mixed = (TH3F *) file->Get("hEEMix");
	if (!same || !mixed) return graph;

	for (Int_t minBin = 0; minBin < kEnergyBins; minBin++) {
		TH1D * sameSlice = same->ProjectionZ("qaSameSlice", minBin + 1, minBin + 1, 1, kEnergyBins);
		TH1D * mixedSlice = truePairs ? nullptr : mixed->ProjectionZ("qaMixedSlice", minBin + 1, minBin + 1, 1, kEnergyBins);
		const Peak peak = fitSlice(sameSlice, mixedSlice);
		if (!peak.ok) continue;
		graph->SetPoint(graph->GetN(), TMath::Sqrt(kEnergyEdges[minBin] * kEnergyEdges[minBin + 1]), peak.mean);
		graph->SetPointError(graph->GetN() - 1, 0, peak.meanError);
	}
	return graph;
}

// same - mixed spectrum of all cells, mixed normalised in [normLow, normHigh] MeV
TH1D * subtractedSpectrum(TFile * file, const char * sameName, const char * mixedName, const char * tag, Double_t normLow, Double_t normHigh)
{
	if (!file) return nullptr;
	TH2F * same = (TH2F *) file->Get(sameName);
	TH2F * mixed = (TH2F *) file->Get(mixedName);
	if (!same || !mixed) return nullptr;

	TH1D * sameSpectrum = same->ProjectionY(Form("qa_spec_s_%s", tag));
	TH1D * mixedSpectrum = mixed->ProjectionY(Form("qa_spec_m_%s", tag));
	const Int_t normFirst = sameSpectrum->FindBin(normLow + 1e-3), normLast = sameSpectrum->FindBin(normHigh - 1e-3);
	if (mixedSpectrum->Integral(normFirst, normLast) <= 0) return nullptr;
	mixedSpectrum->Scale(sameSpectrum->Integral(normFirst, normLast) / mixedSpectrum->Integral(normFirst, normLast));
	sameSpectrum->Add(mixedSpectrum, -1);
	sameSpectrum->SetDirectory(0);
	return sameSpectrum;
}

// iterations with a summary: pi0_<k>_summary.root, k = 1, 2, ...
std::vector<Int_t> iterations()
{
	std::vector<Int_t> list;
	for (Int_t iteration = 1; iteration < 100; iteration++) {
		if (!gSystem->AccessPathName(gWorkDirectory + Form("/pi0_%d_summary.root", iteration))) list.push_back(iteration);
	}
	return list;
}

// file of the first iteration (pi0_<k><suffix>), nullptr if there is none
TFile * openFirstIteration(const char * suffix)
{
	const std::vector<Int_t> list = iterations();
	if (list.empty()) return nullptr;
	return TFile::Open(gWorkDirectory + Form("/pi0_%d%s", list[0], suffix));
}


// ---------------------------------------------------------------------------------------------------------------------
// 1 convergence

void plotConvergence(TCanvas * canvas, Int_t firstPad)
{
	const std::vector<Int_t> list = iterations();
	TGraph * medianAll = new TGraph(), * rmsAll = new TGraph(), * spread = new TGraph();
	TGraph * medianSector[6];
	for (Int_t sector = 0; sector < 6; sector++) medianSector[sector] = new TGraph();

	// factors before the first iteration: the start tables (initial parameters), else 1
	std::vector<Double_t> previous(kCells, 1.);
	readCellValues(gWorkDirectory + "/history/start/pi0_cell_factors.txt", previous.data());

	for (Int_t iteration : list) {
		TFile * file = TFile::Open(gWorkDirectory + Form("/pi0_%d_summary.root", iteration));
		TH1D * factor = (TH1D *) file->Get("hFactor");
		TH1D * mean = (TH1D *) file->Get("hMean");
		if (!factor || !mean) continue;

		std::vector<Double_t> changes, sectorChanges[6], peaks;
		for (Int_t id = 0; id < kCells; id++) {
			if (mean->GetBinContent(id + 1) > 0 && previous[id] > 0) {
				const Double_t change = TMath::Abs(factor->GetBinContent(id + 1) / previous[id] - 1);
				changes.push_back(change);
				sectorChanges[id / kCellsPerSector].push_back(change);
			}
			if (mean->GetBinContent(id + 1) > 0) peaks.push_back(mean->GetBinContent(id + 1));
			previous[id] = factor->GetBinContent(id + 1);
		}

		medianAll->SetPoint(medianAll->GetN(), iteration, 100 * median(changes));
		rmsAll->SetPoint(rmsAll->GetN(), iteration, 100 * rootMeanSquare(changes));
		spread->SetPoint(spread->GetN(), iteration, rootMeanSquare(peaks));
		for (Int_t sector = 0; sector < 6; sector++) {
			if (!sectorChanges[sector].empty()) medianSector[sector]->SetPoint(medianSector[sector]->GetN(), iteration, 100 * median(sectorChanges[sector]));
		}
	}
	const Double_t lastIteration = list.empty() ? 1 : list.back() + 0.5;

	canvas->cd(firstPad);
	gPad->SetLogy();
	drawFrame(0.5, 0.01, lastIteration, 20, "iteration", "|change| of the cell factors [%]");
	styleGraph(medianAll, kBlack, 20);
	styleGraph(rmsAll, kRed + 1, 24);
	medianAll->Draw("LP");
	rmsAll->Draw("LP");
	TLegend * legend = newLegend(0.6, 0.75, 0.88, 0.88);
	legend->AddEntry(medianAll, "median", "lp");
	legend->AddEntry(rmsAll, "r.m.s.", "lp");
	legend->Draw();

	canvas->cd(firstPad + 1);
	gPad->SetLogy();
	drawFrame(0.5, 0.01, lastIteration, 20, "iteration", "median |change| [%]");
	legend = newLegend(0.65, 0.6, 0.88, 0.88);
	for (Int_t sector = 0; sector < 6; sector++) {
		if (medianSector[sector]->GetN() == 0) continue;
		styleGraph(medianSector[sector], kColors[sector], 20 + sector);
		medianSector[sector]->Draw("LP");
		legend->AddEntry(medianSector[sector], Form("sector %d", sector), "lp");
	}
	legend->Draw();

	canvas->cd(firstPad + 2);
	drawFrame(0.5, 0, lastIteration, 8, "iteration", "r.m.s. of the cell peaks [MeV]");
	styleGraph(spread, kBlack, 20);
	spread->Draw("LP");
}


// ---------------------------------------------------------------------------------------------------------------------
// 2 cell peaks before / after, status

TH2D * cellMap(TH1D * perCell, const char * name, Double_t minimum, Double_t maximum)
{
	TH2D * map = new TH2D(name, ";sector;cell position", 6, -0.5, 5.5, kCellsPerSector, -0.5, 162.5);
	map->SetMinimum(minimum);
	map->SetMaximum(maximum);
	if (!perCell) return map;
	for (Int_t id = 0; id < kCells; id++) {
		if (perCell->GetBinContent(id + 1) > 0) map->SetBinContent(id / kCellsPerSector + 1, id % kCellsPerSector + 1, perCell->GetBinContent(id + 1));
	}
	return map;
}

// distribution of the positive per-cell values
TH1D * cellDistribution(TH1D * perCell, const char * name, const char * title, Int_t nBins, Double_t low, Double_t high, Int_t color)
{
	TH1D * distribution = new TH1D(name, title, nBins, low, high);
	distribution->SetLineColor(color);
	for (Int_t id = 0; id < kCells; id++) {
		if (perCell && perCell->GetBinContent(id + 1) > 0) distribution->Fill(perCell->GetBinContent(id + 1));
	}
	return distribution;
}

void plotCells(TCanvas * canvas)
{
	TFile * before = openFirstIteration("_summary.root");
	TFile * after = TFile::Open(gWorkDirectory + "/final_summary.root");
	TH1D * meanBefore = before ? (TH1D *) before->Get("hMean") : nullptr;
	TH1D * sigmaBefore = before ? (TH1D *) before->Get("hSigma") : nullptr;
	TH1D * meanAfter = after ? (TH1D *) after->Get("hMean") : nullptr;
	TH1D * sigmaAfter = after ? (TH1D *) after->Get("hSigma") : nullptr;

	// maps after (palette switched per pad with TExec)
	TExec * birdPalette = new TExec("qaBirdPalette", "gStyle->SetPalette(kBird);");
	canvas->cd(1);
	TH2D * peakMap = cellMap(meanAfter, "qaPeakMap", 125, 145);
	peakMap->Draw("axis");
	birdPalette->Draw();
	peakMap->Draw("colz same");

	canvas->cd(2);
	TH2D * widthMap = cellMap(sigmaAfter, "qaWidthMap", 8, 25);
	widthMap->Draw("axis");
	birdPalette->Draw();
	widthMap->Draw("colz same");

	// status: 0 own fit, 1 row median, 2 sector median, 3 with an excluded gain window
	canvas->cd(3);
	TH2D * statusMap = new TH2D("qaStatusMap", ";sector;cell position", 6, -0.5, 5.5, kCellsPerSector, -0.5, 162.5);
	for (const std::vector<Double_t> & row : readTable(gCorrDirectory + "/pi0_cell_factors.txt")) statusMap->SetBinContent((Int_t) row[0] + 1, (Int_t) row[1] + 1, row[3] + 0.5);
	for (const std::vector<Double_t> & row : readTable(gCorrDirectory + "/gain_period_exclusions.txt")) statusMap->SetBinContent((Int_t) row[0] + 1, (Int_t) row[1] + 1, 3.5);

	const char * labels[4] = { "own fit", "row median", "sector median", "gain window excluded" };
	const Int_t statusColors[4] = { kGreen + 1, kAzure + 1, kOrange, kRed + 1 };
	gPad->SetBottomMargin(0.2);
	TExec * statusPalette = new TExec("qaStatusPalette", "Int_t c[4] = { kGreen + 1, kAzure + 1, kOrange, kRed + 1 }; gStyle->SetPalette(4, c);");
	statusMap->Draw("axis");
	statusPalette->Draw();
	statusMap->SetMinimum(0);
	statusMap->SetMaximum(4);
	statusMap->SetContour(4);
	statusMap->Draw("col same");
	TLegend * legend = new TLegend(0.1, 0.01, 0.9, 0.08);
	legend->SetNColumns(4);
	legend->SetBorderSize(0);
	for (Int_t status = 0; status < 4; status++) {
		TH1D * box = new TH1D(Form("qaBox%d", status), "", 1, 0, 1);
		box->SetFillColor(statusColors[status]);
		box->SetLineColor(statusColors[status]);
		legend->AddEntry(box, labels[status], "f");
	}
	legend->Draw();

	// distributions of the cell peaks and widths (cells with a peak)
	canvas->cd(4);
	TH1D * peaksBefore = cellDistribution(meanBefore, "qaPeaksBefore", ";#pi^{0} peak per cell [MeV];cells", 60, 110, 170, kGray + 2);
	TH1D * peaksAfter = cellDistribution(meanAfter, "qaPeaksAfter", ";#pi^{0} peak per cell [MeV];cells", 60, 110, 170, kRed + 1);
	peaksAfter->SetMaximum(1.2 * TMath::Max(peaksBefore->GetMaximum(), peaksAfter->GetMaximum()));
	peaksAfter->Draw("hist");
	peaksBefore->Draw("hist same");
	legend = newLegend(0.6, 0.75, 0.88, 0.88);
	legend->AddEntry(peaksBefore, "before", "l");
	legend->AddEntry(peaksAfter, "after", "l");
	legend->Draw();

	canvas->cd(5);
	TH1D * widthsBefore = cellDistribution(sigmaBefore, "qaWidthsBefore", ";#pi^{0} width per cell [MeV];cells", 50, 0, 35, kGray + 2);
	TH1D * widthsAfter = cellDistribution(sigmaAfter, "qaWidthsAfter", ";#pi^{0} width per cell [MeV];cells", 50, 0, 35, kRed + 1);
	widthsAfter->SetMaximum(1.2 * TMath::Max(widthsBefore->GetMaximum(), widthsAfter->GetMaximum()));
	widthsAfter->Draw("hist");
	widthsBefore->Draw("hist same");

	// cell peak vs cell id after
	canvas->cd(6);
	drawFrame(0, 120, kCells, 150, "cell id", "#pi^{0} peak [MeV]");
	if (meanAfter) {
		meanAfter->SetMarkerStyle(20);
		meanAfter->SetMarkerSize(0.4);
		meanAfter->Draw("P same");
	}
	drawHorizontalLine(0, kCells, kMassPi0);
}


// ---------------------------------------------------------------------------------------------------------------------
// 3 sector time dependence

// sector peak vs beam time, <merge> time bins per point
TGraphErrors * peakVsTime(TFile * file, Int_t sector, Int_t merge)
{
	TGraphErrors * graph = new TGraphErrors();
	if (!file) return graph;
	TH3F * same = (TH3F *) file->Get("hTimeSame");
	TH3F * mixed = (TH3F *) file->Get("hTimeMix");
	if (!same || !mixed) return graph;

	for (Int_t bin = 1; bin <= same->GetNbinsX(); bin += merge) {
		const Int_t lastBin = TMath::Min(bin + merge - 1, same->GetNbinsX());
		TH1D * sameSlice = same->ProjectionZ("qaSameSlice", bin, lastBin, sector + 1, sector + 1);
		TH1D * mixedSlice = mixed->ProjectionZ("qaMixedSlice", bin, lastBin, sector + 1, sector + 1);
		Peak peak = fitPi0(sameSlice, mixedSlice, 1);
		delete sameSlice;
		delete mixedSlice;
		if (!peak.ok || peak.meanError > 1.5) continue;
		const Double_t beamTime = 0.5 * (same->GetXaxis()->GetBinLowEdge(bin) + same->GetXaxis()->GetBinUpEdge(lastBin));
		graph->SetPoint(graph->GetN(), beamTime, peak.mean);
		graph->SetPointError(graph->GetN() - 1, 0, peak.meanError);
	}
	return graph;
}

void plotTime(TCanvas * canvas)
{
	const Table rows = readTable(gCorrDirectory + "/time_dependence_sector.txt");
	TFile * before = openFirstIteration(".root");
	TFile * after = TFile::Open(gWorkDirectory + "/final.root");

	Int_t pad = 1;
	for (Int_t sector = 0; sector < 6; sector++) {
		// step curve of the table (first and last period extend one day to the outside)
		TGraph * scale = new TGraph();
		for (const std::vector<Double_t> & row : rows) {
			if ((Int_t) row[0] != sector) continue;
			scale->SetPoint(scale->GetN(), row[1], row[3]);
			scale->SetPoint(scale->GetN(), row[2], row[3]);
		}
		if (scale->GetN() == 0) continue;
		const Double_t xLow = scale->GetX()[0] + 1, xHigh = scale->GetX()[scale->GetN() - 1] - 1;

		// scale
		canvas->cd(pad);
		drawFrame(xLow, 0.96, xHigh, 1.04, "beam time [day]", Form("sector %d scale", sector));
		styleGraph(scale, kRed + 1, 1);
		scale->Draw("L");
		drawHorizontalLine(xLow, xHigh, 1);

		// peak vs beam time before / after (bins of 0.24 day)
		canvas->cd(pad + 1);
		drawFrame(xLow, 125, xHigh, 145, "beam time [day]", Form("sector %d #pi^{0} peak [MeV]", sector));
		TGraphErrors * peakBefore = peakVsTime(before, sector, 12);
		TGraphErrors * peakAfter = peakVsTime(after, sector, 12);
		styleGraph(peakBefore, kGray + 2, 24);
		styleGraph(peakAfter, kRed + 1, 20);
		peakBefore->Draw("P");
		peakAfter->Draw("P");
		pad += 2;
		if (pad > 8) break;
	}
}


// ---------------------------------------------------------------------------------------------------------------------
// 4 non-linearity and the tie

// data / sim - 1 per (E_min, E_max) bin of one tie pass, at the geometric mean of the two bin centres
TGraphErrors * tiePoints(TFile * summary)
{
	TGraphErrors * graph = new TGraphErrors();
	TH2D * ratio = summary ? (TH2D *) summary->Get("hPeakRatio") : nullptr;
	if (!ratio) return graph;

	for (Int_t minBin = 0; minBin < kEnergyBins; minBin++) {
		for (Int_t maxBin = minBin; maxBin < kEnergyBins; maxBin++) {
			if (ratio->GetBinError(minBin + 1, maxBin + 1) <= 0) continue;
			graph->SetPoint(graph->GetN(), TMath::Sqrt(binEnergy(minBin) * binEnergy(maxBin)), 100 * ratio->GetBinContent(minBin + 1, maxBin + 1));
			graph->SetPointError(graph->GetN() - 1, 0, 100 * ratio->GetBinError(minBin + 1, maxBin + 1));
		}
	}
	return graph;
}

void plotNonlinearity(TCanvas * canvas, Int_t firstPad)
{
	// applied curve
	canvas->cd(firstPad);
	drawFrame(100, 0.85, 1500, 1.15, "E [MeV]", "f(E)");
	TGraph * applied = new TGraph();
	for (const std::vector<Double_t> & row : readTable(gCorrDirectory + "/nonlinearity.txt")) {
		if (row.size() >= 2) applied->SetPoint(applied->GetN(), row[0], row[1]);
	}
	styleGraph(applied, kRed + 1, 1);
	applied->Draw("L");
	drawHorizontalLine(100, 1500, 1);

	// tie passes: data / sim - 1 per (E_min, E_max)
	canvas->cd(firstPad + 1);
	drawFrame(100, -10, 1000, 10, "E [MeV]", "m_{data} / m_{sim} - 1 [%]");
	drawHorizontalLine(100, 1000, 0);
	TLegend * legend = newLegend(0.55, 0.7, 0.88, 0.88);
	for (Int_t pass = 1; pass <= gTiePasses; pass++) {
		TString name = gWorkDirectory + Form("/escale_%d_summary.root", pass);
		if (gSystem->AccessPathName(name)) continue;
		TGraphErrors * points = tiePoints(TFile::Open(name));
		styleGraph(points, kColors[(pass - 1) % 6], 19 + pass);
		points->Draw("P");
		legend->AddEntry(points, Form("pass %d", pass), "p");
	}
	legend->Draw();
}


// ---------------------------------------------------------------------------------------------------------------------
// 5 final peak vs pt, E_min, opening angle; spectra; eta

void plotFinal(TCanvas * canvas, Int_t firstPad, Bool_t withSpectra)
{
	TFile * data = TFile::Open(gWorkDirectory + "/final.root");
	TFile * sim = gSimulationFill == "" || gSystem->AccessPathName(gSimulationFill) ? nullptr : TFile::Open(gSimulationFill);

	const std::vector<Double_t> ptEdges = { 100, 200, 300, 400, 500, 600, 700, 800, 1000 };
	const std::vector<Double_t> angleEdges = { 8, 12, 16, 20, 24, 28, 34, 40, 50, 60, 80 };

	for (Int_t panel = 0; panel < 3; panel++) {
		canvas->cd(firstPad + panel);
		TGraphErrors * dataPeaks, * simPeaks;
		if (panel == 0) {
			drawFrame(100, 125, 1000, 150, "p_{t} [MeV/c]", "#pi^{0} peak [MeV]");
			dataPeaks = peakVsX(data, "hPt", ptEdges, kFALSE);
			simPeaks = peakVsX(sim, "hPt", ptEdges, kTRUE);
		} else if (panel == 1) {
			drawFrame(100, 125, 1000, 150, "E_{min} [MeV]", "#pi^{0} peak [MeV]");
			dataPeaks = peakVsEnergyMin(data, kFALSE);
			simPeaks = peakVsEnergyMin(sim, kTRUE);
		} else {
			drawFrame(8, 125, 80, 150, "opening angle [deg]", "#pi^{0} peak [MeV]");
			dataPeaks = peakVsX(data, "hAng", angleEdges, kFALSE);
			simPeaks = peakVsX(sim, "hAng", angleEdges, kTRUE);
		}
		styleGraph(dataPeaks, kRed + 1, 20);
		styleGraph(simPeaks, kBlue + 1, 21);
		drawHorizontalLine(panel == 2 ? 8 : 100, panel == 2 ? 80 : 1000, kMassPi0);
		if (dataPeaks->GetN()) dataPeaks->Draw("P");
		if (simPeaks->GetN()) simPeaks->Draw("P");
		if (panel == 0) {
			TLegend * legend = newLegend(0.15, 0.75, 0.5, 0.88);
			legend->AddEntry(dataPeaks, "data", "p");
			legend->AddEntry(simPeaks, "sim, true pairs", "p");
			legend->Draw();
		}
	}
	if (!withSpectra) return;

	// integrated same - mixed before / after
	canvas->cd(firstPad + 3);
	TFile * before = openFirstIteration(".root");
	TH1D * spectrumBefore = subtractedSpectrum(before, "hSame", "hMix", "before", 220, 290);
	TH1D * spectrumAfter = subtractedSpectrum(data, "hSame", "hMix", "after", 220, 290);
	if (spectrumBefore && spectrumAfter) {
		spectrumAfter->SetLineColor(kRed + 1);
		spectrumBefore->SetLineColor(kGray + 2);
		spectrumAfter->GetXaxis()->SetRangeUser(40, 290);
		spectrumAfter->GetXaxis()->SetTitle("M_{#gamma#gamma} [MeV]");
		spectrumAfter->GetYaxis()->SetTitle("same - mixed");
		spectrumAfter->Draw("hist");
		spectrumBefore->Draw("hist same");
		TLegend * legend = newLegend(0.6, 0.75, 0.88, 0.88);
		legend->AddEntry(spectrumBefore, "before", "l");
		legend->AddEntry(spectrumAfter, "after", "l");
		legend->Draw();
	}

	// eta region: both photons > 200 MeV, <= 2 cells; mixed normalised at 700-950 MeV
	canvas->cd(firstPad + 4);
	TH1D * eta = subtractedSpectrum(data, "hEtaCleanSame", "hEtaCleanMix", "eta", 700, 950);
	if (eta) {
		eta->Rebin(2);
		eta->GetXaxis()->SetRangeUser(350, 800);
		eta->GetXaxis()->SetTitle("M_{#gamma#gamma} [MeV]");
		eta->GetYaxis()->SetTitle("same - mixed");
		eta->SetLineColor(kRed + 1);
		eta->Draw("hist");
		TLine * line = new TLine(547.86, eta->GetMinimum(), 547.86, eta->GetMaximum());
		line->SetLineStyle(2);
		line->Draw();
	}
}


// ---------------------------------------------------------------------------------------------------------------------

Int_t makeQaPlots(TString work, TString corr, TString simFill, TString out, TString beamTime, Int_t tiePasses)
{
	gTiePasses = tiePasses;
	gWorkDirectory = work;
	gCorrDirectory = corr;
	gSimulationFill = simFill;
	gStyle->SetOptStat(0);
	gStyle->SetOptTitle(0);
	gStyle->SetPalette(kBird);
	gSystem->mkdir(out, kTRUE);

	TCanvas * convergenceCanvas = new TCanvas("qa1", "", 1500, 450);
	convergenceCanvas->Divide(3, 1);
	plotConvergence(convergenceCanvas, 1);
	convergenceCanvas->SaveAs(out + "/qa_convergence.png");

	TCanvas * cellsCanvas = new TCanvas("qa2", "", 1500, 900);
	cellsCanvas->Divide(3, 2);
	plotCells(cellsCanvas);
	cellsCanvas->SaveAs(out + "/qa_cells.png");

	TCanvas * timeCanvas = new TCanvas("qa3", "", 1500, 900);
	timeCanvas->Divide(4, 2);
	plotTime(timeCanvas);
	timeCanvas->SaveAs(out + "/qa_time.png");

	TCanvas * nonlinearityCanvas = new TCanvas("qa4", "", 1000, 450);
	nonlinearityCanvas->Divide(2, 1);
	plotNonlinearity(nonlinearityCanvas, 1);
	nonlinearityCanvas->SaveAs(out + "/qa_nonlinearity.png");

	TCanvas * finalCanvas = new TCanvas("qa5", "", 1500, 900);
	finalCanvas->Divide(3, 2);
	plotFinal(finalCanvas, 1, kTRUE);
	finalCanvas->SaveAs(out + "/qa_final.png");

	// one-page summary
	TCanvas * summaryCanvas = new TCanvas("qaSummary", "", 1600, 1000);
	summaryCanvas->Divide(4, 2);
	plotConvergence(summaryCanvas, 1);
	plotNonlinearity(summaryCanvas, 4);
	plotFinal(summaryCanvas, 6, kFALSE);
	summaryCanvas->cd(0);
	TString label = beamTime;
	const Table alpha = readTable(corr + "/low_cell_alpha.txt");
	if (!alpha.empty()) label += Form("   #alpha_{soft} = %.2f", alpha[0][0]);
	TLatex * text = new TLatex(0.005, 0.995, label);
	text->SetNDC();
	text->SetTextAlign(13);
	text->SetTextSize(0.018);
	text->Draw();
	summaryCanvas->SaveAs(out + "/qa_summary.pdf");

	std::cout << "makeQaPlots: " << beamTime << " -> " << out << std::endl;
	return 0;
}
