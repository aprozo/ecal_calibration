// Export of the calibration.
//
// 1. HEmcCalPar ASCII of the DST production with the pi0 cell factors folded in:
//   exportCalibration hydra <allParam.root> <dst_day1.root,dst_day2.root,...> <corr dir> <out dir> <name> <beam time>
// One DST per day selects the HEmcCalPar version of its run; consecutive days with the same version form a period.
// Writes <out>/EmcCalPar_<name>.txt (one version) or EmcCalPar_<name>_p<n>.txt (several), and <out>/tot_periods.txt.
// Per cell, with the factor c:  E = AdcPar0 + exp(AdcPar1 + AdcPar2*TdcSlope*ToT) -> c*E:  AdcPar0' = c*AdcPar0,
// AdcPar1' = AdcPar1 + ln c; the time walk (feb22+) uses the same E: Twc1' = Twc1/c, Twc2' = Twc2*sqrt(c) keep it unchanged
// (exact below the 600 MeV cap of the walk energy).
//
// 2. Calibration parameters for offline analyses and the private hydra libEmc (EcalPi0PeakCalibration.h):
//   exportCalibration tables <corr dir> <hydra dir with tot_periods.txt> <out>/<name>
// Writes the text directory <out> and <out>.root (made from the text tables, so both give identical numbers):
//   tot_curves.txt / hToTPar0..2               E_cell = p0 + exp(p1 + p2*ToT), ToT = HEmcCal::getWidth, pi0 factor c folded in:
//                                              p0 = c*AdcPar0, p1 = AdcPar1 + ln c, p2 = AdcPar2*TdcSlope
//   several HEmcCalPar versions:               tot_curves.txt / hToTPar0..2 = first one; tot_curves_p<n>.txt / hToTPar<k>_p<n>
//                                              per version, tot_periods.txt / hToTPeriodStart = first day of each version
//   own ToT base (tot_base.txt in the corr dir, mar19): c folded in here; tot_curves_periods.txt / ntToTPeriods (gain periods
//                                              per cell), cell_energy.txt / lowCellAlpha, cellThreshold (non-leading cells)
//   time_dependence_sector.txt / hSectorTimeScale_sec<s>
//   nonlinearity.txt / gNonlinearity
//   cell_status.txt / hCellStatus             information only: 0 own pi0 fit, 1 median factor, 2 dead, 3 hot
#include "../common/CalibrationTools.h"
#include "../common/BeamTime.h"
#include "hades.h"
#include "hruntimedb.h"
#include "hparrootfileio.h"
#include "hemccalpar.h"
#include "hemcdetector.h"
#include "hdst.h"
#include "TTree.h"
#include "TH2D.h"
#include "TGraph.h"
#include "TSystem.h"
#include "TNtupleD.h"
#include "TParameter.h"
#include "TObjArray.h"
#include "TObjString.h"


// ---------------------------------------------------------------------------------------------------------------------
// 1. HEmcCalPar ASCII

// HEmcCalPar of one cell
struct CellParameters {
	Double_t tdcSlope, tdcOffset, adcPar[3], twcPar[3];
};

// one HEmcCalPar version: first day, run and the cells (by cell id)
struct ParameterPeriod {
	Int_t run;
	Double_t day;
	std::vector<CellParameters> cells;
};

Int_t runOfDst(const TString & dst)
{
	TFile * file = TFile::Open(dst);
	TTree * tree = file ? (TTree *) file->Get("T") : nullptr;
	Int_t run = 0;
	if (tree && tree->Draw("EventHeader.fEventRunNumber", "", "goff", 1) == 1) run = (Int_t) tree->GetV1()[0];
	delete file;
	return run;
}

Bool_t sameToTParameters(const CellParameters & first, const CellParameters & second)
{
	return first.adcPar[0] == second.adcPar[0] && first.adcPar[1] == second.adcPar[1] && first.adcPar[2] == second.adcPar[2] && first.tdcSlope == second.tdcSlope;
}

Int_t exportHydra(TString parFile, TString dsts, TString corr, TString outDir, TString name, TString beamTime)
{
	if (beamTimeId(beamTime) < 0) {
		std::cout << "exportHydra: unknown beam time " << beamTime << std::endl;
		return 1;
	}
	Hades * hades = new Hades;
	hades->setBeamTimeID((HADES::eBeamTime) beamTimeId(beamTime));
	Int_t modules[6][4] = { { 1, 1, 1, 1 }, { 1, 1, 1, 1 }, { 1, 1, 1, 1 }, { 1, 1, 1, 1 }, { 1, 1, 1, 1 }, { 1, 1, 1, 1 } };
	HDst::setupSpectrometer(beamTime, modules, "emc");
	HRuntimeDb * rtdb = hades->getRuntimeDb();
	HParRootFileIo * input = new HParRootFileIo;
	input->open((Text_t *) parFile.Data(), "READ");
	rtdb->setFirstInput(input);
	HEmcCalPar * calPar = (HEmcCalPar *) rtdb->getContainer("EmcCalPar");

	// HEmcCalPar of each day; a new period when the ToT parameters change
	std::vector<ParameterPeriod> periods;
	TObjArray * files = dsts.Tokenize(",");
	for (Int_t fileIndex = 0; fileIndex < files->GetEntries(); fileIndex++) {
		const TString dst = ((TObjString *) files->At(fileIndex))->GetString();
		const Int_t run = runOfDst(dst);
		if (!run || !rtdb->initContainers(run)) {
			std::cout << "exportHydra: no HEmcCalPar for " << dst << std::endl;
			continue;
		}

		ParameterPeriod period;
		period.run = run;
		period.day = TString(TString(gSystem->BaseName(dst))(4, 3)).Atof();   // be<yy><ddd>...
		period.cells.resize(kCells);
		for (Int_t sector = 0; sector < 6; sector++) {
			for (Int_t position = 0; position < kCellsPerSector; position++) {
				HEmcCalParCell & cell = (*calPar)[sector][HEmcDetector::getCellFromPosition(position)];
				CellParameters & parameters = period.cells[kCellsPerSector * sector + position];
				parameters.tdcSlope = cell.getTdcSlope();
				parameters.tdcOffset = cell.getTdcOffset();
				parameters.adcPar[0] = cell.getAdcPar0();
				parameters.adcPar[1] = cell.getAdcPar1();
				parameters.adcPar[2] = cell.getAdcPar2();
				parameters.twcPar[0] = cell.getTwcPar0();
				parameters.twcPar[1] = cell.getTwcPar1();
				parameters.twcPar[2] = cell.getTwcPar2();
			}
		}

		if (periods.empty()) {
			std::cout << Form("exportHydra: HEmcCalPar of run %d (day %.0f)", run, period.day) << std::endl;
			periods.push_back(period);
			continue;
		}

		// cells that changed, and their energy change at 300 MeV
		Int_t nChanged = 0;
		std::vector<Double_t> changes;
		for (Int_t cell = 0; cell < kCells; cell++) {
			const CellParameters & before = periods.back().cells[cell];
			const CellParameters & now = period.cells[cell];
			if (sameToTParameters(before, now)) continue;
			nChanged++;
			if (before.adcPar[2] * before.tdcSlope > 0 && before.adcPar[0] < 300) {
				const Double_t tot = (TMath::Log(300. - before.adcPar[0]) - before.adcPar[1]) / (before.adcPar[2] * before.tdcSlope);
				changes.push_back(TMath::Abs((now.adcPar[0] + TMath::Exp(now.adcPar[1] + now.adcPar[2] * now.tdcSlope * tot)) / 300. - 1));
			}
		}

		if (nChanged == 0) {
			std::cout << Form("exportHydra: day %.0f (run %d): same ToT parameters", period.day, run) << std::endl;
			continue;
		}
		std::cout << Form("exportHydra: WARNING new HEmcCalPar version from day %.0f (run %d): %d cells differ, at 300 MeV |dE/E| median %.3f", period.day, run, nChanged, median(changes)) << std::endl;
		periods.push_back(period);
	}
	if (periods.empty()) {
		std::cout << "exportHydra: no parameters, nothing written" << std::endl;
		return 1;
	}

	// pi0 factors
	Double_t factor[kCells];
	for (Int_t cell = 0; cell < kCells; cell++) factor[cell] = 1;
	readCellValues(corr + "/pi0_cell_factors.txt", factor);

	// one ASCII file per period
	gSystem->mkdir(outDir, kTRUE);
	std::ofstream periodList((outDir + "/tot_periods.txt").Data());
	periodList << "# HEmcCalPar versions of the beam time: period first_day run file\n";
	for (size_t index = 0; index < periods.size(); index++) {
		const ParameterPeriod & period = periods[index];
		TString fileName = Form("EmcCalPar_%s.txt", name.Data());
		if (periods.size() > 1) fileName = Form("EmcCalPar_%s_p%zu.txt", name.Data(), index);
		periodList << Form("%zu %.0f %d %s\n", index, period.day, period.run, fileName.Data());

		std::ofstream out((outDir + "/" + fileName).Data());
		out << "##############################################################################\n"
		       "# Class:   HEmcCalPar\n";
		out << Form("# Context: %s, version for run %d (from day %.0f), with the pi0-peak cell factors of %s\n", gSystem->BaseName(parFile), period.run, period.day, corr.Data());
		out << "# sector(0...5)   position(0...162)   TdcSlope  TdcOffset  AdcPar0  AdcPar1  AdcPar2  Twc0  Twc1  Twc2\n"
		       "##############################################################################\n[EmcCalPar]\n";
		for (Int_t cell = 0; cell < kCells; cell++) {
			const CellParameters & parameters = period.cells[cell];
			const Double_t cellFactor = factor[cell];
			out << Form("%d %d %.7g %.7g %.7g %.7g %.7g %.7g %.7g %.7g\n", cell / kCellsPerSector, cell % kCellsPerSector, parameters.tdcSlope, parameters.tdcOffset,
			            parameters.adcPar[0] * cellFactor, parameters.adcPar[1] + TMath::Log(cellFactor), parameters.adcPar[2],
			            parameters.twcPar[0], parameters.twcPar[1] / cellFactor, parameters.twcPar[2] * TMath::Sqrt(cellFactor));
		}
		out << "##############################################################################\n";
	}
	std::cout << "exportHydra: " << periods.size() << " HEmcCalPar version(s) written to " << outDir << std::endl;
	return 0;
}


// ---------------------------------------------------------------------------------------------------------------------
// 2. parameters for offline analyses

// table of the export; a missing file is reported
Table readExportTable(const TString & fileName, const char * startAfter = nullptr)
{
	if (gSystem->AccessPathName(fileName)) std::cout << "export: missing " << fileName << std::endl;
	return readTable(fileName, startAfter);
}

// HEmcCalPar version: first day and its ASCII file
struct ParameterVersion {
	Double_t day;
	TString file;
};

// tot_curves[_p<n>].txt from an HEmcCalPar ASCII file; factor: pi0 factors to fold in (nullptr: already folded in)
void writeToTCurves(const TString & fileName, const ParameterVersion & version, Bool_t multipleVersions, const Double_t * factor)
{
	std::ofstream out(fileName.Data());
	TString versionText = "";
	if (multipleVersions) versionText = Form("; HEmcCalPar version from day %.0f", version.day);
	out << "# sector position p0[MeV] p1 p2[1/ns]   E_cell = p0 + exp(p1 + p2*ToT), ToT = HEmcCal::getWidth() [ns], pi0 factor folded in" << versionText << "\n";

	// sector position TdcSlope TdcOffset AdcPar0 AdcPar1 AdcPar2 ...
	for (const std::vector<Double_t> & row : readExportTable(version.file, "[EmcCalPar]")) {
		if (row.size() < 7) continue;
		const Double_t cellFactor = factor ? factor[(Int_t) row[0] * kCellsPerSector + (Int_t) row[1]] : 1;
		out << Form("%d %d %.10g %.10g %.10g\n", (Int_t) row[0], (Int_t) row[1], cellFactor * row[4], row[5] + TMath::Log(cellFactor), row[6] * row[2]);
	}
}

// ToT curves of a table into three histograms hToTPar<k><suffix>
void writeToTHistograms(const TString & fileName, const TString & suffix, const TString & titleSuffix)
{
	const char * title[3] = { "p0 [MeV]", "p1", "p2 [1/ns]" };
	const Table rows = readExportTable(fileName);
	for (Int_t parameter = 0; parameter < 3; parameter++) {
		TH2D * histogram = new TH2D(Form("hToTPar%d%s", parameter, suffix.Data()), Form("E = p0 + exp(p1 + p2*ToT): %s%s;sector;cell position", title[parameter], titleSuffix.Data()),
		                            6, -0.5, 5.5, kCellsPerSector, -0.5, 162.5);
		for (const std::vector<Double_t> & row : rows) histogram->SetBinContent((Int_t) row[0] + 1, (Int_t) row[1] + 1, row[2 + parameter]);
	}
}

Int_t exportParameters(TString corr, TString hydraDir, TString out)
{
	gSystem->mkdir(out, kTRUE);

	// HEmcCalPar versions (exportHydra), or the own ToT base of the corr dir
	std::vector<ParameterVersion> versions;
	std::ifstream periodsFile((hydraDir + "/tot_periods.txt").Data());
	std::string line;
	while (std::getline(periodsFile, line)) {
		if (line.empty() || line[0] == '#') continue;
		std::istringstream columns(line);
		Int_t period, run;
		Double_t day;
		std::string file;
		if (!(columns >> period >> day >> run >> file)) continue;
		ParameterVersion version = { day, hydraDir + "/" + file.c_str() };
		versions.push_back(version);
	}

	const Bool_t ownBase = versions.empty() && !gSystem->AccessPathName(corr + "/tot_base.txt");
	if (ownBase) {
		ParameterVersion base = { 0, corr + "/tot_base.txt" };
		versions.push_back(base);
	}
	if (versions.empty()) {
		std::cout << "export: no " << hydraDir << "/tot_periods.txt and no " << corr << "/tot_base.txt" << std::endl;
		return 1;
	}
	const Bool_t multipleVersions = versions.size() > 1;

	// pi0 factors and their status (0 own fit, 1 median)
	const Table factorRows = readExportTable(corr + "/pi0_cell_factors.txt");
	Double_t factor[kCells];
	Int_t status[kCells];
	for (Int_t cell = 0; cell < kCells; cell++) {
		factor[cell] = 1;
		status[cell] = 0;
	}
	for (const std::vector<Double_t> & row : factorRows) {
		if (row.size() < 4) continue;   // sector position factor status ...
		const Int_t cell = (Int_t) row[0] * kCellsPerSector + (Int_t) row[1];
		if (row[2] > 0) factor[cell] = row[2];
		status[cell] = row[3] == 0 ? 0 : 1;
	}

	// ToT curves: first version, then each version if there are several (the HEmcCalPar files of exportHydra hold the factors already)
	const Double_t * factorToFold = ownBase ? factor : nullptr;
	writeToTCurves(out + "/tot_curves.txt", versions[0], multipleVersions, factorToFold);
	if (multipleVersions) {
		for (size_t version = 0; version < versions.size(); version++) writeToTCurves(out + Form("/tot_curves_p%zu.txt", version), versions[version], kTRUE, factorToFold);
		gSystem->CopyFile(hydraDir + "/tot_periods.txt", out + "/tot_periods.txt", kTRUE);
	}

	// own base: gain periods (pi0 factor folded in) and the cell-level terms
	Table gainRows;   // sector position t_start t_end p0 p1 p2 status
	if (ownBase) {
		if (!gSystem->AccessPathName(corr + "/gain_period_exclusions.txt")) gSystem->CopyFile(corr + "/gain_period_exclusions.txt", out + "/gain_period_exclusions.txt", kTRUE);

		std::ofstream periodsTable((out + "/tot_curves_periods.txt").Data());
		periodsTable << "# sector position t_start t_end p0[MeV] p1 p2[1/ns] status   cell ToT curve in [t_start, t_end) (day of year + time of day), replaces\n"
		                "# tot_curves.txt there (gain period). status: 0 own curve, 4 excluded (p2 = 0: no usable lepton ToT calibration in the window,\n"
		                "# clusters with this cell not used there; gain_period_exclusions.txt)\n";
		for (const std::vector<Double_t> & row : readExportTable(corr + "/tot_base_periods.txt")) {
			if (row.size() < 7) continue;
			const Double_t cellFactor = factor[(Int_t) row[0] * kCellsPerSector + (Int_t) row[1]];
			const Bool_t usable = row[6] > 0;
			const std::vector<Double_t> gain = { row[0], row[1], row[2], row[3], usable ? cellFactor * row[4] : 0, usable ? row[5] + TMath::Log(cellFactor) : 0, row[6], row.size() > 7 ? row[7] : 0 };
			periodsTable << Form("%d %d %.4f %.4f %.10g %.10g %.10g %d\n", (Int_t) gain[0], (Int_t) gain[1], gain[2], gain[3], gain[4], gain[5], gain[6], (Int_t) gain[7]);
			gainRows.push_back(gain);
		}

		const Double_t alpha = requiredValue(corr + "/low_cell_alpha.txt");
		const Double_t threshold = requiredValue(corr + "/cell_threshold.txt");
		std::ofstream cellEnergy((out + "/cell_energy.txt").Data());
		cellEnergy << "# non-leading cells: E -> E*(1 - alpha*(1 - E/150)) below 150 MeV (soft-cell correction), then dropped below the threshold\n"
		              "# (threshold on E after the pi0 factor)\n# alpha threshold[MeV]\n";
		cellEnergy << Form("%.4g %.4g\n", alpha, threshold);
	}

	// cell status (information): pi0-factor status, overwritten by dead/hot
	for (const std::vector<Double_t> & row : readExportTable(corr + "/cell_status.txt")) {
		if (row.size() >= 3) status[(Int_t) row[0] * kCellsPerSector + (Int_t) row[1]] = (Int_t) row[2];
	}
	std::ofstream statusTable((out + "/cell_status.txt").Data());
	statusTable << "# sector position status   INFORMATION ONLY, NOT APPLIED: 0 own pi0 fit, 1 median pi0 factor (no stable own fit), 2 dead, 3 hot\n";
	for (Int_t cell = 0; cell < kCells; cell++) statusTable << cell / kCellsPerSector << " " << cell % kCellsPerSector << " " << status[cell] << "\n";
	statusTable.close();

	// sector time dependence and non-linearity
	std::ofstream timeTable((out + "/time_dependence_sector.txt").Data());
	timeTable << "# sector t_start t_end scale   sector energy scale vs beam time (day of year + time of day); 1 outside\n";
	for (const std::vector<Double_t> & row : readExportTable(corr + "/time_dependence_sector.txt")) {
		if (row.size() >= 4) timeTable << Form("%d %.4f %.4f %.5f\n", (Int_t) row[0], row[1], row[2], row[3]);
	}
	timeTable.close();

	std::ofstream nonlinearityTable((out + "/nonlinearity.txt").Data());
	nonlinearityTable << "# E[MeV] f   E = f(E1)*E1, E1 = cluster energy; linear interpolation, constant outside\n";
	for (const std::vector<Double_t> & row : readExportTable(corr + "/nonlinearity.txt")) {
		if (row.size() >= 2) nonlinearityTable << Form("%.6g %.6g\n", row[0], row[1]);
	}
	nonlinearityTable.close();

	// ROOT file from the text tables just written (gain periods: from the values above)
	TFile * rootFile = TFile::Open(out + ".root", "RECREATE");
	writeToTHistograms(out + "/tot_curves.txt", "", "");

	if (ownBase) {
		TNtupleD * ntPeriods = new TNtupleD("ntToTPeriods", "gain periods: cell curve in [t0, t1)", "sector:position:t0:t1:p0:p1:p2:status");
		for (const std::vector<Double_t> & gain : gainRows) ntPeriods->Fill(gain.data());

		const Table cellRows = readExportTable(out + "/cell_energy.txt");
		if (!cellRows.empty() && cellRows[0].size() >= 2) {
			(new TParameter<Double_t>("lowCellAlpha", cellRows[0][0]))->Write();
			(new TParameter<Double_t>("cellThreshold", cellRows[0][1]))->Write();
		}
	}

	if (multipleVersions) {
		TH1D * hPeriodStart = new TH1D("hToTPeriodStart", "HEmcCalPar versions;version;first day", versions.size(), -0.5, versions.size() - 0.5);
		for (size_t version = 0; version < versions.size(); version++) {
			hPeriodStart->SetBinContent(version + 1, versions[version].day);
			writeToTHistograms(out + Form("/tot_curves_p%zu.txt", version), Form("_p%zu", version), Form(", from day %.0f", versions[version].day));
		}
	}

	TH2D * hStatus = new TH2D("hCellStatus", "information only, not applied: 0 own pi0 fit, 1 median factor, 2 dead, 3 hot;sector;cell position", 6, -0.5, 5.5, kCellsPerSector, -0.5, 162.5);
	for (const std::vector<Double_t> & row : readExportTable(out + "/cell_status.txt")) hStatus->SetBinContent((Int_t) row[0] + 1, (Int_t) row[1] + 1, row[2]);

	// sector scale: one histogram per sector, bins = periods of the table
	std::map<Int_t, Table> sectorRows;
	for (const std::vector<Double_t> & row : readExportTable(out + "/time_dependence_sector.txt")) sectorRows[(Int_t) row[0]].push_back(row);
	for (const std::pair<const Int_t, Table> & sectorEntry : sectorRows) {
		const Int_t sector = sectorEntry.first;
		const Table & rows = sectorEntry.second;
		std::vector<Double_t> edges;
		for (size_t bin = 0; bin < rows.size(); bin++) {
			if (bin > 0 && rows[bin][1] != rows[bin - 1][2]) std::cout << "export: WARNING sector " << sector << ": gap at " << rows[bin][1] << std::endl;
			edges.push_back(rows[bin][1]);
		}
		edges.push_back(rows.back()[2]);
		TH1D * histogram = new TH1D(Form("hSectorTimeScale_sec%d", sector), Form("sector %d energy scale;beam time [day];g_{sector}", sector), edges.size() - 1, edges.data());
		for (size_t bin = 0; bin < rows.size(); bin++) histogram->SetBinContent(bin + 1, rows[bin][3]);
	}

	TGraph * gNonlinearity = new TGraph();
	gNonlinearity->SetName("gNonlinearity");
	gNonlinearity->SetTitle("non-linearity;E [MeV];f");
	for (const std::vector<Double_t> & row : readExportTable(out + "/nonlinearity.txt")) gNonlinearity->SetPoint(gNonlinearity->GetN(), row[0], row[1]);
	gNonlinearity->Write();

	rootFile->Write();
	rootFile->Close();
	std::cout << "export: " << out << " and " << out << ".root written" << std::endl;
	return 0;
}
