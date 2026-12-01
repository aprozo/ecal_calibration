// ToT curves of the cells from identified leptons: E = a0 + exp(a1 + a2*ToT).
// The ToT peak is taken in slices of the lepton momentum and the inverse curve is fitted,
//   ToT(p) = T300 + s*ln((p - a0)/(300 - a0)),   a2 = 1/s,   a1 = ln(300 - a0) - T300/s.
// Cells with few points take a0 (below four points also s) from the sector median.
// A cell whose ToT at fixed momentum moves in time gets its own curve for that period (gain period).
// Leptons lose energy in the RPC in front of the ECAL: with a loss table the momentum is replaced by the
// photon energy that gives the same signal, p*R(p). Without it the curves are low by that loss.

const Int_t kMomentumBins = 14;
const Double_t kMomentumEdges[kMomentumBins + 1] = { 60, 100, 140, 180, 220, 260, 300, 350, 400, 460, 530, 620, 740, 900, 1300 };
const Int_t kSliceEntriesMin = 40;        // leptons in a momentum slice
const Int_t kPointsMin = 5;               // slices for a free fit
const Double_t kTimeBinDays = 0.25;       // gain monitor
const Double_t kMonitorMomentumLow = 150, kMonitorMomentumHigh = 300;   // [MeV/c]
const Double_t kGainJump = 80;            // ToT shift that starts a gain period
const Int_t kTimeBinEntriesMin = 25;      // leptons in a time bin of the monitor
const Int_t kPeriodEntriesMin = 800;      // leptons for the curve of a gain period
const Double_t kLeptonMatchQuality = 1.5, kLeptonRichQuality = 1.2;

// one curve: a cell in its normal state (timeStart = timeEnd = 0) or in a gain period
struct ToTSlot {
	Int_t cell;
	Double_t timeStart, timeEnd;
	TH2F * totVsMomentum;
	Double_t momentumSum[kMomentumBins], entries[kMomentumBins];
	TGraphErrors * points;
	Double_t tot300, slope, a0;
	Int_t status;                         // 0 no fit, 1 free fit, 2 a0 of the sector
};

// peak of a ToT distribution: Gaussian around the mode, range iterated to +-1.5 sigma
Bool_t totPeak(TH1D * histogram, Double_t & mean, Double_t & error)
{
	if (histogram->GetEntries() < kSliceEntriesMin) return kFALSE;

	TH1D * smooth = (TH1D *) histogram->Clone("smooth");
	smooth->Rebin(2);
	smooth->Smooth(1);
	Double_t peak = smooth->GetBinCenter(smooth->GetMaximumBin()), sigma = 60;
	delete smooth;

	TF1 gauss("gauss", "gaus", 100, 1500);
	for (Int_t iteration = 0; iteration < 3; iteration++) {
		gauss.SetParameters(histogram->GetBinContent(histogram->FindBin(peak)), peak, sigma);
		gauss.SetParLimits(2, 10, 250);
		TFitResultPtr result = histogram->Fit(&gauss, "QNLS", "", peak - 1.5 * sigma, peak + 1.5 * sigma);
		if (!(result.Get() && result->IsValid())) return kFALSE;
		peak = gauss.GetParameter(1);
		sigma = gauss.GetParameter(2);
	}
	if (peak < 150 || peak > 1450 || sigma >= 249) return kFALSE;

	mean = peak;
	error = TMath::Max(gauss.GetParError(1), 2.);
	return kTRUE;
}

// parameters: T300, s, a0
Double_t totOfMomentum(Double_t * x, Double_t * parameter)
{
	const Double_t above = x[0] - parameter[2];
	if (above <= 0) return 0;
	return parameter[0] + parameter[1] * TMath::Log(above / (300. - parameter[2]));
}

Int_t fitToTCurves(TString treeList, TString outDir, TString summaryFile, TString dayRange, TString lossFile)
{
	Double_t timeStart, timeEnd;
	if (sscanf(dayRange.Data(), "%lf,%lf", &timeStart, &timeEnd) != 2 || timeEnd <= timeStart) {
		std::cout << "totcurves: day range " << dayRange << std::endl;
		return 1;
	}

	// photon energy with the same signal as a lepton of momentum p: p * R(p), table "p_low p_high R"
	const Table loss = lossFile == "" ? Table() : readTable(lossFile);
	if (lossFile != "" && loss.empty()) {
		std::cout << "totcurves: no " << lossFile << std::endl;
		return 1;
	}
	auto photonEnergy = [&](Double_t momentum) {
		if (loss.empty()) return momentum;
		size_t row = 0;
		while (row + 1 < loss.size() && momentum >= loss[row][1]) row++;
		return momentum * loss[row][2];
	};
	std::cout << "totcurves: " << (loss.empty() ? "no RPC loss table, momentum used as energy" : "momentum converted to photon energy") << std::endl;

	TChain chain("lep");
	std::ifstream list(treeList.Data());
	std::string treeFile;
	while (list >> treeFile) chain.AddFile(treeFile.c_str());
	LeptonRow lepton;
	lepton.read(chain);
	const Long64_t nLeptons = chain.GetEntries();
	if (nLeptons == 0) {
		std::cout << "totcurves: no leptons in " << treeList << std::endl;
		return 1;
	}
	auto good = [&]() {
		return lepton.size == 1 && lepton.sector < 6 && lepton.cell < kCellsPerSector && lepton.matchQuality < kLeptonMatchQuality &&
		       lepton.richQuality < kLeptonRichQuality && lepton.momentum >= kMomentumEdges[0] && lepton.momentum < kMomentumEdges[kMomentumBins];
	};

	TFile * summary = TFile::Open(summaryFile, "RECREATE");

	// gain monitor: ToT of 150-300 MeV/c leptons vs beam time
	const Int_t nTimeBins = TMath::Max(1, TMath::Nint((timeEnd - timeStart) / kTimeBinDays));
	std::vector<TH2F *> monitor(kCells);
	for (Int_t cell = 0; cell < kCells; cell++) {
		monitor[cell] = new TH2F(Form("hTotTime_%d", cell), ";beam time [day];ToT", nTimeBins, timeStart, timeEnd, 70, 100, 1500);
	}
	for (Long64_t entry = 0; entry < nLeptons; entry++) {
		chain.GetEntry(entry);
		if (!good() || lepton.momentum < kMonitorMomentumLow || lepton.momentum > kMonitorMomentumHigh) continue;
		monitor[kCellsPerSector * lepton.sector + lepton.cell]->Fill(lepton.beamTime, lepton.tot);
	}

	std::vector<ToTSlot> slots;
	std::vector<std::vector<Int_t>> cellSlots(kCells);   // first: normal state
	auto newSlot = [&](Int_t cell, Double_t start, Double_t end) {
		ToTSlot slot;
		slot.cell = cell;
		slot.timeStart = start;
		slot.timeEnd = end;
		slot.status = 0;
		slot.points = nullptr;
		slot.tot300 = slot.slope = slot.a0 = 0;
		for (Int_t bin = 0; bin < kMomentumBins; bin++) slot.momentumSum[bin] = slot.entries[bin] = 0;
		TString name = Form("hTotMom_%d", cell);
		if (end > start) name += Form("_t%.2f", start);
		slot.totVsMomentum = new TH2F(name, ";p [MeV/c];ToT", kMomentumBins, kMomentumEdges, 140, 100, 1500);
		cellSlots[cell].push_back(slots.size());
		slots.push_back(slot);
	};

	// gain periods: time bins whose median ToT is away from the median of the cell
	for (Int_t cell = 0; cell < kCells; cell++) {
		newSlot(cell, 0, 0);
		TH2F * histogram = monitor[cell];
		if (histogram->GetEntries() < 500) continue;

		std::vector<Double_t> binMedian(nTimeBins, -1), filled;
		const Double_t half = 0.5;
		for (Int_t bin = 1; bin <= nTimeBins; bin++) {
			TH1D * projection = histogram->ProjectionY("projection", bin, bin);
			if (projection->GetEntries() >= kTimeBinEntriesMin) {
				projection->GetQuantiles(1, &binMedian[bin - 1], &half);
				filled.push_back(binMedian[bin - 1]);
			}
			delete projection;
		}
		if (filled.size() < 4) continue;
		const Double_t reference = TMath::Median(filled.size(), filled.data());

		Int_t first = -1;
		for (Int_t bin = 0; bin <= nTimeBins; bin++) {
			const Bool_t away = bin < nTimeBins && binMedian[bin] > 0 && TMath::Abs(binMedian[bin] - reference) > kGainJump;
			const Bool_t empty = bin < nTimeBins && binMedian[bin] < 0;
			if (away && first < 0) first = bin;
			if (first >= 0 && !away && !empty) {
				newSlot(cell, timeStart + first * (timeEnd - timeStart) / nTimeBins, timeStart + bin * (timeEnd - timeStart) / nTimeBins);
				first = -1;
			}
		}
		histogram->Write();
	}
	auto slotOf = [&](Int_t cell, Double_t beamTime) {
		for (size_t index = 1; index < cellSlots[cell].size(); index++) {
			const ToTSlot & slot = slots[cellSlots[cell][index]];
			if (beamTime >= slot.timeStart && beamTime < slot.timeEnd) return cellSlots[cell][index];
		}
		return cellSlots[cell][0];
	};

	// ToT vs energy per slot
	for (Long64_t entry = 0; entry < nLeptons; entry++) {
		chain.GetEntry(entry);
		if (!good()) continue;
		ToTSlot & slot = slots[slotOf(kCellsPerSector * lepton.sector + lepton.cell, lepton.beamTime)];
		const Double_t energy = photonEnergy(lepton.momentum);
		const Int_t bin = slot.totVsMomentum->GetXaxis()->FindBin(energy) - 1;
		if (bin < 0 || bin >= kMomentumBins) continue;
		slot.totVsMomentum->Fill(energy, lepton.tot);
		slot.momentumSum[bin] += energy;
		slot.entries[bin]++;
	}

	// fits: free, then with the a0 (and slope) of the sector for the cells that failed
	TF1 curve("curve", totOfMomentum, 50, 1300, 3);
	for (Int_t pass = 0; pass < 2; pass++) {
		Double_t sectorA0[6], sectorSlope[6];
		for (Int_t sector = 0; sector < 6; sector++) {
			std::vector<Double_t> a0, slope;
			for (const ToTSlot & slot : slots) {
				if (slot.cell / kCellsPerSector != sector || slot.status != 1) continue;
				a0.push_back(slot.a0);
				slope.push_back(slot.slope);
			}
			sectorA0[sector] = a0.empty() ? -300 : TMath::Median(a0.size(), a0.data());
			sectorSlope[sector] = slope.empty() ? 700 : TMath::Median(slope.size(), slope.data());
		}

		for (ToTSlot & slot : slots) {
			const Int_t sector = slot.cell / kCellsPerSector;
			if (pass == 0) {
				slot.points = new TGraphErrors();
				slot.points->SetName(TString(slot.totVsMomentum->GetName()).ReplaceAll("hTotMom", "gTotMom"));
				for (Int_t bin = 0; bin < kMomentumBins; bin++) {
					TH1D * projection = slot.totVsMomentum->ProjectionY("projection", bin + 1, bin + 1);
					Double_t mean, error;
					if (totPeak(projection, mean, error)) {
						const Int_t point = slot.points->GetN();
						slot.points->SetPoint(point, slot.momentumSum[bin] / slot.entries[bin], mean);
						slot.points->SetPointError(point, 0, error);
					}
					delete projection;
				}
			}
			TGraphErrors * points = slot.points;
			if (slot.status == 1 || points->GetN() < 2) continue;
			if (pass == 0 && points->GetN() < kPointsMin) continue;

			curve.SetParameters(points->Eval(300), pass == 0 ? 700 : sectorSlope[sector], pass == 0 ? -300 : sectorA0[sector]);
			curve.SetParLimits(1, 200, 2500);
			if (pass == 0) curve.SetParLimits(2, -900, 40);
			else {
				curve.FixParameter(2, sectorA0[sector]);
				if (points->GetN() < 4) curve.FixParameter(1, sectorSlope[sector]);
			}
			TFitResultPtr result = points->Fit(&curve, "QNS", "", points->GetX()[0] - 1, points->GetX()[points->GetN() - 1] + 1);
			curve.ReleaseParameter(1);
			curve.ReleaseParameter(2);
			const Bool_t atLimit = pass == 0 && (curve.GetParameter(2) < -890 || curve.GetParameter(2) > 39 || curve.GetParameter(1) < 205 || curve.GetParameter(1) > 2490);
			if (!(result.Get() && result->IsValid()) || atLimit) continue;

			slot.tot300 = curve.GetParameter(0);
			slot.slope = curve.GetParameter(1);
			slot.a0 = curve.GetParameter(2);
			slot.status = pass + 1;
			points->GetListOfFunctions()->Add(curve.Clone(TString(points->GetName()).ReplaceAll("gTotMom", "fit")));
		}
	}

	// tables: curve of each cell (HEmcCalPar ASCII columns) and the gain periods
	std::ofstream base((outDir + "/tot_base.txt").Data());
	base << "# sector position TdcSlope TdcOffset a0[MeV] a1 a2[1/ns] status   status: 0 no fit, 1 free fit, 2 a0 of the sector\n[EmcCalPar]\n";
	std::ofstream periods((outDir + "/tot_base_periods_orig.txt").Data());
	periods << "# sector position t0 t1 a0 a1 a2   a2 = 0: no curve in the period\n";

	Int_t nFree = 0, nSector = 0, nNone = 0, nPeriods = 0, nPeriodsWithout = 0;
	for (ToTSlot & slot : slots) {
		const Int_t sector = slot.cell / kCellsPerSector, position = slot.cell % kCellsPerSector;
		if (slot.totVsMomentum->GetEntries() > 0) {
			slot.totVsMomentum->Write();
			slot.points->Write();
		}
		Double_t a0 = 0, a1 = 0, a2 = 0;
		if (slot.status) {
			a0 = slot.a0;
			a2 = 1. / slot.slope;
			a1 = TMath::Log(300. - slot.a0) - slot.tot300 / slot.slope;
		}
		if (slot.timeEnd > slot.timeStart) {
			const Bool_t fitted = slot.status > 0 && slot.totVsMomentum->GetEntries() >= kPeriodEntriesMin;
			if (!fitted) a0 = a1 = a2 = 0;
			periods << Form("%d %d %.4f %.4f %.8g %.8g %.8g\n", sector, position, slot.timeStart, slot.timeEnd, a0, a1, a2);
			nPeriods++;
			if (!fitted) nPeriodsWithout++;
			continue;
		}
		if (slot.status == 1) nFree++;
		else if (slot.status == 2) nSector++;
		else nNone++;
		base << Form("%d %d 1 0 %.8g %.8g %.8g %d\n", sector, position, a0, a1, a2, slot.status);
	}
	summary->Close();

	std::cout << Form("totcurves: %lld leptons; cells: %d free fits, %d with the a0 of the sector, %d without; %d gain periods (%d without a curve)",
	                  nLeptons, nFree, nSector, nNone, nPeriods, nPeriodsWithout)
	          << std::endl;
	return nFree + nSector > 0 ? 0 : 1;
}
