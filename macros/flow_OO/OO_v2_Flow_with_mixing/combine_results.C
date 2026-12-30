using namespace std;

void LoadStyle();
void SetGraph(TGraphErrors *, Color_t , double , int , double , bool );

struct gResults {
    vector<double> value, stat, syst;
};

gResults DrawResults(string, string, string, double, double, const std::array<int, 2>&, double , double );

void combine_results() {
    LoadStyle();
    string assocType = "std";
    string muonCut = "muonQualityCutsMUONStandalone"; // muonQualityCutsMUONStandalone, muonLowPt210SigmaPDCA
    string mixingType = "variant2ME_depth50"; // defaultME_depth_50, variant1ME_depth_50, variant2ME_depth_50, variant3ME_depth_50
    double minCentr = 0;
    double maxCentr = 20;

    /*double minPtBins[] = {0, 1, 0, 2, 4, 6, 2, 3, 4};
    double maxPtBins[] = {1, 2, 2, 4, 6, 8, 3, 4, 5};
    double valPtBins[] = {0.5, 1.5, 1.28, 2.87, 4.82, 6.84, 2.5, 3.5, 4.5};
    double systPtBins[] = {0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125};*/

    //double minPtBins[] = {0, 2, 4, 6};
    //double maxPtBins[] = {2, 4, 6, 8};
    double minPtBins[] = {0, 1, 4, 6};
    double maxPtBins[] = {1, 2, 6, 8};
    double valPtBins[] = {1.28, 2.87, 4.82, 6.84};
    double systPtBins[] = {0.125, 0.125, 0.125, 0.125};

    const int nPtBins = size(minPtBins);
    std::array<int, 2> rebins = {1, 2};
    gResults results[nPtBins];

    for (int iPt = 0;iPt < nPtBins;iPt++) {
        results[iPt] = DrawResults(muonCut, assocType, mixingType, minCentr, maxCentr, rebins, minPtBins[iPt], maxPtBins[iPt]);
    }

    std::vector <double> v2JpsiVals, v2JpsiStats, v2JpsiSysts;
    for (int iPt = 0;iPt < nPtBins;iPt++) {
        for (double val : results[iPt].value) {v2JpsiVals.push_back(val);}
        for (double val : results[iPt].stat) {v2JpsiStats.push_back(val);}
        for (double val : results[iPt].syst) {v2JpsiSysts.push_back(val);}
    }

    TGraphErrors *graV2JpsiStat = new TGraphErrors(nPtBins, valPtBins, &(v2JpsiVals[0]), 0, &(v2JpsiStats[0]));
    SetGraph(graV2JpsiStat, kRed+1, 1.5, 20, 1, true);

    TGraphErrors *graV2JpsiSyst = new TGraphErrors(nPtBins, valPtBins, &(v2JpsiVals[0]), systPtBins, &(v2JpsiSysts[0]));
    SetGraph(graV2JpsiSyst, kRed+1, 1.5, 20, 1, true);

    TLine *lineUnity = new TLine(0, 0, 8, 0);
    lineUnity->SetLineColor(kGray+2);
    lineUnity->SetLineWidth(2);
    lineUnity->SetLineStyle(kDashed);

    TLatex *latexTitle = new TLatex();
    latexTitle->SetTextSize(0.045);
    latexTitle->SetNDC();
    latexTitle->SetTextFont(42);

    TH2D *histGridV2JpsiOO = new TH2D("histGridV2JpsiOO", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{SP} {|#Delta#it{#eta}| > 1.7}", 100, 0, 8, 100, -0.10, 0.30);

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: Oxygen-Oxygen
    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    TCanvas *canvasV2JpsiOO = new TCanvas("canvasV2JpsiOO", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnity->Draw("SAME");
    graV2JpsiSyst->Draw("E2P");
    graV2JpsiStat->Draw("EP SAME");

    cout << "-------------------------" << endl;
    cout << "double v2JpsiOOFwdCentr020ValsEm[] = {";
    for (int iPt = 0;iPt < nPtBins;iPt++) {for (double val : results[iPt].value) {cout << val << (iPt == nPtBins-1 ? "};" : ", ");}}
    cout << endl;

    cout << "double v2JpsiOOFwdCentr020StatsEm[] = {";
    for (int iPt = 0;iPt < nPtBins;iPt++) {for (double val : results[iPt].stat) {cout << val << (iPt == nPtBins-1 ? "};" : ", ");}}
    cout << endl;

    cout << "double v2JpsiOOFwdCentr020SystsEm[] = {";
    for (int iPt = 0;iPt < nPtBins;iPt++) {for (double val : results[iPt].syst) {cout << val << (iPt == nPtBins-1 ? "};" : ", ");}}
    cout << endl;
}
///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
gResults DrawResults(string muonCut, string assocType, string mixingType, double minCentr, double maxCentr, const std::array<int, 2>& rebins, double minPtBin, double maxPtBin) {
    std::vector <double> jpsiV2s, errJpsiV2s;
    std::vector <string> trialNames;
    string dirPath = Form("systematics/%s_assoc/%s/%s/centrality_%1.0f_%1.0f", assocType.c_str(), muonCut.c_str(), mixingType.c_str(), minCentr, maxCentr);
    for (int iRebin = 0;iRebin < size(rebins);iRebin++) {
        TFile *fIn = TFile::Open(Form("%s/rebin_%d/fitResults_Pt_%2.1f_%2.1f.root", dirPath.c_str(), rebins[iRebin], minPtBin, maxPtBin));
        TH1D *hSyst = (TH1D*) fIn->Get("histSyst");

        for (int iTrial = 0;iTrial < hSyst->GetXaxis()->GetNbins();iTrial++) {
            jpsiV2s.push_back(hSyst->GetBinContent(iTrial+1));
            errJpsiV2s.push_back(hSyst->GetBinError(iTrial+1));
            trialNames.push_back(hSyst->GetXaxis()->GetBinLabel(iTrial+1));
        }
    }

    // Compute central values, statistics and systematic uncertainties
    int nTrials = jpsiV2s.size();
    double sumJpsiV2s = 0, statErrJpsiV2s = 0;
    for (int iTrial = 0;iTrial < nTrials;iTrial++) {
        sumJpsiV2s = sumJpsiV2s + jpsiV2s[iTrial];
	    statErrJpsiV2s = statErrJpsiV2s + errJpsiV2s[iTrial];
    }

    double meanJpsiV2 = sumJpsiV2s / nTrials;
    double meanStatErrJpsiV2 = statErrJpsiV2s / nTrials;

    double sumSyst = 0;
    for (int iTrial = 0;iTrial < nTrials;iTrial++) {
      double dev = (jpsiV2s[iTrial] - meanJpsiV2);
	    sumSyst = sumSyst + dev * dev;
    }
    double meanSystErrJpsiV2 = TMath::Sqrt(sumSyst / nTrials);

    double meanStatErrJpsiV2Perc = (meanStatErrJpsiV2 / meanJpsiV2) * 100;
    double meanSystErrJpsiV2Perc = (meanSystErrJpsiV2 / meanJpsiV2) * 100;

    TLine *lineMean = new TLine(0, meanJpsiV2, nTrials, meanJpsiV2);
    lineMean->SetLineStyle(1);
    lineMean->SetLineColor(kBlue);
    lineMean->SetLineWidth(2);

    TLine *lineSystUp = new TLine(0, meanJpsiV2 + meanSystErrJpsiV2, nTrials, meanJpsiV2 + meanSystErrJpsiV2);
    lineSystUp-> SetLineStyle(2);
    lineSystUp-> SetLineColor(kBlue);
    lineSystUp-> SetLineWidth(2);

    TLine *lineSystLw = new TLine(0, meanJpsiV2 - meanSystErrJpsiV2, nTrials, meanJpsiV2 - meanSystErrJpsiV2);
    lineSystLw->SetLineStyle(2);
    lineSystLw->SetLineColor(kBlue);
    lineSystLw->SetLineWidth(2);

    TLine *lineStatUp = new TLine(0, meanJpsiV2 + meanStatErrJpsiV2, nTrials, meanJpsiV2 + meanStatErrJpsiV2);
    lineStatUp-> SetLineStyle(2);
    lineStatUp-> SetLineColor(kGray+1);
    lineStatUp-> SetLineWidth(2);

    TLine *lineStatLw = new TLine(0, meanJpsiV2 - meanStatErrJpsiV2, nTrials, meanJpsiV2 - meanStatErrJpsiV2);
    lineStatLw->SetLineStyle(2);
    lineStatLw->SetLineColor(kGray+1);
    lineStatLw->SetLineWidth(2);

    // Fill the histogram
    TH1D *hCombSyst = new TH1D("hCombSyst", "", jpsiV2s.size(), 0, jpsiV2s.size());
    hCombSyst->SetMarkerStyle(20);
    hCombSyst->SetMarkerColor(kBlack);
    hCombSyst->SetLineColor(kBlack);
    hCombSyst->SetLabelSize(0.02);

    TH1D *hDistribResults = new TH1D("hDistribResults", "", 100, meanJpsiV2 - 3*meanStatErrJpsiV2, meanJpsiV2 + 3*meanStatErrJpsiV2);

    for (int iTrial = 0;iTrial < jpsiV2s.size();iTrial++) {
        hCombSyst->SetBinContent(iTrial+1, jpsiV2s[iTrial]);
        hCombSyst->SetBinError(iTrial+1, errJpsiV2s[iTrial]);
        hCombSyst->GetXaxis()->SetBinLabel(iTrial+1, trialNames[iTrial].c_str());
        hDistribResults->Fill(jpsiV2s[iTrial]);
    }

    TCanvas *canvasSyst = new TCanvas("canvasSyst", "", 1000, 1800);
    canvasSyst->SetTopMargin(0.05);
    canvasSyst->SetBottomMargin(0.5);
    hCombSyst->SetStats(0);
    hCombSyst->GetXaxis()->LabelsOption("v");
    if (meanJpsiV2 > 0) {
        hCombSyst->GetYaxis()->SetRangeUser(meanJpsiV2 - 2*meanStatErrJpsiV2, meanJpsiV2 + 2*meanStatErrJpsiV2);
    } else {
        hCombSyst->GetYaxis()->SetRangeUser(-0.2, 0.2);
    }
    
    hCombSyst->Draw();
    lineMean->Draw();
    lineSystUp-> Draw();
    lineSystLw->Draw();
    lineStatUp-> Draw();
    lineStatLw->Draw();

    TPaveText *display1 = new TPaveText(0.20, 0.88, 0.80, 0.93, "blNDC");
    display1->SetTextFont(42);
    display1->SetTextSize(0.036);
    display1->SetTextColor(kBlack);
    display1->SetBorderSize(0);
    display1->SetFillColor(0);

    TText *text1 = display1->AddText(Form(" v_{2}^{J/#psi} [%1.0f < #it{p}_{T} < %1.0f GeV/#it{c}] = %5.4f #pm %5.4f #pm %5.4f", minPtBin, maxPtBin, meanJpsiV2, meanStatErrJpsiV2, meanSystErrJpsiV2));
    display1->Draw("same");

    TCanvas *canvasDistribResults = new TCanvas("canvasDistribResults", "", 800, 600);
    hDistribResults->Draw("HIST");

    canvasSyst->SaveAs(Form("%s/jpsi_vs_pt_%1.0f_%1.0f.pdf", dirPath.c_str(), minPtBin, maxPtBin));
    canvasDistribResults->SaveAs(Form("%s/jpsi_distrib_results_vs_pt_%1.0f_%1.0f.pdf", dirPath.c_str(), minPtBin, maxPtBin));

    gResults results;
    results.value.push_back(meanJpsiV2);
    results.stat.push_back(meanStatErrJpsiV2);
    results.syst.push_back(meanSystErrJpsiV2);

    delete canvasSyst;

    return results;
}

////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void LoadStyle() {
    int font = 42;
    gStyle->SetFrameBorderMode(0);
    gStyle->SetFrameFillColor(0);
    gStyle->SetCanvasBorderMode(0);
    gStyle->SetPadBorderMode(0);
    gStyle->SetPadColor(10);
    gStyle->SetCanvasColor(10);
    gStyle->SetTitleFillColor(10);
    gStyle->SetTitleBorderSize(1);
    gStyle->SetStatColor(10);
    gStyle->SetStatBorderSize(1);
    gStyle->SetLegendBorderSize(1);
    gStyle->SetDrawBorder(0);
    gStyle->SetTextFont(font);
    gStyle->SetStatFontSize(0.05);
    gStyle->SetStatX(0.97);
    gStyle->SetStatY(0.98);
    gStyle->SetStatH(0.03);
    gStyle->SetStatW(0.3);
    gStyle->SetPadTickX(1);
    gStyle->SetPadTickY(1);
    gStyle->SetTickLength(0.02,"y");
    gStyle->SetEndErrorSize(3);
    gStyle->SetLabelSize(0.05,"xyz");
    gStyle->SetLabelFont(font,"xyz");
    gStyle->SetLabelOffset(0.01,"xyz");
    gStyle->SetTitleFont(font,"xyz");
    gStyle->SetTitleOffset(0.9,"x");
    gStyle->SetTitleOffset(1.02,"y");
    gStyle->SetTitleSize(0.05,"xyz");
    gStyle->SetMarkerSize(1.3);
    gStyle->SetOptStat(0);
    gStyle->SetEndErrorSize(0);
    gStyle->SetCanvasPreferGL(kTRUE);
    gStyle->SetHatchesSpacing(0.5);
    gStyle->SetPadLeftMargin(0.15);
    gStyle->SetPadBottomMargin(0.15);
    gStyle->SetPadTopMargin(0.05);
    gStyle->SetPadRightMargin(0.05);
    gStyle->SetEndErrorSize(0.0);
    gStyle->SetTitleSize(0.05,"X");
    gStyle->SetTitleSize(0.045,"Y");
    gStyle->SetLabelSize(0.045,"X");
    gStyle->SetLabelSize(0.045,"Y");
    gStyle->SetTitleOffset(1.2,"X");
    gStyle->SetTitleOffset(1.35,"Y");
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void SetGraph(TGraphErrors *gra, Color_t color, double size, int style, double alpha = 1, bool fillStyle = false) {
    gra->SetMarkerStyle(style);
    gra->SetMarkerColorAlpha(color, alpha);
    gra->SetMarkerSize(size);
    gra->SetLineColorAlpha(color, alpha);
    gra->SetLineWidth(2);
    if (fillStyle) {gra->SetFillStyle(0);}
}