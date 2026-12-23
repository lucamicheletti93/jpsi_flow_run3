void LoadStyle();
void SetLegend(TLegend *);
void SetGraph(TGraphErrors *, Color_t , double , int , double , bool );
void SetAsymmGraph(TGraphAsymmErrors *, Color_t , double , int , double , bool );
TGraphAsymmErrors* DoGraphFromTheory(string);

void compare_results() {
    LoadStyle();
    // OO collisions: forward rapidity
    const int nPtBins = 4;
    double minPtBins[] = {0, 2, 4, 6};
    double maxPtBins[] = {2, 4, 6, 8};
    double ptJpsiFwdWidth[] = {0, 0, 0, 0};
    double ptJpsiFwdSyst[] = {0.15, 0.15, 0.15, 0.15};

    const int nSmallPtBins = 2;
    double minSmallPtBins[] = {0, 1};
    double maxSmallPtBins[] = {1, 2};
    double ptJpsiFwdWidthSmall[] = {0, 0};
    double ptJpsiFwdSystSmall[] = {0.15, 0.15};
    double ptJpsiOOFwdCentr020Small[] = {0.5, 1.5};

    double ptJpsiOOFwdCentr020[] = {1.28, 2.87, 4.82, 6.84};
    double v2JpsiOOFwdCentr020Vals[] = {0.0143719, 0.0321096, 0.072157, 0.0819288};
    double v2JpsiOOFwdCentr020Stats[] = {0.0179254, 0.0187689, 0.0300562, 0.0488713};
    double v2JpsiOOFwdCentr020Systs[] = {0.00310963, 0.0101671, 0.0069517, 0.0301406};

    TGraphErrors *graStatV2JpsiOOFwdCentr020 = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr020, v2JpsiOOFwdCentr020Vals, ptJpsiFwdWidth, v2JpsiOOFwdCentr020Stats);
    SetGraph(graStatV2JpsiOOFwdCentr020, kRed+1, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiOOFwdCentr020 = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr020, v2JpsiOOFwdCentr020Vals, ptJpsiFwdSyst, v2JpsiOOFwdCentr020Systs);
    SetGraph(graSystV2JpsiOOFwdCentr020, kRed+1, 1.5, 20, 1, true);

    double ptJpsiOOFwdCentr2060[] = {1.24, 2.87, 4.83, 6.76};
    double v2JpsiOOFwdCentr2060Vals[] = {-0.00880563, 0.00844508, 0.0413613, 0.119999};
    double v2JpsiOOFwdCentr2060Stats[] = {0.0213792, 0.0220216, 0.0348384, 0.0635753};
    double v2JpsiOOFwdCentr2060Systs[] = {0.0069356, 0.00718644, 0.00866651, 0.0273761};

    TGraphErrors *graStatV2JpsiOOFwdCentr2060 = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr2060, v2JpsiOOFwdCentr2060Vals, ptJpsiFwdWidth, v2JpsiOOFwdCentr2060Stats);
    SetGraph(graStatV2JpsiOOFwdCentr2060, kRed+1, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiOOFwdCentr2060 = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr2060, v2JpsiOOFwdCentr2060Vals, ptJpsiFwdSyst, v2JpsiOOFwdCentr2060Systs);
    SetGraph(graSystV2JpsiOOFwdCentr2060, kRed+1, 1.5, 20, 1, true);


    // pag 23/10/26
    //double v2JpsiOOFwdCentr020ValsEm[] = {0.01037, 0.03796, 0.07001, 0.11965};
    //double v2JpsiOOFwdCentr020StatsEm[] = {0.01667, 0.01740, 0.02914, 0.04731};
    //double v2JpsiOOFwdCentr020SystsEm[] = {0.00101, 0.00378, 0.00744, 0.00405};

    // EM, mixing depth 10
    //double v2JpsiOOFwdCentr020ValsEm[] = {0.00986648, 0.0389151, 0.070936, 0.123653};
    //double v2JpsiOOFwdCentr020StatsEm[] = {0.0162617, 0.0176293, 0.0286049, 0.0462658};
    //double v2JpsiOOFwdCentr020SystsEm[] = {0.000856294, 0.00235351, 0.00401528, 0.00418188};
    
    // EM, mixing depth 30
    double v2JpsiOOFwdCentr020ValsEm[] = {0.0114366, 0.0423593, 0.058613, 0.120602};
    double v2JpsiOOFwdCentr020StatsEm[] = {0.0164884, 0.0180177, 0.0291633, 0.0468436};
    double v2JpsiOOFwdCentr020SystsEm[] = {0.00107309, 0.00228823, 0.00386508, 0.00559843};

    TGraphErrors *graStatV2JpsiOOFwdCentr020Em = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr020, v2JpsiOOFwdCentr020ValsEm, ptJpsiFwdWidth, v2JpsiOOFwdCentr020StatsEm);
    SetGraph(graStatV2JpsiOOFwdCentr020Em, kBlue+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiOOFwdCentr020Em = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr020, v2JpsiOOFwdCentr020ValsEm, ptJpsiFwdSyst, v2JpsiOOFwdCentr020SystsEm);
    SetGraph(graSystV2JpsiOOFwdCentr020Em, kBlue+1, 1.5, 20, 1, true);

    double v2JpsiOOFwdCentr020SmallValsEm[] = {-0.0238852, 0.0272278};
    double v2JpsiOOFwdCentr020SmallStatsEm[] = {0.027773, 0.0199172};
    double v2JpsiOOFwdCentr020SmallSystsEm[] = {0.00382172, 0.00098067};

    TGraphErrors *graStatV2JpsiOOFwdCentr020SmallEm = new TGraphErrors(nSmallPtBins, ptJpsiOOFwdCentr020Small, v2JpsiOOFwdCentr020SmallValsEm, ptJpsiFwdWidthSmall, v2JpsiOOFwdCentr020SmallStatsEm);
    SetGraph(graStatV2JpsiOOFwdCentr020SmallEm, kBlue+1, 1.5, 24, 1, false);

    TGraphErrors *graSystV2JpsiOOFwdCentr020SmallEm = new TGraphErrors(nSmallPtBins, ptJpsiOOFwdCentr020Small, v2JpsiOOFwdCentr020SmallValsEm, ptJpsiFwdSystSmall, v2JpsiOOFwdCentr020SmallSystsEm);
    SetGraph(graSystV2JpsiOOFwdCentr020SmallEm, kBlue+1, 1.5, 24, 1, true);

    //double v2JpsiOOFwdCentr020ValsEmPtCut[] = {0.0120983, 0.0271165, 0.0448397, 0.125621};
    //double v2JpsiOOFwdCentr020StatsEmPtCut[] = {0.0166699, 0.016676, 0.0268274, 0.041512};
    //double v2JpsiOOFwdCentr020SystsEmPtCut[] = {0.000863349, 0.00130029, 0.00380267, 0.00364953};

    // Pt cut with rebin systematics
    // EM, mixing depth 10 
    //double v2JpsiOOFwdCentr020ValsEmPtCut[] = {0.0122072, 0.0277095, 0.0462801, 0.129346};
    //double v2JpsiOOFwdCentr020StatsEmPtCut[] = {0.0167314, 0.0167524, 0.0268131, 0.04094};
    //double v2JpsiOOFwdCentr020SystsEmPtCut[] = {0.000775232, 0.00124296, 0.0035098, 0.00530066};

    // EM, mixing depth 30 
    double v2JpsiOOFwdCentr020ValsEmPtCut[] = {0.0100984, 0.0305637, 0.0441391, 0.124968};
    double v2JpsiOOFwdCentr020StatsEmPtCut[] = {0.0167267, 0.0167501, 0.0268272, 0.0408857};
    double v2JpsiOOFwdCentr020SystsEmPtCut[] = {0.000902883, 0.00101887, 0.00370045, 0.00605555};

    TGraphErrors *graStatV2JpsiOOFwdCentr020EmPtCut = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr020, v2JpsiOOFwdCentr020ValsEmPtCut, ptJpsiFwdWidth, v2JpsiOOFwdCentr020StatsEmPtCut);
    SetGraph(graStatV2JpsiOOFwdCentr020EmPtCut, kGreen+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiOOFwdCentr020EmPtCut = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr020, v2JpsiOOFwdCentr020ValsEmPtCut, ptJpsiFwdSyst, v2JpsiOOFwdCentr020SystsEmPtCut);
    SetGraph(graSystV2JpsiOOFwdCentr020EmPtCut, kGreen+1, 1.5, 20, 1, true);

    double v2JpsiOOFwdCentr020SmallValsEmPtCut[] = {-0.0242067, 0.0325366};
    double v2JpsiOOFwdCentr020SmallStatsEmPtCut[] = {0.027746, 0.021032};
    double v2JpsiOOFwdCentr020SmallSystsEmPtCut[] = {0.00276064, 0.00172116};

    TGraphErrors *graStatV2JpsiOOFwdCentr020SmallEmPtCut = new TGraphErrors(nSmallPtBins, ptJpsiOOFwdCentr020Small, v2JpsiOOFwdCentr020SmallValsEmPtCut, ptJpsiFwdWidthSmall, v2JpsiOOFwdCentr020SmallStatsEmPtCut);
    SetGraph(graStatV2JpsiOOFwdCentr020SmallEmPtCut, kGreen+1, 1.5, 24, 1, false);

    TGraphErrors *graSystV2JpsiOOFwdCentr020SmallEmPtCut = new TGraphErrors(nSmallPtBins, ptJpsiOOFwdCentr020Small, v2JpsiOOFwdCentr020SmallValsEmPtCut, ptJpsiFwdSystSmall, v2JpsiOOFwdCentr020SmallSystsEmPtCut);
    SetGraph(graSystV2JpsiOOFwdCentr020SmallEmPtCut, kGreen+1, 1.5, 24, 1, true);


    double v2JpsiOOFwdCentr2060ValsEm[] = {-0.01060, 0.02185, 0.05566, 0.13816};
    double v2JpsiOOFwdCentr2060StatsEm[] = {0.02062, 0.02166, 0.03534, 0.06060};
    double v2JpsiOOFwdCentr2060SystsEm[] = {0.00085, 0.00481, 0.00325, 0.00536};

    TGraphErrors *graStatV2JpsiOOFwdCentr2060Em = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr2060, v2JpsiOOFwdCentr2060ValsEm, ptJpsiFwdWidth, v2JpsiOOFwdCentr2060StatsEm);
    SetGraph(graStatV2JpsiOOFwdCentr2060Em, kBlue+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiOOFwdCentr2060Em = new TGraphErrors(nPtBins, ptJpsiOOFwdCentr2060, v2JpsiOOFwdCentr2060ValsEm, ptJpsiFwdSyst, v2JpsiOOFwdCentr2060SystsEm);
    SetGraph(graSystV2JpsiOOFwdCentr2060Em, kBlue+1, 1.5, 20, 1, true);

    TH2D *histGridV2JpsiOO = new TH2D("histGridV2JpsiOO", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{SP} {|#Delta#it{#eta}| > 1.7}", 100, 0, 8, 100, -0.10, 0.30);

    TLine *lineUnityVsPt = new TLine(0, 0, 8, 0);
    lineUnityVsPt->SetLineColor(kGray+2);
    lineUnityVsPt->SetLineWidth(2);
    lineUnityVsPt->SetLineStyle(kDashed);

    /*TF1 *funcPol0Centr020 = new TF1("funcPol0Centr020", "[0]", 0, 8);
    graSystV2JpsiOOFwdCentr020->Fit(funcPol0Centr020, "R");

    TF1 *funcPol1Centr020 = new TF1("funcPol1Centr020", "[0] + [1]*x", 0, 8);
    graSystV2JpsiOOFwdCentr020->Fit(funcPol1Centr020, "R");*/

    TCanvas *canvasV2JpsiOOFwdCentr020 = new TCanvas("canvasV2JpsiOOFwdCentr020", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnityVsPt->Draw("SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020Em->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020Em->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020EmPtCut->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020EmPtCut->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020SmallEm->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020SmallEm->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020SmallEmPtCut->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020SmallEmPtCut->Draw("P SAME");
    

    TLegend *legendV2JpsiOOFwdCentr020 = new TLegend(0.20,0.70,0.40,0.88);
    SetLegend(legendV2JpsiOOFwdCentr020);
    legendV2JpsiOOFwdCentr020->AddEntry(graSystV2JpsiOOFwdCentr020,"Preliminary results","P");
    legendV2JpsiOOFwdCentr020->AddEntry(graStatV2JpsiOOFwdCentr020Em,"Event mixing, #it{p}_{T}^{#mu} > 0","P");
    legendV2JpsiOOFwdCentr020->AddEntry(graSystV2JpsiOOFwdCentr020EmPtCut,"Event mixing, #it{p}_{T}^{#mu} > 0.7 GeV/#it{c}","P");
    legendV2JpsiOOFwdCentr020->Draw();

    canvasV2JpsiOOFwdCentr020-> SaveAs("comparison_0_20.pdf");





    // Variant 2
    double ptJpsiFwdCentr020Variant2[] = {1.28, 2.87, 4.82, 6.84};
    double ptJpsiFwdWidthCentr020Variant2[] = {0, 0, 0, 0};
    double ptJpsiFwdSystCentr020Variant2[] = {0.15, 0.15, 0.15, 0.15};
    double v2JpsiOOFwdCentr020ValsVariant2[] = {0.00640904, 0.0377834, 0.0705272, 0.100391};
    double v2JpsiOOFwdCentr020StatsVariant2[] = {0.0163163, 0.0176807, 0.0289054, 0.0461183};
    double v2JpsiOOFwdCentr020SystsVariant2[] = {0.000964062, 0.00225209, 0.00360585, 0.00553521};

    TGraphErrors *graStatV2JpsiVariant2 = new TGraphErrors(4, ptJpsiFwdCentr020Variant2, v2JpsiOOFwdCentr020ValsVariant2, ptJpsiFwdWidthCentr020Variant2, v2JpsiOOFwdCentr020StatsVariant2);
    SetGraph(graStatV2JpsiVariant2, kRed+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiVariant2 = new TGraphErrors(4, ptJpsiFwdCentr020Variant2, v2JpsiOOFwdCentr020ValsVariant2, ptJpsiFwdSystCentr020Variant2, v2JpsiOOFwdCentr020SystsVariant2);
    SetGraph(graSystV2JpsiVariant2, kRed+1, 1.5, 20, 1, true);

    double ptJpsiFwdCentr020Variant2LowPt[] = {0.50, 1.50};
    double ptJpsiFwdWidthCentr020Variant2LowPt[] = {0, 0};
    double ptJpsiFwdSystCentr020Variant2LowPt[] = {0.15, 0.15};
    double v2JpsiOOFwdCentr020ValsVariant2LowPt[] = {-0.0350634, 0.0281357};
    double v2JpsiOOFwdCentr020StatsVariant2LowPt[] = {0.027746, 0.0200033};
    double v2JpsiOOFwdCentr020SystsVariant2LowPt[] = {0.00478308, 0.000955846};

    TGraphErrors *graStatV2JpsiVariant2LowPt = new TGraphErrors(2, ptJpsiFwdCentr020Variant2LowPt, v2JpsiOOFwdCentr020ValsVariant2LowPt, ptJpsiFwdWidthCentr020Variant2LowPt, v2JpsiOOFwdCentr020StatsVariant2LowPt);
    SetGraph(graStatV2JpsiVariant2LowPt, kOrange+7, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiVariant2LowPt = new TGraphErrors(2, ptJpsiFwdCentr020Variant2LowPt, v2JpsiOOFwdCentr020ValsVariant2LowPt, ptJpsiFwdSystCentr020Variant2LowPt, v2JpsiOOFwdCentr020SystsVariant2LowPt);
    SetGraph(graSystV2JpsiVariant2LowPt, kOrange+7, 1.5, 20, 1, true);


    TCanvas *canvasV2JpsiFwdCentr020Variant2 = new TCanvas("canvasV2JpsiFwdCentr020Variant2", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnityVsPt->Draw("SAME");
    graSystV2JpsiVariant2->Draw("E2P SAME");
    graStatV2JpsiVariant2->Draw("P SAME");
    graSystV2JpsiVariant2LowPt->Draw("E2P SAME");
    graStatV2JpsiVariant2LowPt->Draw("P SAME");

    TLatex *latexTitle = new TLatex();
    latexTitle->SetTextSize(0.045);
    latexTitle->SetNDC();
    latexTitle->SetTextFont(42);
    latexTitle->DrawLatex(0.20, 0.88, "ALICE, J/#psi #rightarrow #mu^{+}#mu^{-}");
    latexTitle->DrawLatex(0.20, 0.83, "#sqrt{#it{s}_{NN}} = 5.36 TeV, 2.5 < #it{y} < 4");

    canvasV2JpsiFwdCentr020Variant2-> SaveAs("comparison_0_20_variant2.pdf");
    return;


    TCanvas *canvasV2JpsiOOFwdCentr2060 = new TCanvas("canvasV2JpsiOOFwdCentr2060", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnityVsPt->Draw("SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");
    graSystV2JpsiOOFwdCentr2060Em->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060Em->Draw("P SAME");

    TLegend *legendV2JpsiOOFwdCentr2060 = new TLegend(0.20,0.65,0.40,0.78);
    SetLegend(legendV2JpsiOOFwdCentr2060);
    legendV2JpsiOOFwdCentr2060->AddEntry(graSystV2JpsiOOFwdCentr2060,"Preliminary results","P");
    legendV2JpsiOOFwdCentr2060->AddEntry(graStatV2JpsiOOFwdCentr2060Em,"New event mixing","P");
    legendV2JpsiOOFwdCentr2060->Draw();

    canvasV2JpsiOOFwdCentr2060-> SaveAs("comparison_20_60.pdf");



    TH2D *histGridV2JpsiPt05 = new TH2D("histGridV2JpsiPt05", ";Centrality (%);#it{#nu}_{2}^{SP} {|#Delta#it{#eta}| > 1.7}", 100, 0, 60, 100, -0.05, 0.20);

    TLine *lineUnityVsCentr = new TLine(0, 0, 60, 0);
    lineUnityVsCentr->SetLineColor(kGray+2);
    lineUnityVsCentr->SetLineWidth(2);
    lineUnityVsCentr->SetLineStyle(kDashed);

    const int nPbPbCentrBins = 8;
    double centrJpsiPbPbFwd[] = {2.5, 7.5, 15, 25, 35, 45, 55, 65, 75};
    double centrJpsiPbPbFwdWidth[] = {2.5, 2.5, 5, 5, 5, 5, 5, 5, 5};
    double centrJpsiPbPbFwdSyst[] = {1, 1, 1, 1, 1, 1, 1, 1};
    double v2JpsiPbPbFwdPt05Vals[] = {0.0185822, 0.0319375, 0.0439386, 0.0564453, 0.0604565, 0.0529745, 0.0431184, 0.0221878, 0.0188982};
    double v2JpsiPbPbFwdPt05Stats[] = {0.00614179, 0.00522624, 0.00368634, 0.00406471, 0.0046935, 0.00568943, 0.00730779, 0.0107683, 0.0203431};
    double v2JpsiPbPbFwdPt05Systs[] = {0.000707169, 0.0016116, 0.00110114, 0.00166629, 0.0023013, 0.00579418, 0.00750292, 0.0107822, 0.0203934};

    TGraphErrors *graStatV2JpsiPbPbFwdPt05 = new TGraphErrors(nPbPbCentrBins, centrJpsiPbPbFwd, v2JpsiPbPbFwdPt05Vals, centrJpsiPbPbFwdWidth, v2JpsiPbPbFwdPt05Stats);
    SetGraph(graStatV2JpsiPbPbFwdPt05, kGray+1, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiPbPbFwdPt05 = new TGraphErrors(nPbPbCentrBins, centrJpsiPbPbFwd, v2JpsiPbPbFwdPt05Vals, centrJpsiPbPbFwdSyst, v2JpsiPbPbFwdPt05Systs);
    SetGraph(graSystV2JpsiPbPbFwdPt05, kGray+1, 1.5, 20, 1, true);

    const int nOOCentrBins = 2;
    double centrJpsiOOFwd[] = {10, 40};
    double centrJpsiOOFwdWidth[] = {10, 20};
    double centrJpsiOOFwdSyst[] = {1, 1};
    double v2JpsiOOFwdPt05Vals[] = {0.0240, 0.0118};
    double v2JpsiOOFwdPt05Stats[] = {0.0112, 0.0142};
    double v2JpsiOOFwdPt05Systs[] = {0.0016, 0.0012};

    TGraphErrors *graStatV2JpsiOOFwdPt05 = new TGraphErrors(nOOCentrBins, centrJpsiOOFwd, v2JpsiOOFwdPt05Vals, centrJpsiOOFwdWidth, v2JpsiOOFwdPt05Stats);
    SetGraph(graStatV2JpsiOOFwdPt05, kRed+1, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiOOFwdPt05 = new TGraphErrors(nOOCentrBins, centrJpsiOOFwd, v2JpsiOOFwdPt05Vals, centrJpsiOOFwdSyst, v2JpsiOOFwdPt05Systs);
    SetGraph(graSystV2JpsiOOFwdPt05, kRed+1, 1.5, 20, 1, true);



    TCanvas *canvasV2JpsiFwdPt05 = new TCanvas("canvasV2JpsiFwdPt05", "", 800, 600);
    histGridV2JpsiPt05->Draw();
    lineUnityVsCentr->Draw("SAME");
    graSystV2JpsiPbPbFwdPt05->Draw("E2P SAME");
    graStatV2JpsiPbPbFwdPt05->Draw("P SAME");
    graSystV2JpsiOOFwdPt05->Draw("E2P SAME");
    graStatV2JpsiOOFwdPt05->Draw("P SAME");
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
TGraphAsymmErrors* DoGraphFromTheory(string fInName) {
    double xMin, xMax, yCentral, yMin, yMax;

    std::ifstream fInFwd(fInName.c_str());

    std::vector<double> xCentrals, exMins, exMaxs, exZeros, yCentrals, eyMins, eyMaxs, eyZeros;
    while (fInFwd >> xMin >> xMax >> yCentral >> yMin >> yMax) {
        double xCentral = (xMax + xMin) / 2.;
        //std::cout << yCentral << std::endl;

        xCentrals.push_back(xCentral);
        exMins.push_back(xCentral - xMin);
        exMaxs.push_back(xMax - xCentral);
        exZeros.push_back(0);
        yCentrals.push_back(yCentral / 100.);
        eyMins.push_back((yCentral - yMin) / 100.);
        eyMaxs.push_back((yMax - yCentral) / 100.);
        eyZeros.push_back(0);
    }

    TGraphAsymmErrors *graAsymm = new TGraphAsymmErrors(xCentrals.size(), &(xCentrals[0]), &(yCentrals[0]), &(exZeros[0]), &(exZeros[0]), &(eyZeros[0]), &(eyZeros[0]));
    return graAsymm;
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
void SetLegend(TLegend *legend) {
    legend->SetBorderSize(0);
    legend->SetFillColor(10);
    legend->SetFillStyle(1);
    legend->SetLineStyle(0);
    legend->SetLineColor(0);
    legend->SetTextFont(42);
    legend->SetTextSize(0.045);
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
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void SetAsymmGraph(TGraphAsymmErrors *gra, Color_t color, double size, int style, double alpha = 1, bool fillStyle = false) {
    gra->SetMarkerStyle(style);
    gra->SetMarkerColorAlpha(color, alpha);
    gra->SetMarkerSize(size);
    gra->SetLineColorAlpha(color, alpha);
    gra->SetLineWidth(2);
    if (fillStyle) {gra->SetFillStyle(0);}
}