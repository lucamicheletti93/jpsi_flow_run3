void LoadStyle();
void SetLegend(TLegend *);
void SetGraph(TGraphErrors *, Color_t , double , int , double , bool );
void SetAsymmGraph(TGraphAsymmErrors *, Color_t , double , int , double , bool );
TGraphAsymmErrors* DoGraphFromTHU(string);
std::vector<TGraphErrors*> DoGraphFromTAMU(string);

void paper_results() {
    LoadStyle();
    // ***************************************************************************************** //
    // Theory predictions from THU
    // ***************************************************************************************** //
    string fInNameTHUFwdCentr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/THU/forward/data_v2_jpsi_020_y254.dat";
    TGraphAsymmErrors *graTHUFwdCentr020CentrVal = DoGraphFromTHU(fInNameTHUFwdCentr020);
    gStyle->SetLineStyleString(9,"80 20");
    graTHUFwdCentr020CentrVal->SetLineColorAlpha(kAzure+4,0.7);
    graTHUFwdCentr020CentrVal->SetLineWidth(2);
    //graTHUFwdCentr020CentrVal->SetLineStyle(9);

    string fInNameTHUFwdCentr2060 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/THU/forward/data_v2_jpsi_2060_y254.dat";
    TGraphAsymmErrors *graTHUFwdCentr2060CentrVal = DoGraphFromTHU(fInNameTHUFwdCentr2060);
    gStyle->SetLineStyleString(9,"80 20");
    graTHUFwdCentr2060CentrVal->SetLineColorAlpha(kAzure+4,0.7);
    graTHUFwdCentr2060CentrVal->SetLineWidth(3);
    graTHUFwdCentr2060CentrVal->SetLineStyle(9);

    string fInNameTHUMidCentr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/THU/central/data_v2_jpsi_020_y08.dat";
    TGraphAsymmErrors *graTHUMidCentr020CentrVal = DoGraphFromTHU(fInNameTHUMidCentr020);
    gStyle->SetLineStyleString(9,"80 20");
    graTHUMidCentr020CentrVal->SetLineColorAlpha(kAzure+2,0.7);
    graTHUMidCentr020CentrVal->SetLineWidth(3);
    graTHUMidCentr020CentrVal->SetLineStyle(9);
    

    string fInNameTHUMidCentr2060 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/THU/central/data_v2_jpsi_2060_y08.dat";
    TGraphAsymmErrors *graTHUMidCentr2060CentrVal = DoGraphFromTHU(fInNameTHUMidCentr2060);
    gStyle->SetLineStyleString(9,"80 20");
    graTHUMidCentr2060CentrVal->SetLineColorAlpha(kAzure+2,0.7);
    graTHUMidCentr2060CentrVal->SetLineWidth(3);
    graTHUMidCentr2060CentrVal->SetLineStyle(9);


    string fInNameTHUMid09Centr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/THU/central/data_v2_jpsi_020_y09.dat";
    TGraphAsymmErrors *graTHUMid09Centr020CentrVal = DoGraphFromTHU(fInNameTHUMid09Centr020);
    gStyle->SetLineStyleString(9,"80 20");
    graTHUMid09Centr020CentrVal->SetLineColorAlpha(kAzure+2,0.7);
    graTHUMid09Centr020CentrVal->SetLineWidth(3);
    graTHUMid09Centr020CentrVal->SetLineStyle(9);
    

    string fInNameTHUMid09Centr2060 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/THU/central/data_v2_jpsi_2060_y09.dat";
    TGraphAsymmErrors *graTHUMid09Centr2060CentrVal = DoGraphFromTHU(fInNameTHUMid09Centr2060);
    gStyle->SetLineStyleString(9,"80 20");
    graTHUMid09Centr2060CentrVal->SetLineColorAlpha(kAzure+2,0.7);
    graTHUMid09Centr2060CentrVal->SetLineWidth(3);
    graTHUMid09Centr2060CentrVal->SetLineStyle(9);

    // ***************************************************************************************** //
    // Theory predictions from TAMU
    // ***************************************************************************************** //
    string fInNameTAMUaHydroMidCentr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/TAMU/v2_aHydro_mid_0_20.dat";
    std::vector<TGraphErrors*> graTAMUaHydroMidCentr020s = DoGraphFromTAMU(fInNameTAMUaHydroMidCentr020);

    TGraphErrors *graTAMUaHydroMidCentr020Total = new TGraphErrors(*graTAMUaHydroMidCentr020s[3]);
    graTAMUaHydroMidCentr020Total->SetFillColorAlpha(kGreen+2,0.7);

    string fInNameTAMUMUSICMidCentr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/TAMU/v2_MUSIC_mid_0_20.dat";
    std::vector<TGraphErrors*> graTAMUMUSICMidCentr020s = DoGraphFromTAMU(fInNameTAMUMUSICMidCentr020);

    TGraphErrors *graTAMUMUSICMidCentr020Total = new TGraphErrors(*graTAMUMUSICMidCentr020s[3]);
    graTAMUMUSICMidCentr020Total->SetFillColorAlpha(kOrange+7,0.7);

    string fInNameTAMUaHydroFwdCentr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/TAMU/v2_aHydro_fwd_0_20.dat";
    std::vector<TGraphErrors*> graTAMUaHydroFwdCentr020s = DoGraphFromTAMU(fInNameTAMUaHydroFwdCentr020);

    TGraphErrors *graTAMUaHydroFwdCentr020Total = new TGraphErrors(*graTAMUaHydroFwdCentr020s[3]);
    graTAMUaHydroFwdCentr020Total->SetFillColorAlpha(kGreen+2,0.7);
    graTAMUaHydroFwdCentr020Total->SetLineColorAlpha(kGreen+2,0.7);

    string fInNameTAMUMUSICFwdCentr020 = "/Users/lucamicheletti/GITHUB/dq_run3_analyses/charmonia_production_pO_OO_NeNe/theory/TAMU/v2_MUSIC_fwd_0_20.dat";
    std::vector<TGraphErrors*> graTAMUMUSICFwdCentr020s = DoGraphFromTAMU(fInNameTAMUMUSICFwdCentr020);

    TGraphErrors *graTAMUMUSICFwdCentr020Total = new TGraphErrors(*graTAMUMUSICFwdCentr020s[3]);
    graTAMUMUSICFwdCentr020Total->SetFillColorAlpha(kOrange+7,0.7);
    graTAMUMUSICFwdCentr020Total->SetLineColorAlpha(kOrange+7,0.7);

    // ***************************************************************************************** //
    // LF results
    // ***************************************************************************************** //
    TFile *fInPi = new TFile("v2_piKp_OO_nch_0_5.root", "READ");
    TGraphErrors *graStatV2PiMidCentr010 = (TGraphErrors*) fInPi->Get("gv2_pi_OO_nch_0_5");
    SetGraph(graStatV2PiMidCentr010, kBlack, 1.5, 20, 1, false);

    TFile *fInLambda = new TFile("v2Lambda.root", "READ");
    TGraphErrors *graStatV2LambdaMidCentr010 = (TGraphErrors*) fInLambda->Get("gist_lambda_010");
    SetGraph(graStatV2LambdaMidCentr010, kGreen+2, 1.5, 20, 1, false);

    TGraphErrors *graSyst1V2LambdaMidCentr010 = (TGraphErrors*) fInLambda->Get("syst_lambda_010");
    SetGraph(graSyst1V2LambdaMidCentr010, kGreen+2, 1.5, 20, 1, true);

    TFile *fInKzero = new TFile("v2K0.root", "READ");
    TGraphErrors *graStatV2KzeroMidCentr010 = (TGraphErrors*) fInKzero->Get("gist_k0_010");
    SetGraph(graStatV2KzeroMidCentr010, kOrange+7, 1.5, 20, 1, false);

    TGraphErrors *graSyst1V2KzeroMidCentr010 = (TGraphErrors*) fInKzero->Get("syst_k0_010");
    SetGraph(graSyst1V2KzeroMidCentr010, kOrange+7, 1.5, 20, 1, true);
    // ***************************************************************************************** //
    // D-meson results
    // ***************************************************************************************** //
    TFile *fInDzero = new TFile("v2Dzero_020.root", "READ");
    TGraphAsymmErrors *graStatV2DzeroMidCentr020 = (TGraphAsymmErrors*) fInDzero->Get("gvn_prompt_stat");
    SetAsymmGraph(graStatV2DzeroMidCentr020, kAzure+4, 1.5, 20, 1, false);

    TGraphAsymmErrors *graSyst1V2DzeroMidCentr020 = (TGraphAsymmErrors*) fInDzero->Get("tot_syst");
    SetAsymmGraph(graSyst1V2DzeroMidCentr020, kAzure+4, 1.5, 20, 1, true);

    for (int iPoint = 0;iPoint < 11;iPoint++) {
        graSyst1V2DzeroMidCentr020->SetPointEXhigh(iPoint, 0.15);
        graSyst1V2DzeroMidCentr020->SetPointEXlow(iPoint, 0.15);
    }

    TGraphAsymmErrors *graSyst2V2DzeroMidCentr020 = (TGraphAsymmErrors*) fInDzero->Get("tot_syst_wnonflow");
    SetAsymmGraph(graSyst2V2DzeroMidCentr020, kAzure+1, 1.5, 20, 1, true);

    // ***************************************************************************************** //
    // J/psi results
    // ***************************************************************************************** //
    // Pb-Pb collisions
    const int nPtBinsPbPb = 13;
    double minPtBinsPbPb[] = {0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0};
    double maxPtBinsPbPb[] = {0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 15.0};
    double ptJpsiFwdCentrBinsPbPb[] = {0.25, 0.75, 1.25, 1.75, 2.25, 2.75, 3.5, 4.5, 5.5, 7.0, 9.0, 11.0, 13.5};
    double ptJpsiFwdWidthBinsPbPb[] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double ptJpsiFwdSystBinsPbPb[] = {0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125, 0.125};

    double v2JpsiPbPbFwdCentr010Vals[] = {0.0228447, 0.012234, 0.00634267, 0.0157593, 0.0355709, 0.0336122, 0.0614967, 0.0387399, 0.0310459, 0.0278144, 0.0358532, 0.000178693, -0.0188813};
    double v2JpsiPbPbFwdCentr010Stats[] = {0.0161063, 0.0142315, 0.00820513, 0.0123487, 0.00994421, 0.0108773, 0.0093194, 0.0124067, 0.0159081, 0.0160622, 0.0257618, 0.040254, 0.0496009};
    double v2JpsiPbPbFwdCentr010Systs[] = {0.00794097, 0.00727943, 0.00279877, 0.0022176, 0.00722703, 0.00257224, 0.00135059, 0.0050472, 0.00415074, 0.00587882, 0.00474813, 0.00980131, 0.00566724};

    TGraphErrors *graStatV2JpsiPbPbFwdCentr010 = new TGraphErrors(nPtBinsPbPb, ptJpsiFwdCentrBinsPbPb, v2JpsiPbPbFwdCentr010Vals, ptJpsiFwdWidthBinsPbPb, v2JpsiPbPbFwdCentr010Stats);
    SetGraph(graStatV2JpsiPbPbFwdCentr010, kGray+2, 1.5, 21, 1, false);
    
    TGraphErrors *graSystV2JpsiPbPbFwdCentr010 = new TGraphErrors(nPtBinsPbPb, ptJpsiFwdCentrBinsPbPb, v2JpsiPbPbFwdCentr010Vals, ptJpsiFwdSystBinsPbPb, v2JpsiPbPbFwdCentr010Systs);
    SetGraph(graSystV2JpsiPbPbFwdCentr010, kGray+2, 1.5, 21, 1, true);

    double v2JpsiPbPbFwdCentr3050Vals[] = {-0.00751166, 0.0324682, 0.0483128, 0.0623836, 0.0790007, 0.0750308, 0.0821814, 0.0844028, 0.110533, 0.0894459, 0.0864354, 0.0662619, 0.105772};
    double v2JpsiPbPbFwdCentr3050Stats[] = {0.0138548, 0.0119431, 0.00818823, 0.010507, 0.00958244, 0.00985444, 0.00793826, 0.00942195, 0.0112991, 0.011538, 0.019468, 0.0290814, 0.0375577};
    double v2JpsiPbPbFwdCentr3050Systs[] = {0.00456438, 0.00532624, 0.00657618, 0.00767329, 0.00376474, 0.00244701, 0.00190689, 0.00266505, 0.00643058, 0.00989524, 0.00819967, 0.0119924, 0.012523};

    TGraphErrors *graStatV2JpsiPbPbFwdCentr3050 = new TGraphErrors(nPtBinsPbPb, ptJpsiFwdCentrBinsPbPb, v2JpsiPbPbFwdCentr3050Vals, ptJpsiFwdWidthBinsPbPb, v2JpsiPbPbFwdCentr3050Stats);
    SetGraph(graStatV2JpsiPbPbFwdCentr3050, kGray+1, 3, 33, 1, false);
    
    TGraphErrors *graSystV2JpsiPbPbFwdCentr3050 = new TGraphErrors(nPtBinsPbPb, ptJpsiFwdCentrBinsPbPb, v2JpsiPbPbFwdCentr3050Vals, ptJpsiFwdSystBinsPbPb, v2JpsiPbPbFwdCentr3050Systs);
    SetGraph(graSystV2JpsiPbPbFwdCentr3050, kGray+1, 3, 33, 1, true);

    // p-Pb & Pb-p collisions
    const int nPtBinspPb = 5;
    double minPtBinspPb[] = {0.0, 2.0, 3.0, 4.0, 6.0};
    double maxPtBinspPb[] = {2.0, 3.0, 4.0, 6.0, 8.0};
    double ptJpsiFwdCentrBinspPb[] = {1.24, 2.48, 3.48, 4.87, 6.83};
    double ptJpsiFwdWidthBinspPb[] = {0, 0, 0, 0, 0};
    double ptJpsiFwdSystBinspPb[] = {0.125, 0.125, 0.125, 0.125, 0.125};

    double v2JpsipPbFwdVals[] = {-0.014, 0.004, 0.038, 0.092, 0.033};
    double v2JpsipPbFwdStats[] = {0.023, 0.026, 0.029, 0.026, 0.039};
    double v2JpsipPbFwdSysts1Minus[] = {-0.015, -0.016, -0.016, -0.015, -0.026};
    double v2JpsipPbFwdSysts1Plus[] = {0.015, 0.016, 0.016, 0.013, 0.019};
    double v2JpsipPbFwdSysts2[] = {-0.001, 0.000, 0.002, 0.005, 0.002};
    double v2JpsipPbFwdSystsMin[nPtBinspPb], v2JpsipPbFwdSystsMax[nPtBinspPb];

    for (int iPt = 0;iPt < nPtBinspPb;iPt++) {
        v2JpsipPbFwdSystsMin[iPt] = TMath::Sqrt(v2JpsipPbFwdSysts1Minus[iPt]*v2JpsipPbFwdSysts1Minus[iPt] + v2JpsipPbFwdSysts2[iPt]*v2JpsipPbFwdSysts2[iPt]);
        v2JpsipPbFwdSystsMax[iPt] = TMath::Sqrt(v2JpsipPbFwdSysts1Plus[iPt]*v2JpsipPbFwdSysts1Plus[iPt] + v2JpsipPbFwdSysts2[iPt]*v2JpsipPbFwdSysts2[iPt]);
    }

    TGraphErrors *graStatV2JpsipPbFwd = new TGraphErrors(nPtBinspPb, ptJpsiFwdCentrBinspPb, v2JpsipPbFwdVals, ptJpsiFwdWidthBinspPb, v2JpsipPbFwdStats);
    SetGraph(graStatV2JpsipPbFwd, kGreen+2, 1.5, 20, 1, false);

    TGraphAsymmErrors *graSystV2JpsipPbFwd = new TGraphAsymmErrors(nPtBinspPb, ptJpsiFwdCentrBinspPb, v2JpsipPbFwdVals, ptJpsiFwdSystBinspPb, ptJpsiFwdSystBinspPb, v2JpsipPbFwdSystsMin, v2JpsipPbFwdSystsMax);
    SetAsymmGraph(graSystV2JpsipPbFwd, kGreen+2, 1.5, 20, 1, true);

    const int nPtBinsPbp = 5;
    double minPtBinsPbp[] = {0.0, 2.0, 3.0, 4.0, 6.0};
    double maxPtBinsPbp[] = {2.0, 3.0, 4.0, 6.0, 8.0};
    double ptJpsiFwdCentrBinsPbp[] = {1.23, 2.48, 3.46, 4.84, 6.81};
    double ptJpsiFwdWidthBinsPbp[] = {0, 0, 0, 0, 0};
    double ptJpsiFwdSystBinsPbp[] = {0.125, 0.125, 0.125, 0.125, 0.125};

    double v2JpsiPbpFwdVals[] = {0.026, 0.013, 0.058, 0.062, 0.083};
    double v2JpsiPbpFwdStats[] = {0.017, 0.020, 0.024, 0.022, 0.037};
    double v2JpsiPbpFwdSysts1Minus[] = {-0.017, -0.017, -0.017, -0.015, -0.022};
    double v2JpsiPbpFwdSysts1Plus[] = {0.017, 0.017, 0.017, 0.015, 0.022};
    double v2JpsiPbpFwdSysts2[] = {0.001, 0.001, 0.003, 0.003, 0.004};
    double v2JpsiPbpFwdSystsMin[nPtBinsPbp], v2JpsiPbpFwdSystsMax[nPtBinsPbp];

    for (int iPt = 0;iPt < nPtBinsPbp;iPt++) {
        v2JpsiPbpFwdSystsMin[iPt] = TMath::Sqrt(v2JpsiPbpFwdSysts1Minus[iPt]*v2JpsiPbpFwdSysts1Minus[iPt] + v2JpsiPbpFwdSysts2[iPt]*v2JpsiPbpFwdSysts2[iPt]);
        v2JpsiPbpFwdSystsMax[iPt] = TMath::Sqrt(v2JpsiPbpFwdSysts1Plus[iPt]*v2JpsiPbpFwdSysts1Plus[iPt] + v2JpsiPbpFwdSysts2[iPt]*v2JpsiPbpFwdSysts2[iPt]);
    }

    TGraphErrors *graStatV2JpsiPbpFwd = new TGraphErrors(nPtBinsPbp, ptJpsiFwdCentrBinsPbp, v2JpsiPbpFwdVals, ptJpsiFwdWidthBinsPbp, v2JpsiPbpFwdStats);
    SetGraph(graStatV2JpsiPbpFwd, kAzure+2, 1.5, 20, 1, false);

    TGraphAsymmErrors *graSystV2JpsiPbpFwd = new TGraphAsymmErrors(nPtBinsPbp, ptJpsiFwdCentrBinsPbp, v2JpsiPbpFwdVals, ptJpsiFwdSystBinsPbp, ptJpsiFwdSystBinsPbp, v2JpsiPbpFwdSystsMin, v2JpsiPbpFwdSystsMax);
    SetAsymmGraph(graSystV2JpsiPbpFwd, kAzure+2, 1.5, 20, 1, true);

    // OO collisions: midrapidity
    double ptJpsiMidWidth[] = {0. , 0., 0.};
    double ptJpsiMidSyst[] = {0.15, 0.15, 0.15};
    
    double ptJpsiOOMidCentr020[] = {1.230, 2.870, 5.300};
    double v2JpsiMidCentr020Vals[] = {-0.180000, -0.018714, 0.059150};
    double v2JpsiMidCentr020Stats[] = {0.102775, 0.102947, 0.058341};
    double v2JpsiMidCentr020Systs[] = {0.050000, 0.090000, 0.060000};

    TGraphErrors *graStatV2JpsiOOMidCentr020 = new TGraphErrors(3, ptJpsiOOMidCentr020, v2JpsiMidCentr020Vals, ptJpsiMidWidth, v2JpsiMidCentr020Stats);
    SetGraph(graStatV2JpsiOOMidCentr020, kAzure+2, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiOOMidCentr020 = new TGraphErrors(3, ptJpsiOOMidCentr020, v2JpsiMidCentr020Vals, ptJpsiMidSyst, v2JpsiMidCentr020Systs);
    SetGraph(graSystV2JpsiOOMidCentr020, kAzure+2, 1.5, 20, 1, true);

    double ptJpsiOOMidCentr2060[] = {1.190, 2.920 , 5.270};
    double v2JpsiMidCentr2060Vals[] = {-0.032969, 0.070266, 0.145450};
    double v2JpsiMidCentr2060Stats[] = {0.097961, 0.079300, 0.067461};
    double v2JpsiMidCentr2060Systs[] = {0.070000, 0.080000, 0.060000};

    TGraphErrors *graStatV2JpsiOOMidCentr2060 = new TGraphErrors(3, ptJpsiOOMidCentr2060, v2JpsiMidCentr2060Vals, ptJpsiMidWidth, v2JpsiMidCentr2060Stats);
    SetGraph(graStatV2JpsiOOMidCentr2060, kAzure+2, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiOOMidCentr2060 = new TGraphErrors(3, ptJpsiOOMidCentr2060, v2JpsiMidCentr2060Vals, ptJpsiMidSyst, v2JpsiMidCentr2060Systs);
    SetGraph(graSystV2JpsiOOMidCentr2060, kAzure+2, 1.5, 20, 1, true);

    // OO collisions: forward rapidity
    const int nPtBins = 4;
    double minPtBins[] = {0, 2, 4, 6};
    double maxPtBins[] = {2, 4, 6, 8};
    double ptJpsiFwdWidth[] = {0, 0, 0, 0};
    double ptJpsiFwdSyst[] = {0.15, 0.15, 0.15, 0.15};

    double ptJpsiOOFwdCentr020[] = {1.28, 2.87, 4.82, 6.84};
    //double v2JpsiOOFwdCentr020Vals[] = {0.0143719, 0.0321096, 0.072157, 0.0819288};
    //double v2JpsiOOFwdCentr020Stats[] = {0.0179254, 0.0187689, 0.0300562, 0.0488713};
    //double v2JpsiOOFwdCentr020Systs[] = {0.00310963, 0.0101671, 0.0069517, 0.0301406};

    //double v2JpsiOOFwdCentr020Vals[] = {0.0151061, 0.0374051, 0.0662193, 0.118793};
    //double v2JpsiOOFwdCentr020Stats[] = {0.0165277, 0.0179917, 0.0294361, 0.046473};
    //double v2JpsiOOFwdCentr020Systs[] = {0.00075515, 0.00229006, 0.00383269, 0.00481231};

    // Variant2
    double v2JpsiOOFwdCentr020Vals[] = {0.00640904, 0.0377834, 0.0705272, 0.100391};
    double v2JpsiOOFwdCentr020Stats[] = {0.0163163, 0.0176807, 0.0289054, 0.0461183};
    double v2JpsiOOFwdCentr020Systs[] = {0.000964062, 0.00225209, 0.00360585, 0.00553521};

    double systMixing = 0.01;
    for (int iPt = 0;iPt < nPtBins;iPt++) {
        v2JpsiOOFwdCentr020Systs[iPt] = TMath::Sqrt(v2JpsiOOFwdCentr020Systs[iPt]*v2JpsiOOFwdCentr020Systs[iPt] + systMixing*systMixing);
    }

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

    TGraphErrors *graStatV2JpsiOOFwdCentr2060_clone = (TGraphErrors*) graStatV2JpsiOOFwdCentr2060 -> Clone("graStatV2JpsiOOFwdCentr2060_clone");
    SetGraph(graStatV2JpsiOOFwdCentr2060_clone, kAzure+2, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiOOFwdCentr2060_clone = (TGraphErrors*) graSystV2JpsiOOFwdCentr2060 -> Clone("graSystV2JpsiOOFwdCentr2060_clone");
    SetGraph(graSystV2JpsiOOFwdCentr2060_clone, kAzure+2, 1.5, 20, 1, true);

    // ======================================================================= //
    // Plots
    // ======================================================================= //
    TLine *lineUnity = new TLine(0, 0, 8, 0);
    lineUnity->SetLineColor(kGray+2);
    lineUnity->SetLineWidth(2);
    lineUnity->SetLineStyle(kDashed);

    TLatex *latexTitle = new TLatex();
    latexTitle->SetTextSize(0.045);
    latexTitle->SetNDC();
    latexTitle->SetTextFont(42);

    TLatex latexTable;

    TH2D *histGridV2JpsiOO = new TH2D("histGridV2JpsiOO", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{SP} {|#Delta#it{#eta}| > 1.7}", 100, 0, 8, 100, -0.05, 0.20);
    TH2D *histGridV2JpsiAllSystems = new TH2D("histGridV2JpsiAllSystems", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{J/#psi}{SP}", 100, 0, 8, 100, -0.05, 0.30);
    TH2D *histGridV2JpsiAllSpecies = new TH2D("histGridV2JpsiAllSpecies", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}", 100, 0, 8, 100, -0.03, 0.37);
    TH2D *histGridV2JpsiOOvsPbPb = new TH2D("histGridV2JpsiOOvsPbPb", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{SP} {|#Delta#it{#eta}| > 1.7}", 100, 0, 8, 100, -0.05, 0.20);
    TH2D *histGridV2JpsiFwdOOVsTheor = new TH2D("histGridV2JpsiFwdOOVsTheor", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{J/#psi}", 100, -0.2, 8.2, 100, -0.05, 0.30);
    TH2D *histGridV2JpsiFwdOOVsTheorVsPbPb = new TH2D("histGridV2JpsiFwdOOVsTheorVsPbPb", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{J/#psi}", 100, -0.2, 8.2, 100, -0.05, 0.20);
    TH2D *histGridV2JpsiMidOOVsTheor = new TH2D("histGridV2JpsiMidOOVsTheor", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{J/#psi}{SP}", 100, 0, 8, 100, -0.30, 0.30);
    TH2D *histGridV2JpsiFwdVsMid = new TH2D("histGridV2JpsiFwdVsMid", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{J/#psi}{SP}", 100, 0, 8, 100, -0.30, 0.30);


    // Legends from theory
    TLegend *legendV2JpsiOOVsTAMUaHydro = new TLegend(0.15,0.57,0.35,0.75);
    SetLegend(legendV2JpsiOOVsTAMUaHydro);
    legendV2JpsiOOVsTAMUaHydro->AddEntry(graTAMUMUSICFwdCentr020s[3],"Total","L");
    legendV2JpsiOOVsTAMUaHydro->AddEntry(graTAMUMUSICFwdCentr020s[0],"Primordial","L");
    legendV2JpsiOOVsTAMUaHydro->AddEntry(graTAMUMUSICFwdCentr020s[1],"Regeneration","L");
    legendV2JpsiOOVsTAMUaHydro->AddEntry(graTAMUMUSICFwdCentr020s[2],"B-feeddown","L");
    legendV2JpsiOOVsTAMUaHydro->Draw();

    TLegend *legendV2JpsiOOVsTAMUData = new TLegend(0.03,0.86,0.23,0.91);
    SetLegend(legendV2JpsiOOVsTAMUData);
    legendV2JpsiOOVsTAMUData->AddEntry(graSystV2JpsiOOFwdCentr020,"J/#psi #rightarrow #mu^{+}#mu^{-}, SP, |#Delta#it{#eta}| > 1.7","FP");

    TLegend *legendV2JpsiOOVsTAMUMUSIC = new TLegend(0.03,0.57,0.23,0.75);
    SetLegend(legendV2JpsiOOVsTAMUMUSIC);
    legendV2JpsiOOVsTAMUMUSIC->AddEntry(graTAMUMUSICFwdCentr020s[3],"Total","L");
    legendV2JpsiOOVsTAMUMUSIC->AddEntry(graTAMUMUSICFwdCentr020s[0],"Primordial","L");
    legendV2JpsiOOVsTAMUMUSIC->AddEntry(graTAMUMUSICFwdCentr020s[1],"Regeneration","L");
    legendV2JpsiOOVsTAMUMUSIC->AddEntry(graTAMUMUSICFwdCentr020s[2],"B-feeddown","L");
    legendV2JpsiOOVsTAMUMUSIC->Draw();

    // Data fwd vs theory TAMU+aHydro and TAMU+MUSIC
    TCanvas *canvasV2JpsiOOFwdVsTAMU = new TCanvas("canvasV2JpsiOOFwdVsTAMU", "", 1600, 600);
    TPad* pad10 = new TPad("pad10", "aHydro", 0, 0, 0.5, 1);
    TPad* pad20 = new TPad("pad20", "MUSIC", 0.5, 0, 1, 1);

    pad10->SetTopMargin(0.05);
    pad10->SetBottomMargin(0.15);
    pad10->SetLeftMargin(0.12);
    pad10->SetRightMargin(0.0);

    pad20->SetTopMargin(0.05);
    pad20->SetBottomMargin(0.15);
    pad20->SetLeftMargin(0.0);
    pad20->SetRightMargin(0.10);

    pad10->Draw();
    pad20->Draw();

    pad10->cd();
    histGridV2JpsiFwdOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTAMUaHydroFwdCentr020s[3]->Draw("E3 SAME");
    graTAMUaHydroFwdCentr020s[0]->Draw("L SAME");
    graTAMUaHydroFwdCentr020s[1]->Draw("E3 SAME");
    graTAMUaHydroFwdCentr020s[2]->Draw("L SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.15, 0.88, "ALICE, OO, #sqrt{#it{s}_{NN}} = 5.36 TeV, 0#minus20%, 2.5 < #it{y} < 4");
    latexTitle->DrawLatex(0.15, 0.78, "TAMU Transport + aHydro [arXiv:2609.16292]");   
    legendV2JpsiOOVsTAMUaHydro->Draw();

    pad20->cd();
    histGridV2JpsiFwdOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTAMUMUSICFwdCentr020s[3]->Draw("E3 SAME");
    graTAMUMUSICFwdCentr020s[0]->Draw("L SAME");
    graTAMUMUSICFwdCentr020s[1]->Draw("E3 SAME");
    graTAMUMUSICFwdCentr020s[2]->Draw("L SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    legendV2JpsiOOVsTAMUData->Draw();
    latexTitle->DrawLatex(0.03, 0.78, "TAMU Transport + MUSIC [PRC 113 (2026) 3, 034914]");    
    legendV2JpsiOOVsTAMUMUSIC->Draw();




    // Data fwd vs theory TAMU+aHydro, TAMU+MUSIC, THU and Pb-Pb
    TCanvas *canvasV2JpsiOOFwdVsTheorVsPbPb = new TCanvas("canvasV2JpsiOOFwdVsTheorVsPbPb", "", 1600, 600);
    TPad* pad11 = new TPad("pad11", "Theory", 0, 0, 0.5, 1);
    TPad* pad21 = new TPad("pad21", "Data", 0.5, 0, 1, 1);

    pad11->SetTopMargin(0.05);
    pad11->SetBottomMargin(0.15);
    pad11->SetLeftMargin(0.12);
    pad11->SetRightMargin(0.0);

    pad21->SetTopMargin(0.05);
    pad21->SetBottomMargin(0.15);
    pad21->SetLeftMargin(0.0);
    pad21->SetRightMargin(0.10);

    pad11->Draw();
    pad21->Draw();

    pad11->cd();
    histGridV2JpsiFwdOOVsTheorVsPbPb->Draw();
    lineUnity->Draw("SAME");
    graTHUFwdCentr020CentrVal->Draw("L SAME");
    graTAMUaHydroFwdCentr020Total->Draw("E3 SAME");
    graTAMUMUSICFwdCentr020Total->Draw("E3 SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.15, 0.88, "ALICE, #sqrt{#it{s}_{NN}} = 5.36 TeV, 2.5 < #it{y} < 4");
    TLegend *legendV2JpsiOOVsTheorVsPbPb1 = new TLegend(0.15,0.67,0.35,0.85);
    SetLegend(legendV2JpsiOOVsTheorVsPbPb1);
    legendV2JpsiOOVsTheorVsPbPb1->AddEntry(graTHUFwdCentr020CentrVal,"Tsinghua Transport + MUSIC Hydro.","L");
    legendV2JpsiOOVsTheorVsPbPb1->AddEntry(graTAMUaHydroFwdCentr020Total,"TAMU Transport + aHydro","L");
    legendV2JpsiOOVsTheorVsPbPb1->AddEntry(graTAMUMUSICFwdCentr020Total,"TAMU Transport + MUSIC","L");
    legendV2JpsiOOVsTheorVsPbPb1->Draw();

    pad21->cd();
    histGridV2JpsiFwdOOVsTheorVsPbPb->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiPbPbFwdCentr010->Draw("E2P SAME");
    graStatV2JpsiPbPbFwdCentr010->Draw("P SAME");
    graSystV2JpsiPbPbFwdCentr3050->Draw("E2P SAME");
    graStatV2JpsiPbPbFwdCentr3050->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");


    latexTitle->DrawLatex(0.03, 0.88, "J/#psi #rightarrow #mu^{+}#mu^{-}");
    TLegend *legendV2JpsiOOVsTheorVsPbPb2 = new TLegend(0.03,0.67,0.23,0.85);
    SetLegend(legendV2JpsiOOVsTheorVsPbPb2);
    legendV2JpsiOOVsTheorVsPbPb2->AddEntry(graSystV2JpsiOOFwdCentr020,"OO, 0#minus20%","FP");
    legendV2JpsiOOVsTheorVsPbPb2->AddEntry(graSystV2JpsiPbPbFwdCentr010,"Pb#minusPb, 0#minus10%","FP");
    legendV2JpsiOOVsTheorVsPbPb2->AddEntry(graSystV2JpsiPbPbFwdCentr3050,"Pb#minusPb, 30#minus50%","FP");
    legendV2JpsiOOVsTheorVsPbPb2->Draw();

    /*TLegend *legendV2JpsiOOVsTheorCentral = new TLegend(0.20,0.55,0.40,0.73);
    SetLegend(legendV2JpsiOOVsTheorCentral);
    legendV2JpsiOOVsTheorCentral->AddEntry(graTHUFwdCentr020CentrVal,"Tsinghua Transport + MUSIC Hydro.","L");
    legendV2JpsiOOVsTheorCentral->AddEntry(graTAMUaHydroFwdCentr020Total,"TAMU Transport + aHydro","L");
    legendV2JpsiOOVsTheorCentral->AddEntry(graTAMUMUSICFwdCentr020Total,"TAMU Transport + MUSIC","L");
    legendV2JpsiOOVsTheorCentral->AddEntry(graStatV2JpsiOOFwdCentr020,"Data, SP, |#Delta#it{#eta}| > 1.7","P");
    legendV2JpsiOOVsTheorCentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV");
    latexTitle->DrawLatex(0.20, 0.76, "J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4, 0#minus20%");*/

    /*canvasV2JpsiOOFwdVsTAMU->Divide(2,1);
    canvasV2JpsiOOFwdVsTAMU->cd(1);
    histGridV2JpsiFwdOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTAMUaHydroFwdCentr020s[3]->Draw("E3 SAME");
    graTAMUaHydroFwdCentr020s[0]->Draw("L SAME");
    graTAMUaHydroFwdCentr020s[1]->Draw("E3 SAME");
    graTAMUaHydroFwdCentr020s[2]->Draw("L SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.88, "ALICE, J/#psi #rightarrow #mu^{+}#mu^{-}");
    latexTitle->DrawLatex(0.20, 0.83, "#sqrt{#it{s}_{NN}} = 5.36 TeV, 2.5 < #it{y} < 4");
    latexTitle->DrawLatex(0.20, 0.75, "TAMU Transport + aHydro");   
    legendV2JpsiOOVsTAMUaHydro->Draw();

    canvasV2JpsiOOFwdVsTAMU->cd(2);
    histGridV2JpsiFwdOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTAMUMUSICFwdCentr020s[3]->Draw("E3 SAME");
    graTAMUMUSICFwdCentr020s[0]->Draw("L SAME");
    graTAMUMUSICFwdCentr020s[1]->Draw("E3 SAME");
    graTAMUMUSICFwdCentr020s[2]->Draw("L SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.88, "ALICE, J/#psi #rightarrow #mu^{+}#mu^{-}");
    latexTitle->DrawLatex(0.20, 0.83, "#sqrt{#it{s}_{NN}} = 5.36 TeV, 2.5 < #it{y} < 4");
    latexTitle->DrawLatex(0.20, 0.75, "TAMU Transport + MUSIC");*/


    /*TCanvas *canvasV2JpsiOOMidVsTAMU = new TCanvas("canvasV2JpsiOOMidVsTAMU", "", 1600, 600);
    canvasV2JpsiOOMidVsTAMU->Divide(2,1);
    canvasV2JpsiOOMidVsTAMU->cd(1);
    histGridV2JpsiMidOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTAMUaHydroMidCentr020s[3]->Draw("E3 SAME");
    graTAMUaHydroMidCentr020s[0]->Draw("L SAME");
    graTAMUaHydroMidCentr020s[1]->Draw("E3 SAME");
    graTAMUaHydroMidCentr020s[2]->Draw("L SAME");
    graSystV2JpsiOOMidCentr020->Draw("E2P SAME");
    graStatV2JpsiOOMidCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.75, "TAMU Transport + MUSIC");    
    legendV2JpsiOOVsTAMUMUSIC->Draw();

    canvasV2JpsiOOMidVsTAMU->cd(2);
    histGridV2JpsiMidOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTAMUMUSICMidCentr020s[3]->Draw("E3 SAME");
    graTAMUMUSICMidCentr020s[0]->Draw("L SAME");
    graTAMUMUSICMidCentr020s[1]->Draw("E3 SAME");
    graTAMUMUSICMidCentr020s[2]->Draw("L SAME");
    graSystV2JpsiOOMidCentr020->Draw("E2P SAME");
    graStatV2JpsiOOMidCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.75, "TAMU Transport + MUSIC");    
    legendV2JpsiOOVsTAMUMUSIC->Draw();*/
    

    canvasV2JpsiOOFwdVsTAMU->SaveAs("figures/v2JpsiOOFwdVsTAMU.pdf");
    canvasV2JpsiOOFwdVsTheorVsPbPb->SaveAs("figures/v2JpsiOOFwdVsTheorVsPbPb.pdf");
    //canvasV2JpsiOOMidVsTAMU->SaveAs("figures/v2JpsiOOMidVsTAMU.pdf");

    return;

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: Oxygen-Oxygen
    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    TCanvas *canvasV2JpsiOO = new TCanvas("canvasV2JpsiOO", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");
    graSystV2JpsiOOFwdCentr2060_clone->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060_clone->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV, J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4");

    TLegend *legendV2JpsiOO = new TLegend(0.20,0.65,0.40,0.78);
    SetLegend(legendV2JpsiOO);
    legendV2JpsiOO->AddEntry(graSystV2JpsiOOFwdCentr020,"0#minus20%","P");
    legendV2JpsiOO->AddEntry(graSystV2JpsiOOFwdCentr2060_clone,"20#minus60%","P");
    legendV2JpsiOO->Draw();


    TCanvas *canvasV2JpsiOOCentral = new TCanvas("canvasV2JpsiOOCentral", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary, OO, #sqrt{#it{s}_{NN}} = 5.36 TeV");
    latexTitle->DrawLatex(0.20, 0.82, "J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4, 0#minus20%");


    TCanvas *canvasV2JpsiOOSemicentral = new TCanvas("canvasV2JpsiOOSemicentral", "", 800, 600);
    histGridV2JpsiOO->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary, OO, #sqrt{#it{s}_{NN}} = 5.36 TeV");
    latexTitle->DrawLatex(0.20, 0.82, "J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4, 20#minus60%");

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: all collision systems comparison
    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    TCanvas *canvasV2JpsiAllSystems = new TCanvas("canvasV2JpsiAllSystems", "", 800, 600);
    histGridV2JpsiAllSystems->Draw();

    TLegend *legendV2Jpsi1 = new TLegend(0.20,0.72,0.80,0.82);
    SetLegend(legendV2Jpsi1);
    legendV2Jpsi1->SetNColumns(2);
    legendV2Jpsi1->AddEntry(graSystV2JpsipPbFwd,"2.03 < #it{y} < 3.53","P");
    legendV2Jpsi1->AddEntry(graSystV2JpsiPbpFwd,"#minus4.46 < #it{y} < #minus2.96","P");
    legendV2Jpsi1->Draw();

    TLegend *legendV2Jpsi2 = new TLegend(0.20,0.57,0.82,0.67);
    SetLegend(legendV2Jpsi2);
    legendV2Jpsi2->SetNColumns(2);
    legendV2Jpsi2->AddEntry(graSystV2JpsiOOFwdCentr2060,"OO, 20#minus60%","P");
    legendV2Jpsi2->AddEntry(graSystV2JpsiPbPbFwdCentr3050,"Pb#minusPb, 30#minus50%","P");
    legendV2Jpsi2->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary, J/#psi #rightarrow #mu^{+}#mu^{-}");
    latexTitle->DrawLatex(0.20, 0.82, "p#minusPb, #sqrt{#it{s}_{NN}} = 8.16 TeV, PLB 780 (2018)");
    latexTitle->DrawLatex(0.20, 0.67, "#sqrt{#it{s}_{NN}} = 5.36 TeV, 2.5 < #it{y} < 4");

    lineUnity->Draw("SAME");
    graSystV2JpsipPbFwd->Draw("E2P");
    graStatV2JpsipPbFwd->Draw("P SAME");
    graSystV2JpsiPbpFwd->Draw("E2P SAME");
    graStatV2JpsiPbpFwd->Draw("P SAME");
    graSystV2JpsiPbPbFwdCentr3050->Draw("E2P SAME");
    graStatV2JpsiPbPbFwdCentr3050->Draw("P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: OO vs Pb-Pb
    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    TCanvas *canvasV2JpsiOOvsPbPbCentral = new TCanvas("canvasV2JpsiOOvsPbPbCentral", "", 800, 600);
    histGridV2JpsiOOvsPbPb->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiPbPbFwdCentr010->Draw("E2P SAME");
    graStatV2JpsiPbPbFwdCentr010->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");
    
    TLegend *legendV2JpsiOOvsPbPbCentral = new TLegend(0.20,0.65,0.40,0.78);
    SetLegend(legendV2JpsiOOvsPbPbCentral);
    legendV2JpsiOOvsPbPbCentral->AddEntry(graSystV2JpsiPbPbFwdCentr010,"Pb#minusPb, 0#minus10%","P");
    legendV2JpsiOOvsPbPbCentral->AddEntry(graSystV2JpsiOOFwdCentr020,"OO, 0#minus20%","P");
    legendV2JpsiOOvsPbPbCentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "#sqrt{#it{s}_{NN}} = 5.36 TeV, J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4");


    TCanvas *canvasV2JpsiOOvsPbPbSemicentral = new TCanvas("canvasV2JpsiOOvsPbPbSemicentral", "", 800, 600);
    histGridV2JpsiOOvsPbPb->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiPbPbFwdCentr3050->Draw("E2P SAME");
    graStatV2JpsiPbPbFwdCentr3050->Draw("P SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");
    
    TLegend *legendV2JpsiOOvsPbPbSemicentral = new TLegend(0.20,0.65,0.40,0.78);
    SetLegend(legendV2JpsiOOvsPbPbSemicentral);
    legendV2JpsiOOvsPbPbSemicentral->AddEntry(graSystV2JpsiPbPbFwdCentr3050,"Pb#minusPb, 30#minus50%","P");
    legendV2JpsiOOvsPbPbSemicentral->AddEntry(graSystV2JpsiOOFwdCentr2060,"OO, 20#minus60%","P");
    legendV2JpsiOOvsPbPbSemicentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "#sqrt{#it{s}_{NN}} = 5.36 TeV, J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4");

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: model comparison
    TCanvas *canvasV2JpsiOOVsTheorCentral = new TCanvas("canvasV2JpsiOOVsTheorCentral", "", 800, 600);
    histGridV2JpsiFwdOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTHUFwdCentr020CentrVal->Draw("L SAME");
    //graStatV2JpsiFwdCentr020HydroTotal->Draw("E3 SAME");
    graTAMUaHydroFwdCentr020Total->Draw("E3 SAME");
    //graStatV2JpsiFwdCentr020MusicTotal->Draw("E3 SAME");
    graTAMUMUSICFwdCentr020Total->Draw("E3 SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    TLegend *legendV2JpsiOOVsTheorCentral = new TLegend(0.20,0.55,0.40,0.73);
    SetLegend(legendV2JpsiOOVsTheorCentral);
    legendV2JpsiOOVsTheorCentral->AddEntry(graTHUFwdCentr020CentrVal,"Tsinghua Transport + MUSIC Hydro.","L");
    legendV2JpsiOOVsTheorCentral->AddEntry(graTAMUaHydroFwdCentr020Total,"TAMU Transport + aHydro","L");
    legendV2JpsiOOVsTheorCentral->AddEntry(graTAMUMUSICFwdCentr020Total,"TAMU Transport + MUSIC","L");
    legendV2JpsiOOVsTheorCentral->AddEntry(graStatV2JpsiOOFwdCentr020,"Data, SP, |#Delta#it{#eta}| > 1.7","P");
    legendV2JpsiOOVsTheorCentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV");
    latexTitle->DrawLatex(0.20, 0.76, "J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4, 0#minus20%");


    return;


    TCanvas *canvasV2JpsiOOVsTheorSemicentral = new TCanvas("canvasV2JpsiOOVsTheorSemicentral", "", 800, 600);
    histGridV2JpsiFwdOOVsTheor->Draw();
    lineUnity->Draw("SAME");
    graTHUFwdCentr2060CentrVal->Draw("L SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");

    TLegend *legendV2JpsiOOVsTheorSemicentral = new TLegend(0.20,0.60,0.40,0.73);
    SetLegend(legendV2JpsiOOVsTheorSemicentral);
    legendV2JpsiOOVsTheorSemicentral->AddEntry(graTHUFwdCentr020CentrVal,"Tsinghua Transport + MUSIC Hydro.","L");
    legendV2JpsiOOVsTheorSemicentral->AddEntry(graStatV2JpsiOOFwdCentr020,"Data, SP, |#Delta#it{#eta}| > 1.7","P");
    legendV2JpsiOOVsTheorSemicentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV");
    latexTitle->DrawLatex(0.20, 0.76, "J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4, 20#minus60%");

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: mid vs forward rapidity
    TCanvas *canvasV2JpsiFwdVsMidCentral = new TCanvas("canvasV2JpsiFwdVsMidCentral", "", 800, 600);
    histGridV2JpsiFwdVsMid->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiOOMidCentr020->Draw("E2P SAME");
    graStatV2JpsiOOMidCentr020->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    TLegend *legendV2JpsiFwdVsMidCentral = new TLegend(0.50,0.27,0.80,0.40);
    SetLegend(legendV2JpsiFwdVsMidCentral);
    legendV2JpsiFwdVsMidCentral->AddEntry(graSystV2JpsiOOMidCentr020,"J/#psi #rightarrow e^{+}e^{-}, |#it{y}| < 0.9","P");
    legendV2JpsiFwdVsMidCentral->AddEntry(graSystV2JpsiOOFwdCentr020,"J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4","P");
    legendV2JpsiFwdVsMidCentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV, 0#minus20%");

    TCanvas *canvasV2JpsiMidFwdOOVsTheorCentral = new TCanvas("canvasV2JpsiMidFwdOOVsTheorCentral", "", 800, 600);
    histGridV2JpsiFwdVsMid->Draw();
    lineUnity->Draw("SAME");
    graTHUFwdCentr020CentrVal->Draw("L SAME");
    graTHUMid09Centr020CentrVal->Draw("L SAME");
    graSystV2JpsiOOMidCentr020->Draw("E2P SAME");
    graStatV2JpsiOOMidCentr020->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");

    latexTable.SetNDC();
    latexTable.SetTextSize(0.045);

    latexTable.SetTextAlign(22);
    latexTable.DrawLatex(0.66,0.43,"J/#psi #rightarrow #mu^{+}#mu^{-}");
    latexTable.DrawLatex(0.82,0.43,"J/#psi #rightarrow e^{+}e^{-}");
    latexTable.DrawLatex(0.66,0.37,"2.5 < #it{y} < 4");
    latexTable.DrawLatex(0.82,0.37,"|#it{y}| < 0.9");

    //latexTable.SetTextAlign(12);
    latexTable.DrawLatex(0.50,0.315,"Data");
    latexTable.DrawLatex(0.50,0.245,"Tsinghua model");

    TLegend *legendV2JpsiMidFwdOOVsTheorCentral = new TLegend(0.65,0.20,0.95,0.35);
    legendV2JpsiMidFwdOOVsTheorCentral->SetNColumns(2);
    legendV2JpsiMidFwdOOVsTheorCentral->SetBorderSize(0);
    legendV2JpsiMidFwdOOVsTheorCentral->SetFillStyle(0);
    legendV2JpsiMidFwdOOVsTheorCentral->SetMargin(0.15);
    legendV2JpsiMidFwdOOVsTheorCentral->SetTextSize(0.0);
    legendV2JpsiMidFwdOOVsTheorCentral->AddEntry(graStatV2JpsiOOFwdCentr020,  " ", "P");
    legendV2JpsiMidFwdOOVsTheorCentral->AddEntry(graStatV2JpsiOOMidCentr020,  " ", "P");
    legendV2JpsiMidFwdOOVsTheorCentral->AddEntry(graTHUFwdCentr020CentrVal, " ", "L");
    legendV2JpsiMidFwdOOVsTheorCentral->AddEntry(graTHUMid09Centr020CentrVal, " ", "L");
    legendV2JpsiMidFwdOOVsTheorCentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV, 0#minus20%");
    //latexTitle->DrawLatex(0.20, 0.76, "J/#psi #rightarrow #mu^{+}#mu^{-}, e^{+}e^{-}");


    TCanvas *canvasV2JpsiFwdVsMidSemicentral = new TCanvas("canvasV2JpsiFwdVsMidSemicentral", "", 800, 600);
    histGridV2JpsiFwdVsMid->Draw();
    lineUnity->Draw("SAME");
    graSystV2JpsiOOMidCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOMidCentr2060->Draw("P SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");

    TLegend *legendV2JpsiFwdVsMidSemicentral = new TLegend(0.50,0.27,0.80,0.40);
    SetLegend(legendV2JpsiFwdVsMidSemicentral);
    legendV2JpsiFwdVsMidSemicentral->AddEntry(graSystV2JpsiOOMidCentr2060,"J/#psi #rightarrow e^{+}e^{-}, |#it{y}| < 0.9","P");
    legendV2JpsiFwdVsMidSemicentral->AddEntry(graSystV2JpsiOOFwdCentr2060,"J/#psi #rightarrow #mu^{+}#mu^{-}, 2.5 < #it{y} < 4","P");
    legendV2JpsiFwdVsMidSemicentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV, 20#minus60%");

    
    TCanvas *canvasV2JpsiMidFwdOOVsTheorSemicentral = new TCanvas("canvasV2JpsiMidFwdOOVsTheorSemicentral", "", 800, 600);
    histGridV2JpsiFwdVsMid->Draw();
    lineUnity->Draw("SAME");
    graTHUFwdCentr2060CentrVal->Draw("L SAME");
    graTHUMid09Centr2060CentrVal->Draw("L SAME");
    graSystV2JpsiOOMidCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOMidCentr2060->Draw("P SAME");
    graSystV2JpsiOOFwdCentr2060->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr2060->Draw("P SAME");

    latexTable.SetNDC();
    latexTable.SetTextSize(0.045);

    latexTable.SetTextAlign(22);
    latexTable.DrawLatex(0.66,0.43,"J/#psi #rightarrow #mu^{+}#mu^{-}");
    latexTable.DrawLatex(0.82,0.43,"J/#psi #rightarrow e^{+}e^{-}");
    latexTable.DrawLatex(0.66,0.37,"2.5 < #it{y} < 4");
    latexTable.DrawLatex(0.82,0.37,"|#it{y}| < 0.9");

    //latexTable.SetTextAlign(12);
    latexTable.DrawLatex(0.50,0.315,"Data");
    latexTable.DrawLatex(0.50,0.245,"Tsinghua model");

    legendV2JpsiMidFwdOOVsTheorCentral->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary");
    latexTitle->DrawLatex(0.20, 0.82, "OO, #sqrt{#it{s}_{NN}} = 5.36 TeV, 20#minus60%");
    //latexTitle->DrawLatex(0.20, 0.76, "J/#psi #rightarrow #mu^{+}#mu^{-}, e^{+}e^{-}");

    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    // J/psi: all collision systems comparison
    // ++++++++++++++++++++++++++++++++++++++++++++++++++++++++ //
    TCanvas *canvasV2JpsiAllSpecies = new TCanvas("canvasV2JpsiAllSpecies", "", 800, 600);
    histGridV2JpsiAllSpecies->Draw();

    TLegend *legendV2JpsiAllSpecies1 = new TLegend(0.20,0.72,0.81,0.80);
    SetLegend(legendV2JpsiAllSpecies1);
    legendV2JpsiAllSpecies1->SetNColumns(2);
    legendV2JpsiAllSpecies1->AddEntry(graStatV2KzeroMidCentr010,"K_{S}^{0}","P");
    legendV2JpsiAllSpecies1->AddEntry(graStatV2LambdaMidCentr010,"#Lambda","P");
    legendV2JpsiAllSpecies1->Draw();

    TLegend *legendV2JpsiAllSpecies2 = new TLegend(0.20,0.60,0.82,0.68);
    SetLegend(legendV2JpsiAllSpecies2);
    legendV2JpsiAllSpecies2->SetNColumns(2);
    legendV2JpsiAllSpecies2->AddEntry(graStatV2DzeroMidCentr020,"Prompt D^{0}, |#Delta#it{#eta}| > 1.3","P");
    legendV2JpsiAllSpecies2->AddEntry(graStatV2JpsiOOFwdCentr020,"J/#psi, |#Delta#it{#eta}| > 1.7","P");
    legendV2JpsiAllSpecies2->Draw();

    latexTitle->DrawLatex(0.20, 0.88, "ALICE Preliminary, OO,  #sqrt{#it{s}_{NN}} = 5.36 TeV");
    latexTitle->DrawLatex(0.20, 0.80, "2PC, 0#minus10%, 1.2 < |#Delta#it{#eta}| < 1.8");
    latexTitle->DrawLatex(0.20, 0.68, "SP, 0#minus20%");

    lineUnity->Draw("SAME");
    graStatV2KzeroMidCentr010->Draw("P SAME");
    graSyst1V2KzeroMidCentr010->Draw("E2P SAME");
    graStatV2LambdaMidCentr010->Draw("P SAME");
    graSyst1V2LambdaMidCentr010->Draw("E2P SAME");
    graStatV2DzeroMidCentr020->Draw("P SAME");
    graSyst1V2DzeroMidCentr020->Draw("E2P SAME");
    graStatV2JpsiOOFwdCentr020->Draw("P SAME");
    graSystV2JpsiOOFwdCentr020->Draw("E2P SAME");
    //graStatV2PiMidCentr010->Draw("P SAME");

    TFile *fOut = new TFile("v2Jpsi.root", "RECREATE");
    graSystV2JpsiOOFwdCentr020->Write("syst_jpsi_v2_centr_0_20");
    graStatV2JpsiOOFwdCentr020->Write("stat_jpsi_v2_centr_0_20");
    graSystV2JpsiOOFwdCentr2060_clone->Write("syst_jpsi_v2_centr_20_60");
    graStatV2JpsiOOFwdCentr2060_clone->Write("stat_jpsi_v2_centr_20_60");
    fOut->Close();



    ////////////////////////////////////////////////////////////////////////////////////
    canvasV2JpsiOO->SaveAs("figures/jpsi_v2_OO.pdf");
    canvasV2JpsiOOCentral->SaveAs("figures/jpsi_v2_OO_central.pdf");
    canvasV2JpsiOOSemicentral->SaveAs("figures/jpsi_v2_OO_semicentral.pdf");
    canvasV2JpsiAllSystems->SaveAs("figures/jpsi_v2_all_systems.pdf");
    canvasV2JpsiOOvsPbPbCentral->SaveAs("figures/jpsi_v2_OO_vs_PbPb_central.pdf");
    canvasV2JpsiOOvsPbPbSemicentral->SaveAs("figures/jpsi_v2_OO_vs_PbPb_semicentral.pdf");
    canvasV2JpsiOOVsTheorCentral->SaveAs("figures/jpsi_v2_OO_vs_theory_central.pdf");
    canvasV2JpsiOOVsTheorSemicentral->SaveAs("figures/jpsi_v2_OO_vs_theory_semicentral.pdf");
    canvasV2JpsiFwdVsMidCentral->SaveAs("figures/jpsi_v2_fwd_vs_mid_central.pdf");
    canvasV2JpsiFwdVsMidSemicentral->SaveAs("figures/jpsi_v2_fwd_vs_mid_semicentral.pdf");
    canvasV2JpsiAllSpecies->SaveAs("figures/jpsi_v2_all_species.pdf");
    canvasV2JpsiMidFwdOOVsTheorCentral->SaveAs("figures/jpsi_v2_OO_mid_fwd_vs_theory_central.pdf");
    canvasV2JpsiMidFwdOOVsTheorSemicentral->SaveAs("figures/jpsi_v2_OO_mid_fwd_vs_theory_semicentral.pdf");

}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
TGraphAsymmErrors* DoGraphFromTHU(string fInName) {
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
std::vector<TGraphErrors*> DoGraphFromTAMU(string fInName) {

    std::vector<TGraphErrors*> graphs;

    graphs.push_back(new TGraphErrors()); // prim
    graphs.push_back(new TGraphErrors()); // regen
    graphs.push_back(new TGraphErrors()); // bfeed
    graphs.push_back(new TGraphErrors()); // total

    graphs[0]->SetName("prim");
    graphs[1]->SetName("regen");
    graphs[2]->SetName("bfeed");
    graphs[3]->SetName("total");

    std::ifstream file(fInName);

    if (!file.is_open()) {
        std::cerr << "Error opening file: " << fInName << std::endl;
        return graphs;
    }

    std::string line;
    std::getline(file, line); // Skip header

    int i = 0;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        std::istringstream iss(line);
        double pT, prim, regen, regen_err;
        double bfeed, total, total_err;

        if (!(iss >> pT >> prim >> regen >> regen_err >> bfeed >> total >> total_err))
            continue;

        graphs[0]->SetPoint(i, pT, prim);
        graphs[1]->SetPoint(i, pT, regen);
        graphs[2]->SetPoint(i, pT, bfeed);
        graphs[3]->SetPoint(i, pT, total);

        graphs[0]->SetPointError(i, 0., 0.);
        graphs[1]->SetPointError(i, 0., regen_err);
        graphs[2]->SetPointError(i, 0., 0.);
        graphs[3]->SetPointError(i, 0., total_err);

        i++;
    }

    graphs[0]->SetLineColorAlpha(kOrange+7,0.5);
    graphs[0]->SetLineWidth(1);

    graphs[1]->SetFillColorAlpha(kAzure+4,0.5);
    graphs[1]->SetLineColorAlpha(kAzure+4,0.5);
    graphs[1]->SetLineWidth(1);

    graphs[2]->SetLineColorAlpha(kGreen+2,0.5);
    graphs[2]->SetLineWidth(1);

    graphs[3]->SetFillColorAlpha(kRed+1,0.8);
    graphs[3]->SetLineColorAlpha(kRed+1,0.8);
    graphs[3]->SetLineWidth(1);

    return graphs;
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