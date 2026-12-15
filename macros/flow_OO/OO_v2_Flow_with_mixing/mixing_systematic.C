void LoadStyle();
void SetLegend(TLegend *);
void SetGraph(TGraphErrors *, Color_t , double , int , double , bool );
void SetAsymmGraph(TGraphAsymmErrors *, Color_t , double , int , double , bool );
TGraphAsymmErrors* DoGraphFromTheory(string);

void mixing_systematic() {
    LoadStyle();
    const int nPtBins = 4;
    double minPtBins[] = {0, 2, 4, 6};
    double maxPtBins[] = {2, 4, 6, 8};
    double ptJpsiWidth[] = {0, 0, 0, 0};
    double ptJpsiSyst[] = {0.15, 0.15, 0.15, 0.15};
    double ptJpsi[] = {1.28, 2.87, 4.82, 6.84};

    double v2JpsiValsDefaultEM[] = {0.0151061, 0.0374051, 0.0662193, 0.118793};
    double v2JpsiStatsDefaultEM[] = {0.0165277, 0.0179917, 0.0294361, 0.046473};
    double v2JpsiSystsDefaultEM[] = {0.00075515, 0.00229006, 0.00383269, 0.00481231};

    TGraphErrors *graStatV2JpsiDefaultEM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsDefaultEM, ptJpsiWidth, v2JpsiStatsDefaultEM);
    SetGraph(graStatV2JpsiDefaultEM, kRed+1, 1.5, 20, 1, false);
    
    TGraphErrors *graSystV2JpsiDefaultEM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsDefaultEM, ptJpsiSyst, v2JpsiSystsDefaultEM);
    SetGraph(graSystV2JpsiDefaultEM, kRed+1, 1.5, 20, 1, true);

    double v2JpsiValsVariant1EM[] = {0.0154249, 0.0457964, 0.0696706, 0.086939};
    double v2JpsiStatVariant1EM[] = {0.016845, 0.01855, 0.029901, 0.0480023};
    double v2JpsiSystVariant1EM[] = {0.000942732, 0.0023856, 0.00405912, 0.00539542};

    TGraphErrors *graStatV2JpsiVariant1EM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsVariant1EM, ptJpsiWidth, v2JpsiStatVariant1EM);
    SetGraph(graStatV2JpsiVariant1EM, kBlue+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiVariant1EM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsVariant1EM, ptJpsiSyst, v2JpsiSystVariant1EM);
    SetGraph(graSystV2JpsiVariant1EM, kBlue+1, 1.5, 20, 1, true);

    double v2JpsiValsVariant2EM[] = {0.00640904, 0.0377834, 0.0705272, 0.100391};
    double v2JpsiStatVariant2EM[] = {0.0163163, 0.0176807, 0.0289054, 0.0461183};
    double v2JpsiSystVariant2EM[] = {0.000964062, 0.00225209, 0.00360585, 0.00553521};

    TGraphErrors *graStatV2JpsiVariant2EM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsVariant2EM, ptJpsiWidth, v2JpsiStatVariant2EM);
    SetGraph(graStatV2JpsiVariant2EM, kGreen+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiVariant2EM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsVariant2EM, ptJpsiSyst, v2JpsiSystVariant2EM);
    SetGraph(graSystV2JpsiVariant2EM, kGreen+1, 1.5, 20, 1, true);

    double v2JpsiValsVariant3EM[] = {0.0106609, 0.0499745, 0.0691668, 0.0919729};
    double v2JpsiStatVariant3EM[] = {0.016625, 0.0180148, 0.0292094, 0.0503962};
    double v2JpsiSystVariant3EM[] = {0.00103371, 0.00229221, 0.00406239, 0.00508853};

    TGraphErrors *graStatV2JpsiVariant3EM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsVariant3EM, ptJpsiWidth, v2JpsiStatVariant3EM);
    SetGraph(graStatV2JpsiVariant3EM, kMagenta+1, 1.5, 20, 1, false);

    TGraphErrors *graSystV2JpsiVariant3EM = new TGraphErrors(nPtBins, ptJpsi, v2JpsiValsVariant3EM, ptJpsiSyst, v2JpsiSystVariant3EM);
    SetGraph(graSystV2JpsiVariant3EM, kMagenta+1, 1.5, 20, 1, true);


    TH2D *histGridV2Jpsi = new TH2D("histGridV2Jpsi", ";#it{p}_{T} (GeV/#it{c});#it{#nu}_{2}^{SP} {|#Delta#it{#eta}| > 1.7}", 100, 0, 8, 100, -0.10, 0.30);

    TLine *lineUnityVsPt = new TLine(0, 0, 8, 0);
    lineUnityVsPt->SetLineColor(kGray+2);
    lineUnityVsPt->SetLineWidth(2);
    lineUnityVsPt->SetLineStyle(kDashed);

    TCanvas *canvasV2Jpsi = new TCanvas("canvasV2Jpsi", "", 800, 600);
    histGridV2Jpsi->Draw();
    lineUnityVsPt->Draw("SAME");
    graSystV2JpsiDefaultEM->Draw("E2P SAME");
    graStatV2JpsiDefaultEM->Draw("EP SAME");

    graSystV2JpsiVariant1EM->Draw("E2P SAME");
    graStatV2JpsiVariant1EM->Draw("EP SAME");

    graSystV2JpsiVariant2EM->Draw("E2P SAME");
    graStatV2JpsiVariant2EM->Draw("EP SAME");

    graSystV2JpsiVariant3EM->Draw("E2P SAME");
    graStatV2JpsiVariant3EM->Draw("EP SAME");

    TLegend *legendV2Jpsi = new TLegend(0.20,0.70,0.40,0.88);
    SetLegend(legendV2Jpsi);
    legendV2Jpsi->AddEntry(graSystV2JpsiDefaultEM,"Vtx1,CentralityFT0C5","P");
    legendV2Jpsi->AddEntry(graSystV2JpsiVariant3EM,"Vtx2,CentralityFT0C1","P");
    legendV2Jpsi->AddEntry(graSystV2JpsiVariant1EM,"Vtx2,CentralityFT0C3","P");
    legendV2Jpsi->AddEntry(graSystV2JpsiVariant2EM,"Vtx2,CentralityFT0C5","P");
    legendV2Jpsi->Draw();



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