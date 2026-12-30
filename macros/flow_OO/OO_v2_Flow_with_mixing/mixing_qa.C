void LoadStyle();
void SetLegend(TLegend *);
void DoRatioPlot(TH1D *, TH1D *, string, string, string);


void mixing_qa() {
    LoadStyle();
    TFile *fIn = TFile::Open("figures/centrality_0_20/fit_results.root");

    double minPt[] = {0, 2, 4, 6};
    double maxPt[] = {2, 4, 6, 8};

    for (int i = 0;i < 4;i++) {
        TList *listMass = (TList*) fIn->Get(Form("Mass_SEME_%1.0f_%1.0f", minPt[i], maxPt[i]));
        TH1D *hMassSEPM = (TH1D*) listMass->FindObject(Form("Save_Mass_PM_Proj_Mass_Pt_centrFT0C_V2_SEPM_Pxyz_2.1_4.9_%1.0f_%1.0f_0_20_rebin_x", minPt[i], maxPt[i]));
        TH1D *hMassMEPM = (TH1D*) listMass->FindObject(Form("Save_Mass_PM_Proj_Mass_Pt_centrFT0C_V2_MEPM_Pxyz_2.1_4.9_%1.0f_%1.0f_0_5_rebin_x", minPt[i], maxPt[i]));

        TH1D *hMassSEPP = (TH1D*) listMass->FindObject(Form("Save_Mass_PP_Proj_Mass_Pt_centrFT0C_V2_SEPP_Pxyz_2.1_4.9_%1.0f_%1.0f_0_20_rebin_x", minPt[i], maxPt[i]));
        TH1D *hMassMEPP = (TH1D*) listMass->FindObject(Form("Save_Mass_PP_Proj_Mass_Pt_centrFT0C_V2_MEPP_Pxyz_2.1_4.9_%1.0f_%1.0f_0_5_rebin_x", minPt[i], maxPt[i]));

        TH1D *hMassSEMM = (TH1D*) listMass->FindObject(Form("Save_Mass_MM_Proj_Mass_Pt_centrFT0C_V2_SEMM_Pxyz_2.1_4.9_%1.0f_%1.0f_0_20_rebin_x", minPt[i], maxPt[i]));
        TH1D *hMassMEMM = (TH1D*) listMass->FindObject(Form("Save_Mass_MM_Proj_Mass_Pt_centrFT0C_V2_MEMM_Pxyz_2.1_4.9_%1.0f_%1.0f_0_5_rebin_x", minPt[i], maxPt[i]));

        TList *listV2 = (TList*) fIn->Get(Form("V2_SEME_%1.0f_%1.0f", minPt[i], maxPt[i]));
        TH1D *hV2SEPM = (TH1D*) listV2->FindObject(Form("Save_V2_PM_Proj_Mass_Pt_centrFT0C_V2_SEPM_Projx_2.1_4.9_%1.0f_%1.0f_0_20_rebin", minPt[i], maxPt[i]));
        TH1D *hV2MEPM = (TH1D*) listV2->FindObject(Form("Save_V2_PM_Proj_Mass_Pt_centrFT0C_V2_MEPM_Projx_2.1_4.9_%1.0f_%1.0f_0_20_rebin", minPt[i], maxPt[i]));

        TH1D *hV2SEPP = (TH1D*) listV2->FindObject(Form("Save_V2_PP_Proj_Mass_Pt_centrFT0C_V2_SEPP_Projx_2.1_4.9_%1.0f_%1.0f_0_20_rebin", minPt[i], maxPt[i]));
        TH1D *hV2MEPP = (TH1D*) listV2->FindObject(Form("Save_V2_PP_Proj_Mass_Pt_centrFT0C_V2_MEPP_Projx_2.1_4.9_%1.0f_%1.0f_0_20_rebin", minPt[i], maxPt[i]));

        TH1D *hV2SEMM = (TH1D*) listV2->FindObject(Form("Save_V2_MM_Proj_Mass_Pt_centrFT0C_V2_SEMM_Projx_2.1_4.9_%1.0f_%1.0f_0_20_rebin", minPt[i], maxPt[i]));
        TH1D *hV2MEMM = (TH1D*) listV2->FindObject(Form("Save_V2_MM_Proj_Mass_Pt_centrFT0C_V2_MEMM_Projx_2.1_4.9_%1.0f_%1.0f_0_20_rebin", minPt[i], maxPt[i]));


        hMassSEPM->SetMarkerStyle(20); hMassSEPM->SetMarkerColor(kBlack); hMassSEPM->SetLineColor(kBlack);
        hMassSEPP->SetMarkerStyle(20); hMassSEPP->SetMarkerColor(kBlack); hMassSEPP->SetLineColor(kBlack);
        hMassSEMM->SetMarkerStyle(20); hMassSEMM->SetMarkerColor(kBlack); hMassSEMM->SetLineColor(kBlack);

        hMassMEPM->SetMarkerStyle(20); hMassMEPM->SetMarkerColor(kAzure+4); hMassMEPM->SetLineColor(kAzure+4);
        hMassMEPP->SetMarkerStyle(20); hMassMEPP->SetMarkerColor(kAzure+4); hMassMEPP->SetLineColor(kAzure+4);
        hMassMEMM->SetMarkerStyle(20); hMassMEMM->SetMarkerColor(kAzure+4); hMassMEMM->SetLineColor(kAzure+4);

        hV2SEPM->SetMarkerStyle(20); hV2SEPM->SetMarkerColor(kBlack); hV2SEPM->SetLineColor(kBlack);
        hV2SEPP->SetMarkerStyle(20); hV2SEPP->SetMarkerColor(kBlack); hV2SEPP->SetLineColor(kBlack);
        hV2SEMM->SetMarkerStyle(20); hV2SEMM->SetMarkerColor(kBlack); hV2SEMM->SetLineColor(kBlack);

        hV2MEPM->SetMarkerStyle(20); hV2MEPM->SetMarkerColor(kAzure+4); hV2MEPM->SetLineColor(kAzure+4);
        hV2MEPP->SetMarkerStyle(20); hV2MEPP->SetMarkerColor(kAzure+4); hV2MEPP->SetLineColor(kAzure+4);
        hV2MEMM->SetMarkerStyle(20); hV2MEMM->SetMarkerColor(kAzure+4); hV2MEMM->SetLineColor(kAzure+4);

        TLegend *legendMassV2PM = new TLegend(0.60,0.75,0.80,0.88);
        SetLegend(legendMassV2PM);
        legendMassV2PM->AddEntry(hMassSEPM,"Same Event [PM]","P");
        legendMassV2PM->AddEntry(hMassMEPM,"Mixed Event [PM]","P");
        legendMassV2PM->Draw();

        TLegend *legendMassV2PP = new TLegend(0.60,0.75,0.80,0.88);
        SetLegend(legendMassV2PP);
        legendMassV2PP->AddEntry(hMassSEPP,"Same Event [PP]","P");
        legendMassV2PP->AddEntry(hMassMEPP,"Mixed Event [PP]","P");
        legendMassV2PP->Draw();

        TLegend *legendMassV2MM = new TLegend(0.60,0.75,0.80,0.88);
        SetLegend(legendMassV2MM);
        legendMassV2MM->AddEntry(hMassSEMM,"Same Event [MM]","P");
        legendMassV2MM->AddEntry(hMassMEMM,"Mixed Event [MM]","P");
        legendMassV2MM->Draw();


        TH2D *hGridV2 = new TH2D("hGridV2", ";#it{m} (GeV/#it{c}^{2});#it{#nu}_{2}", 100, 2.5, 4.5, 100, -0.5, 0.5);
        TCanvas *canvasMassV2 = new TCanvas("canvasMassV2", "", 1800, 1200);
        canvasMassV2->Divide(3,2);

        canvasMassV2->cd(1);
        hMassSEPM->SetTitle("");
        hMassSEPM->GetXaxis()->SetRangeUser(2.5,4.5);
        hMassSEPM->GetXaxis()->SetTitle("#it{m} (GeV/#it{c}^{2})");
        hMassSEPM->GetYaxis()->SetTitle("d#it{N}/d#it{m} (GeV/#it{c}^{2})^{-1}");
        hMassSEPM->Draw("EP");
        hMassMEPM->Draw("EP SAME");
        legendMassV2PM->Draw();

        canvasMassV2->cd(2);
        hMassSEPP->SetTitle("");
        hMassSEPP->GetXaxis()->SetRangeUser(2.5,4.5);
        hMassSEPP->GetXaxis()->SetTitle("#it{m} (GeV/#it{c}^{2})");
        hMassSEPP->GetYaxis()->SetTitle("d#it{N}/d#it{m} (GeV/#it{c}^{2})^{-1}");
        hMassSEPP->Draw("EP");
        hMassMEPP->Draw("EP SAME");
        legendMassV2PP->Draw();

        canvasMassV2->cd(3);
        hMassSEMM->SetTitle("");
        hMassSEMM->GetXaxis()->SetRangeUser(2.5,4.5);
        hMassSEMM->GetXaxis()->SetTitle("#it{m} (GeV/#it{c}^{2})");
        hMassSEMM->GetYaxis()->SetTitle("d#it{N}/d#it{m} (GeV/#it{c}^{2})^{-1}");
        hMassSEMM->Draw("EP");
        hMassMEMM->Draw("EP SAME");
        legendMassV2MM->Draw();

        canvasMassV2->cd(4);
        hGridV2->Draw();
        hV2SEPM->Draw("EP SAME");
        hV2MEPM->Draw("EP SAME");

        canvasMassV2->cd(5);
        hGridV2->Draw();
        hV2SEPP->Draw("EP SAME");
        hV2MEPP->Draw("EP SAME");

        canvasMassV2->cd(6);
        hGridV2->Draw();
        hV2SEMM->Draw("EP SAME");
        hV2MEMM->Draw("EP SAME");

        canvasMassV2->SaveAs(Form("qa_plots/qa_mixing_%1.0f_%1.0f.pdf", minPt[i], maxPt[i]));
    }


    return;


    
    /*DoRatioPlot(hMassSEPM, hMassMEPM, "SEPM", "MEPM", "Mass");
    DoRatioPlot(hMassSEPP, hMassMEPP, "SEPP", "MEPP", "Mass");
    DoRatioPlot(hMassSEMM, hMassMEMM, "SEMM", "MEMM", "Mass");

    DoRatioPlot(hV2SEPM, hV2MEPM, "SEPM", "MEPM", "V2");
    DoRatioPlot(hV2SEPP, hV2MEPP, "SEPP", "MEPP", "V2");
    DoRatioPlot(hV2SEMM, hV2MEMM, "SEMM", "MEMM", "V2");*/
}
////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
void DoRatioPlot(TH1D *h1, TH1D *h2, string h1Name, string h2Name, string var) {
    h1->SetMarkerStyle(20);
    h1->SetMarkerColor(kRed+1);
    h1->SetLineColor(kRed+1);

    h2->SetMarkerStyle(20);
    h2->SetMarkerColor(kAzure+4);
    h2->SetLineColor(kAzure+4);

    TH1D *hRatio = (TH1D*) h1->Clone("hRatio");
    hRatio->Divide(h2);
    hRatio->SetMarkerStyle(20);
    hRatio->SetMarkerColor(kBlack);
    hRatio->SetLineColor(kBlack);


    TCanvas *canvas = new TCanvas("canvas", "", 800, 700);
    gStyle->SetOptStat(false);

    // Pads
    TPad* pad1 = new TPad("pad1", "Histograms", 0, 0.30, 1, 1);
    TPad* pad2 = new TPad("pad2", "Ratio", 0, 0, 1, 0.30);

    pad1->SetBottomMargin(0.02);
    pad1->SetLeftMargin(0.12);
    pad1->SetRightMargin(0.05);

    pad2->SetTopMargin(0.03);
    pad2->SetBottomMargin(0.30);
    pad2->SetLeftMargin(0.12);
    pad2->SetRightMargin(0.05);

    pad1->Draw();
    pad2->Draw();

    pad1->cd();
    h1->SetTitle("");
    h1->GetXaxis()->SetLabelSize(0);
    h1->GetXaxis()->SetTitleSize(0);
    h1->Draw("EP");
    h2->Draw("EP SAME");

    TLegend *legend = new TLegend(0.20,0.70,0.40,0.88);
    SetLegend(legend);
    legend->AddEntry(h1,h1Name.c_str(),"P");
    legend->AddEntry(h2,h2Name.c_str(),"P");
    legend->Draw();

    pad2->cd();
    TH2D *hGridRatio = new TH2D("hGridRatio", ";#it{m} (GeV/#it{c}^{2});Ratio", 100, 2.1, 4.9, 100, 0, 2);
    hGridRatio->Draw();
    hGridRatio->GetXaxis()->SetLabelSize(0.105);
    hGridRatio->GetXaxis()->SetTitleSize(0.105);
    hGridRatio->GetYaxis()->SetNdivisions(505);
    hGridRatio->GetYaxis()->SetTitleOffset(0.55);
    hGridRatio->GetYaxis()->SetLabelSize(0.105);
    hGridRatio->GetYaxis()->SetTitleSize(0.105);
    hGridRatio->Draw();

    TLine *lineUnity = new TLine(2.1, 1, 4.9, 1);
    lineUnity->SetLineColor(kGray+2);
    lineUnity->SetLineWidth(2);
    lineUnity->SetLineStyle(kDashed);
    lineUnity->Draw();
    hRatio->Draw("EP SAME");

    canvas->SaveAs(Form("qa_plots/%s_%s_%s.pdf", var.c_str(), h1Name.c_str(), h1Name.c_str()));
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