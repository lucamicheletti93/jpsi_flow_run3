void run_flow_fitter(bool doSyst = false)
{
    gROOT->ProcessLine(".L FlowAnalysis_Helper.cxx+");
    gROOT->ProcessLine(".L FlowAnalysis_Fitting.cxx+");

    gROOT->ProcessLine(".L flow_fitter.C+");
    gROOT->ProcessLine("flow_fitter(0,4,0)"); //0,4,0 (beta fix) , 0,4,1 (beta free)
    if (doSyst) {
        gROOT->ProcessLine(".L flow_fitter_syst.C+");
        gROOT->ProcessLine("flow_fitter_syst()");
    } else {
        gROOT->ProcessLine(".L flow_fitter.C+");
        gROOT->ProcessLine("flow_fitter(0,4,0)"); //0,4,0 (beta fix) , 0,4,1 (beta free)
    }
}