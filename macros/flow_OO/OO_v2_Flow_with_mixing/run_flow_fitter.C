void run_flow_fitter()
{
    gROOT->ProcessLine(".L FlowAnalysis_Helper.cxx+");
    gROOT->ProcessLine(".L FlowAnalysis_Fitting.cxx+");
    //gROOT->ProcessLine(".L flow_fitter.C+");
    //gROOT->ProcessLine("flow_fitter(0,4,0)"); //0,4,0 (beta fix) , 0,4,1 (beta free)
    gROOT->ProcessLine(".L flow_fitter_syst.C+");
    gROOT->ProcessLine("flow_fitter_syst()");
}