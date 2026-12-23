# need in case you are running on macOS and using ROOT into a aliBuild
export DYLD_LIBRARY_PATH="/Users/lucamicheletti/alice/sw/osx_arm64/FairLogger/v2.3.1-local1/lib:${DYLD_LIBRARY_PATH}"

root -l run_flow_fitter.C