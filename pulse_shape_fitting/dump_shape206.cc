// Dump the CMSSW HcalSiPMShape(206) nt_ array as a Python list literal.
// Compile with: g++ -o dump_shape206 dump_shape206.cc \
//   -I$CMSSW_RELEASE_BASE/src -I$CMSSW_BASE/src \
//   -L$CMSSW_RELEASE_BASE/lib/$SCRAM_ARCH \
//   -lSimCalorimetryHcalSimAlgos -lCalibCalorimetryHcalAlgos \
//   $(root-config --libs) -Wl,-rpath,$CMSSW_RELEASE_BASE/lib/$SCRAM_ARCH
// Or just: scram b && scram build dump_shape206 (if placed in a test/ dir with BuildFile)
//
// Easier: source cmsenv then run directly via the build system (see dump_shape206_run.sh).

#include "SimCalorimetry/HcalSimAlgos/interface/HcalSiPMShape.h"
#include <iostream>
#include <iomanip>

int main() {
    HcalSiPMShape shape(206);
    int n = shape.nBins();   // 500
    std::cout << std::scientific << std::setprecision(8);
    std::cout << "# CMSSW HcalSiPMShape(206) nt_ array — " << n << " bins at 0.5 ns\n";
    std::cout << "_LUT_206_CMSSW = np.array([\n";
    for (int i = 0; i < n; ++i) {
        if (i % 8 == 0) std::cout << "    ";
        std::cout << shape[i];
        if (i < n - 1) std::cout << ", ";
        if ((i + 1) % 8 == 0 || i == n - 1) std::cout << "\n";
    }
    std::cout << "], dtype=float)\n";
    return 0;
}
