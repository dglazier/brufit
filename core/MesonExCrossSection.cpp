#include "MesonExCrossSection.h"
#include <cstdlib>

namespace HS {
namespace FIT {


    void MesonExCrossSection::PrintRunPeriods() const {
        std::cout << "Use following to select run period info:\n";
        for (const auto &p : runPeriodList) {
            std::cout << "  " << p.first << '\n';
        }
    }

    void MesonExCrossSection::SetRunPeriod(const std::string& runPeriod_input) {
        int index = GetRunPeriodIndex(runPeriod_input);
        
        if (index != -1) {
            runPeriod = runPeriod_input;
            targetThickness = runPeriodValues[index].first;
            photonFlux = runPeriodValues[index].second;
            std::cout << "MesonExCrossSection::SetRunPeriod() using " << runPeriod << std::endl;
        } else {
            std::cout << "Run period '" << runPeriod_input << "' not found, aborting." << std::endl;
            std::exit(1);
        }
    }

    int MesonExCrossSection::GetRunPeriodIndex(const std::string& runPeriodName) const {
        for (const auto& pair : runPeriodList) {
            if (pair.first == runPeriodName) {
                return pair.second; // Added missing semicolon here
            }
        }
        return -1;
    }

    double MesonExCrossSection::GetTargetThickness() const {
        return targetThickness;
    }

    double MesonExCrossSection::GetPhotonFlux() const {
        return photonFlux;
    }

} // namespace FIT
} // namespace HS
