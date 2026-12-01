#include <string>
#include <vector>
#include <utility>
#include <iostream>

namespace HS {
namespace FIT {

    class MesonExCrossSection {

    public:
        
        // Print available run periods
        void PrintRunPeriods() const;

        // Set run period
        void SetRunPeriod(const std::string& runPeriod_input);
    
        // Return target thickness
        double GetTargetThickness() const;

        // Return photon flux
        double GetPhotonFlux() const;

    private:

        // Helper to find index
        int GetRunPeriodIndex(const std::string& runPeriodName) const;

        std::string runPeriod = "";
        double targetThickness = 0.0;
        double photonFlux = 0.0;

        // {runPeriodName,RunPeriodIndex}
        const std::vector<std::pair<std::string, int>> runPeriodList = {
            {"FALL_18_INBENDING", 0},
            {"FALL_18_OUTBENDING", 1},
            {"SPRING_19_INBENDING", 2},
            {"RGA_ALL",3}
        };

        // {thickness,flux}
        const std::vector<std::pair<double, double>> runPeriodValues = {
            {2.115e-13, 5.6548487e14},
            {2.115e-13, 4.9149101e14},
            {2.115e-13, 7.7644040e14},
            {2.115e-13, 1.83341628e15}
        };

    };

} // namespace FIT
} // namespace HS
