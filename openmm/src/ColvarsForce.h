#ifndef OPENMM_COLVARS_FORCE_H
#define OPENMM_COLVARS_FORCE_H

#include "openmm/Context.h"
#include "openmm/Force.h"

#include <string>
#include <vector>

namespace ColvarsPlugin {

class ColvarsForceImpl;

/// OpenMM Force wrapper for the Colvars collective variable module.
///
/// The Colvars configuration uses the native OpenMM/GROMACS unit system by
/// default: nanometers for length and kJ/mol for energy. OpenMM positions,
/// energies, and forces are passed through without a custom conversion layer.
class ColvarsForce : public OpenMM::Force {
public:
    enum class ConfigSource {
        File,
        String
    };

    enum class PbcMode {
        Auto,
        Enabled,
        Disabled
    };

    explicit ColvarsForce(const std::string& configFile);

    ColvarsForce(const std::string& configFile,
                 const std::string& outputPrefix);

    static ColvarsForce fromConfigString(const std::string& configString,
                                         const std::string& outputPrefix);

    ConfigSource getConfigSource() const;
    const std::string& getConfig() const;

    void setConfigFile(const std::string& configFile);
    void setConfigString(const std::string& configString);

    const std::string& getOutputPrefix() const;
    void setOutputPrefix(const std::string& outputPrefix);

    const std::string& getRestartOutputPrefix() const;
    void setRestartOutputPrefix(const std::string& restartOutputPrefix);

    const std::string& getRestartInputPrefix() const;
    void setRestartInputPrefix(const std::string& restartInputPrefix);

    int getRestartFrequency() const;
    void setRestartFrequency(int restartFrequency);

    double getTargetTemperature() const;
    void setTargetTemperature(double temperatureK);

    int getRandomSeed() const;
    void setRandomSeed(int seed);

    const std::string& getUnitSystem() const;

    int getNumParticleCharges() const;
    double getParticleCharge(int particleIndex) const;
    void setParticleCharge(int particleIndex, double chargeElementary);
    void setParticleCharges(const std::vector<double>& chargesElementary);

    bool usesPeriodicBoundaryConditions() const override;
    void setUsesPeriodicBoundaryConditions(bool usesPbc);
    PbcMode getPbcMode() const;
    void setPbcMode(PbcMode mode);

    /// Evaluate Colvars at the final coordinates of a run and write all its output files.
    ///
    /// OpenMM integrators do not compute forces at the end of the last step. Call this after
    /// Integrator::step() to get the same final step and output as in other MD engines. The
    /// simulation can then be continued: the repeated step is not counted twice.
    void finishRun(OpenMM::Context& context) const;

protected:
    OpenMM::ForceImpl* createImpl() const override;

private:
    ConfigSource configSource_;
    std::string config_;
    std::string outputPrefix_;
    std::string restartOutputPrefix_;
    std::string restartInputPrefix_;
    PbcMode pbcMode_;
    double targetTemperatureK_;
    int randomSeed_;
    int restartFrequency_;
    std::vector<double> particleCharges_;
};

} // namespace ColvarsPlugin

#endif
