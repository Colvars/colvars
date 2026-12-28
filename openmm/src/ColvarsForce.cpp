#include "ColvarsForce.h"
#include "ColvarsForceImpl.h"

#include "openmm/OpenMMException.h"

#include <cmath>

using namespace OpenMM;
using namespace ColvarsPlugin;

namespace {

void validate_nonempty(const std::string& value, const std::string& name)
{
    if (value.empty()) {
        throw OpenMMException(name + " must not be empty");
    }
}

} // namespace

ColvarsForce::ColvarsForce(const std::string& configFile)
    : ColvarsForce(configFile, "colvars")
{
}

ColvarsForce::ColvarsForce(const std::string& configFile,
                           const std::string& outputPrefix)
    : configSource_(ConfigSource::File),
      config_(configFile),
      outputPrefix_(outputPrefix),
      restartOutputPrefix_(outputPrefix),
      restartInputPrefix_(),
      pbcMode_(PbcMode::Auto),
      targetTemperatureK_(300.0),
      randomSeed_(0),
      restartFrequency_(0)
{
    validate_nonempty(config_, "configFile");
    validate_nonempty(outputPrefix_, "outputPrefix");
}

ColvarsForce ColvarsForce::fromConfigString(const std::string& configString,
                                            const std::string& outputPrefix)
{
    ColvarsForce force("unused.colvars", outputPrefix);
    force.setConfigString(configString);
    return force;
}

ColvarsForce::ConfigSource ColvarsForce::getConfigSource() const
{
    return configSource_;
}

const std::string& ColvarsForce::getConfig() const
{
    return config_;
}

void ColvarsForce::setConfigFile(const std::string& configFile)
{
    validate_nonempty(configFile, "configFile");
    configSource_ = ConfigSource::File;
    config_ = configFile;
}

void ColvarsForce::setConfigString(const std::string& configString)
{
    validate_nonempty(configString, "configString");
    configSource_ = ConfigSource::String;
    config_ = configString;
}

const std::string& ColvarsForce::getOutputPrefix() const
{
    return outputPrefix_;
}

void ColvarsForce::setOutputPrefix(const std::string& outputPrefix)
{
    validate_nonempty(outputPrefix, "outputPrefix");
    outputPrefix_ = outputPrefix;
}

const std::string& ColvarsForce::getRestartOutputPrefix() const
{
    return restartOutputPrefix_;
}

void ColvarsForce::setRestartOutputPrefix(const std::string& restartOutputPrefix)
{
    validate_nonempty(restartOutputPrefix, "restartOutputPrefix");
    restartOutputPrefix_ = restartOutputPrefix;
}

const std::string& ColvarsForce::getRestartInputPrefix() const
{
    return restartInputPrefix_;
}

void ColvarsForce::setRestartInputPrefix(const std::string& restartInputPrefix)
{
    restartInputPrefix_ = restartInputPrefix;
}

int ColvarsForce::getRestartFrequency() const
{
    return restartFrequency_;
}

void ColvarsForce::setRestartFrequency(int restartFrequency)
{
    if (restartFrequency < 0) {
        throw OpenMMException("restartFrequency must be non-negative");
    }
    restartFrequency_ = restartFrequency;
}

double ColvarsForce::getTargetTemperature() const
{
    return targetTemperatureK_;
}

void ColvarsForce::setTargetTemperature(double temperatureK)
{
    if (!std::isfinite(temperatureK) || temperatureK < 0.0) {
        throw OpenMMException("temperatureK must be finite and non-negative");
    }
    targetTemperatureK_ = temperatureK;
}

int ColvarsForce::getRandomSeed() const
{
    return randomSeed_;
}

void ColvarsForce::setRandomSeed(int seed)
{
    if (seed < 0) {
        throw OpenMMException("random seed must be non-negative");
    }
    randomSeed_ = seed;
}

const std::string& ColvarsForce::getUnitSystem() const
{
    static const std::string unitSystem{"gromacs"};
    return unitSystem;
}

void ColvarsForce::setParticleCharges(const std::vector<double>& charges)
{
    for (double charge : charges) {
        if (!std::isfinite(charge)) {
            throw OpenMMException("particle charges must be finite");
        }
    }
    particleCharges_ = charges;
    singleParticleCharges_.clear();
}

const std::vector<double>& ColvarsForce::getParticleCharges() const
{
    return particleCharges_;
}

void ColvarsForce::setParticleCharge(int particleIndex, double charge)
{
    if (particleIndex < 0) {
        throw OpenMMException("particleIndex must be non-negative");
    }
    if (!std::isfinite(charge)) {
        throw OpenMMException("particle charges must be finite");
    }
    singleParticleCharges_[particleIndex] = charge;
}

bool ColvarsForce::hasParticleCharge(int particleIndex) const
{
    return singleParticleCharges_.count(particleIndex) > 0 ||
        (particleIndex >= 0 && particleIndex < static_cast<int>(particleCharges_.size()));
}

double ColvarsForce::getParticleCharge(int particleIndex) const
{
    if (!hasParticleCharge(particleIndex)) {
        throw OpenMMException("The charge of particle " + std::to_string(particleIndex) + " has not been set");
    }
    const auto found = singleParticleCharges_.find(particleIndex);
    return found != singleParticleCharges_.end() ? found->second : particleCharges_[particleIndex];
}

void ColvarsForce::validateParticleCharges(int numParticles) const
{
    if (!particleCharges_.empty() && particleCharges_.size() != static_cast<size_t>(numParticles)) {
        throw OpenMMException("setParticleCharges() was given " + std::to_string(particleCharges_.size()) +
                              " charges, but the System has " + std::to_string(numParticles) + " particles");
    }
    if (!singleParticleCharges_.empty() && singleParticleCharges_.rbegin()->first >= numParticles) {
        throw OpenMMException("setParticleCharge() was called for particle " +
                              std::to_string(singleParticleCharges_.rbegin()->first) + ", but the System has " +
                              std::to_string(numParticles) + " particles");
    }
}

bool ColvarsForce::usesPeriodicBoundaryConditions() const
{
    return pbcMode_ == PbcMode::Enabled;
}

void ColvarsForce::setUsesPeriodicBoundaryConditions(bool usesPbc)
{
    pbcMode_ = usesPbc ? PbcMode::Enabled : PbcMode::Disabled;
}

ColvarsForce::PbcMode ColvarsForce::getPbcMode() const
{
    return pbcMode_;
}

void ColvarsForce::setPbcMode(PbcMode mode)
{
    switch (mode) {
        case PbcMode::Auto:
        case PbcMode::Enabled:
        case PbcMode::Disabled:
            pbcMode_ = mode;
            return;
    }
    throw OpenMMException("Invalid ColvarsForce PBC mode");
}

void ColvarsForce::finishRun(Context& context) const
{
    dynamic_cast<ColvarsForceImpl&>(getImplInContext(context)).finishRun(getContextImpl(context));
}

ForceImpl* ColvarsForce::createImpl() const
{
    return new ColvarsForceImpl(*this);
}
