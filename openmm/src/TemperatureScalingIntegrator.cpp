#include "TemperatureScalingIntegrator.h"

#include "openmm/OpenMMException.h"
#include "openmm/internal/ContextImpl.h"

#include <cmath>

using namespace OpenMM;
using namespace ColvarsPlugin;

namespace {

void validateForceGroup(int group, const std::string& name)
{
    if (group < 0 || group > 31) {
        throw OpenMMException(name + " must be between 0 and 31");
    }
}

void validateFiniteNonnegative(double value, const std::string& label)
{
    if (!std::isfinite(value) || value < 0.0) {
        throw OpenMMException(label + " must be finite and non-negative");
    }
}

} // namespace

const std::string& TemperatureScalingIntegrator::factorName()
{
    static const std::string name("temperatureScaling");
    return name;
}

const std::string& TemperatureScalingIntegrator::derivativeName()
{
    static const std::string name("temperatureScalingDerivative");
    return name;
}

TemperatureScalingIntegrator::TemperatureScalingIntegrator(double stepSize,
                                                           double temperature,
                                                           double frictionCoeff,
                                                           double initialFactor,
                                                           int physicalForceGroup,
                                                           int colvarsForceGroup)
    : CustomIntegrator(stepSize),
      initialFactor_(initialFactor),
      physicalForceGroup_(physicalForceGroup),
      colvarsForceGroup_(colvarsForceGroup)
{
    validateFiniteNonnegative(stepSize, "stepSize");
    validateFiniteNonnegative(temperature, "temperature");
    validateFiniteNonnegative(frictionCoeff, "frictionCoeff");
    if (!std::isfinite(initialFactor) || initialFactor <= 0.0) {
        throw OpenMMException("initialFactor must be finite and positive");
    }
    validateForceGroup(physicalForceGroup_, "physicalForceGroup");
    validateForceGroup(colvarsForceGroup_, "colvarsForceGroup");
    if (physicalForceGroup_ == colvarsForceGroup_) {
        throw OpenMMException("physicalForceGroup and colvarsForceGroup must be different");
    }

    addGlobalVariable("kT", 0.00831446261815324 * temperature);
    addGlobalVariable("friction", frictionCoeff);
    addGlobalVariable("a", 0.0);
    addGlobalVariable("b", 0.0);
    addGlobalVariable("U", 0.0);
    addPerDofVariable("x1", 0.0);

    const std::string physicalForce = "f" + std::to_string(physicalForceGroup_);
    const std::string physicalEnergy = "energy" + std::to_string(physicalForceGroup_);
    const std::string colvarsForce = "f" + std::to_string(colvarsForceGroup_);

    addUpdateContextState();
    // The step size may change between steps
    addComputeGlobal("a", "exp(-friction*dt)");
    addComputeGlobal("b", "sqrt(1-a*a)");
    // All forces are computed once, at the initial positions of the step. The order matters: setting a Context
    // parameter invalidates the forces, and takes effect before the next evaluation, i.e. that of Colvars.
    // The energy goes through a variable, for OpenMM to compute it together with the forces: otherwise,
    // OpenMM would evaluate the forces twice (Reference and CPU), or return a zero energy (CUDA).
    addComputePerDof("v", "v + dt*" + physicalForce + "/(m*" + factorName() + ")");
    addComputeGlobal("U", physicalEnergy);
    addComputeGlobal(derivativeName(), "-U/" + factorName() + "^2");
    addComputePerDof("v", "v + dt*" + colvarsForce + "/m");
    addConstrainVelocities();
    addComputePerDof("x", "x + 0.5*dt*v");
    addComputePerDof("v", "a*v + b*sqrt(kT/m)*gaussian");
    addComputePerDof("x", "x + 0.5*dt*v");
    addComputePerDof("x1", "x");
    addConstrainPositions();
    addComputePerDof("v", "v + (x-x1)/dt");
}

void TemperatureScalingIntegrator::step(int steps)
{
    newParameters_.clear();
    for (int i = 0; i < steps; ++i) {
        CustomIntegrator::step(1);
        for (const auto& parameter : newParameters_) {
            context->setParameter(parameter.first, parameter.second);
        }
        newParameters_.clear();
    }
}

void TemperatureScalingIntegrator::setParameterAfterStep(const std::string& name, double value)
{
    newParameters_[name] = value;
}

void TemperatureScalingIntegrator::updateDerivative(ContextImpl& context) const
{
    const double energy = context.calcForcesAndEnergy(false, true, 1 << physicalForceGroup_);
    const double factor = context.getParameter(factorName());
    context.setParameter(derivativeName(), -energy / (factor * factor));
}

void TemperatureScalingIntegrator::initialize(ContextImpl& context)
{
    if (context.getParameters().count(factorName()) == 0) {
        throw OpenMMException("TemperatureScalingIntegrator requires a ColvarsForce in the System");
    }
    CustomIntegrator::initialize(context);
}
