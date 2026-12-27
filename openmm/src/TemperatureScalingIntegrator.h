#ifndef OPENMM_COLVARS_TEMPERATURE_SCALING_INTEGRATOR_H
#define OPENMM_COLVARS_TEMPERATURE_SCALING_INTEGRATOR_H

#include "openmm/CustomIntegrator.h"

#include <map>
#include <string>

namespace ColvarsPlugin {

/// Langevin middle integrator with temperature scaling, for tempering ABF (tABF) simulations.
///
/// The potential energy U of the physical forces is divided by a scaling factor alpha: configurations
/// are sampled as at the temperature alpha*T. Forces from Colvars are not scaled. Physical forces must
/// all be in one force group, and ColvarsForce in another one.
///
/// The factor is the Context parameter "temperatureScaling", which Colvars can read or drive through
/// the temperatureScaling component. The integrator computes the energy derivative needed for this,
/// -U/alpha^2, in the Context parameter "temperatureScalingDerivative". ColvarsForce defines both.
class TemperatureScalingIntegrator : public OpenMM::CustomIntegrator {
public:
    TemperatureScalingIntegrator(double stepSize,
                                 double temperature,
                                 double frictionCoeff,
                                 double initialFactor = 1.0,
                                 int physicalForceGroup = 0,
                                 int colvarsForceGroup = 1);

    double getInitialFactor() const { return initialFactor_; }
    int getPhysicalForceGroup() const { return physicalForceGroup_; }
    int getColvarsForceGroup() const { return colvarsForceGroup_; }

    void step(int steps) override;

    /// Set a Context parameter at the end of the current step. A CustomIntegrator works on copies of the
    /// parameters, and would overwrite values set during a step.
    void setParameterAfterStep(const std::string& name, double value);

    /// Compute the energy derivative at the current positions, outside of a step
    void updateDerivative(OpenMM::ContextImpl& context) const;

    static const std::string& factorName();
    static const std::string& derivativeName();

protected:
    void initialize(OpenMM::ContextImpl& context) override;

private:
    double initialFactor_;
    int physicalForceGroup_;
    int colvarsForceGroup_;
    std::map<std::string, double> newParameters_;
};

} // namespace ColvarsPlugin

#endif
