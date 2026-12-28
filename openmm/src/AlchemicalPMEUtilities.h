#ifndef OPENMM_ALCHEMICAL_PME_UTILITIES_H
#define OPENMM_ALCHEMICAL_PME_UTILITIES_H

#include "AlchemicalPMEForce.h"
#include "openmm/OpenMMException.h"
#include "openmm/Vec3.h"

#include <algorithm>
#include <cmath>
#include <set>
#include <utility>
#include <vector>

namespace ColvarsPlugin {
namespace AlchemicalPME {

// ONE_4PI_EPS0 of OpenMM
constexpr double CoulombConstant = 138.93545764438198;
constexpr double Pi = 3.14159265358979323846;
constexpr double SqrtPi = 1.7724538509055160273;

struct ParticleState {
    double charge;
    double dCharge;
    double sigma;
    double dSigma;
    double epsilon;
    double dEpsilon;
};

struct ParticleDeviceParameter {
    double charge0;
    double chargeDelta;
    double sigma0;
    double sigmaDelta;
    double epsilon0;
    double epsilonDelta;
};

struct ExceptionState {
    int particle1;
    int particle2;
    double chargeProd;
    double dChargeProd;
    double sigma;
    double dSigma;
    double epsilon;
    double dEpsilon;
};

struct ExceptionDeviceParameter {
    int particle1;
    int particle2;
    double chargeProd0;
    double chargeProdDelta;
    double sigma0;
    double sigmaDelta;
    double epsilon0;
    double epsilonDelta;
};

inline double interpolate(double value0, double value1, double lambda)
{
    return value0 + lambda*(value1 - value0);
}

inline double derivative(double value0, double value1)
{
    return value1 - value0;
}

inline double clamp01(double value)
{
    return std::max(0.0, std::min(1.0, value));
}

// Interpolated parameters are constant outside of [0, 1].  At both end points, the derivative is that
// of the inner side.
inline bool lambdaInRange(double lambda)
{
    return lambda >= 0.0 && lambda <= 1.0;
}

// Expects lambda within [0, 1].  Where the schedule starts or ends inside of this range, the derivative is
// that of the right-hand side, as in the lambda schedules of openmm_fep.
inline void interpolateElectrostaticEndpoint(double value0,
                                             double value1,
                                             double lambda,
                                             double electrostaticLambdaStart,
                                             double& value,
                                             double& dValue)
{
    if (electrostaticLambdaStart > 0.0) {
        const double valueTol = 1.0e-12;
        const double range = 1.0 - electrostaticLambdaStart;
        if (std::abs(value0) <= valueTol && std::abs(value1) > valueTol) {
            const bool active = lambda >= electrostaticLambdaStart;
            value = active ? value1*(lambda - electrostaticLambdaStart)/range : 0.0;
            dValue = active ? value1/range : 0.0;
            return;
        }
        if (std::abs(value1) <= valueTol && std::abs(value0) > valueTol) {
            const bool active = lambda < range;
            value = active ? value0*(1.0 - lambda/range) : 0.0;
            dValue = active ? -value0/range : 0.0;
            return;
        }
    }

    value = interpolate(value0, value1, lambda);
    dValue = derivative(value0, value1);
}

inline void validatePMEParameters(const AlchemicalPMEForce& force)
{
    double alpha = 0.0;
    int nx = 0, ny = 0, nz = 0;
    force.getPMEParameters(alpha, nx, ny, nz);
    if (alpha == 0.0 || nx <= 0 || ny <= 0 || nz <= 0) {
        throw OpenMM::OpenMMException("AlchemicalPMEForce PME mode requires explicit non-zero PME parameters");
    }
    // ReferencePME writes out of bounds otherwise
    if (std::min(nx, std::min(ny, nz)) <= force.getPMEInterpolationOrder()) {
        throw OpenMM::OpenMMException(
            "AlchemicalPMEForce requires PME grid dimensions larger than the interpolation order");
    }
}

inline void validateBoxSize(const AlchemicalPMEForce& force, const OpenMM::Vec3 boxVectors[3])
{
    const double cutoff = force.getCutoffDistance();
    if (cutoff > 0.5*boxVectors[0][0] || cutoff > 0.5*boxVectors[1][1] || cutoff > 0.5*boxVectors[2][2]) {
        throw OpenMM::OpenMMException(
            "AlchemicalPMEForce: the cutoff distance cannot be greater than half the periodic box size");
    }
}

inline double dot(const OpenMM::Vec3& a, const OpenMM::Vec3& b)
{
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}

inline OpenMM::Vec3 cross(const OpenMM::Vec3& a, const OpenMM::Vec3& b)
{
    return OpenMM::Vec3(a[1]*b[2] - a[2]*b[1],
                a[2]*b[0] - a[0]*b[2],
                a[0]*b[1] - a[1]*b[0]);
}

inline std::pair<int, int> orderedPair(int particle1, int particle2)
{
    return particle1 < particle2 ? std::make_pair(particle1, particle2) : std::make_pair(particle2, particle1);
}

inline void buildParticleStates(const AlchemicalPMEForce& force,
                                double lambda,
                                std::vector<ParticleState>& particleState)
{
    particleState.resize(force.getNumParticles());
    const double electrostaticLambdaStart = force.getElectrostaticLambdaStart();
    for (int i = 0; i < force.getNumParticles(); ++i) {
        double charge0, charge1, sigma0, sigma1, epsilon0, epsilon1;
        force.getParticleParameters(i, charge0, charge1, sigma0, sigma1, epsilon0, epsilon1);
        double charge, dCharge;
        interpolateElectrostaticEndpoint(charge0, charge1, lambda, electrostaticLambdaStart,
                                         charge, dCharge);
        particleState[i] = {
            charge, dCharge,
            interpolate(sigma0, sigma1, lambda), derivative(sigma0, sigma1),
            interpolate(epsilon0, epsilon1, lambda), derivative(epsilon0, epsilon1)
        };
    }
}

inline void buildExceptionStates(const AlchemicalPMEForce& force,
                                 double lambda,
                                 std::vector<ExceptionState>& exceptionState)
{
    exceptionState.resize(force.getNumExceptions());
    const double electrostaticLambdaStart = force.getElectrostaticLambdaStart();
    for (int i = 0; i < force.getNumExceptions(); ++i) {
        int particle1, particle2;
        double chargeProd0, chargeProd1, sigma0, sigma1, epsilon0, epsilon1;
        force.getExceptionParameters(i, particle1, particle2, chargeProd0, chargeProd1,
                                     sigma0, sigma1, epsilon0, epsilon1);
        double chargeProd, dChargeProd;
        interpolateElectrostaticEndpoint(chargeProd0, chargeProd1, lambda, electrostaticLambdaStart,
                                         chargeProd, dChargeProd);
        exceptionState[i] = {
            particle1, particle2,
            chargeProd, dChargeProd,
            interpolate(sigma0, sigma1, lambda), derivative(sigma0, sigma1),
            interpolate(epsilon0, epsilon1, lambda), derivative(epsilon0, epsilon1)
        };
    }
}

inline bool buildExceptionPairs(const AlchemicalPMEForce& force,
                                std::set<std::pair<int, int>>& exceptionPairs)
{
    exceptionPairs.clear();
    for (int i = 0; i < force.getNumExceptions(); ++i) {
        int particle1, particle2;
        double chargeProd0, chargeProd1, sigma0, sigma1, epsilon0, epsilon1;
        force.getExceptionParameters(i, particle1, particle2, chargeProd0, chargeProd1,
                                     sigma0, sigma1, epsilon0, epsilon1);
        if (!exceptionPairs.insert(orderedPair(particle1, particle2)).second) {
            return false;
        }
    }
    return true;
}

inline void buildParticleDeviceParameters(const AlchemicalPMEForce& force,
                                          std::vector<ParticleDeviceParameter>& parameters)
{
    parameters.resize(force.getNumParticles());
    for (int i = 0; i < force.getNumParticles(); ++i) {
        double charge0, charge1, sigma0, sigma1, epsilon0, epsilon1;
        force.getParticleParameters(i, charge0, charge1, sigma0, sigma1, epsilon0, epsilon1);
        parameters[i] = {
            charge0, charge1 - charge0,
            sigma0, sigma1 - sigma0,
            epsilon0, epsilon1 - epsilon0
        };
    }
}

inline void buildExceptionDeviceParameters(const AlchemicalPMEForce& force,
                                           std::vector<ExceptionDeviceParameter>& parameters)
{
    parameters.resize(force.getNumExceptions());
    for (int i = 0; i < force.getNumExceptions(); ++i) {
        int particle1, particle2;
        double chargeProd0, chargeProd1, sigma0, sigma1, epsilon0, epsilon1;
        force.getExceptionParameters(i, particle1, particle2, chargeProd0, chargeProd1,
                                     sigma0, sigma1, epsilon0, epsilon1);
        parameters[i] = {
            particle1, particle2,
            chargeProd0, chargeProd1 - chargeProd0,
            sigma0, sigma1 - sigma0,
            epsilon0, epsilon1 - epsilon0
        };
    }
}

} // namespace AlchemicalPME
} // namespace ColvarsPlugin

#endif
