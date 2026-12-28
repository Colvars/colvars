%module openmm_colvars

%pythonbegin %{
import os as _openmm_colvars_os
import sys as _openmm_colvars_sys

if _openmm_colvars_sys.platform == "win32" and hasattr(_openmm_colvars_os, "add_dll_directory"):
    for _openmm_colvars_dll_relpath in (
            ("Library", "lib"),
            ("Library", "bin"),
            ("Library", "lib", "plugins")):
        _openmm_colvars_dll_dir = _openmm_colvars_os.path.join(
            _openmm_colvars_sys.prefix, *_openmm_colvars_dll_relpath)
        if _openmm_colvars_os.path.isdir(_openmm_colvars_dll_dir):
            _openmm_colvars_os.add_dll_directory(_openmm_colvars_dll_dir)

try:
    import openmm as _openmm_colvars_openmm
except Exception:
    _openmm_colvars_openmm = None


def _openmm_colvars_charge(value):
    """Charge in elementary charges, from a number or a quantity with units"""
    unit = _openmm_colvars_openmm.unit
    return value.value_in_unit(unit.elementary_charge) if unit.is_quantity(value) else value
%}

%pythonprepend ColvarsPlugin::ColvarsForce::setParticleCharge(int, double) %{
    charge = _openmm_colvars_charge(charge)
%}
%pythonprepend ColvarsPlugin::ColvarsForce::setParticleCharges(const std::vector<double>&) %{
    charges = [_openmm_colvars_charge(charge) for charge in _openmm_colvars_charge(charges)]
%}

%include "std_string.i"
%include "std_vector.i"
%include "typemaps.i"

%exception {
    try {
        $action
    } catch (const std::exception& exception) {
        OpenMMColvars_SetPythonException(exception.what());
        SWIG_fail;
    } catch (...) {
        PyErr_SetString(PyExc_RuntimeError, "Unknown C++ exception in openmm_colvars");
        SWIG_fail;
    }
}

%apply int &OUTPUT { int& particle1, int& particle2 };
%apply double &OUTPUT {
    double& charge0, double& charge1,
    double& sigma0, double& sigma1,
    double& epsilon0, double& epsilon1,
    double& chargeProd0, double& chargeProd1
};

%{
#define SWIG_FILE_WITH_INIT
#include <exception>
#include "AlchemicalPMEForce.h"
#include "ColvarsForce.h"
#include "TemperatureScalingIntegrator.h"

static void OpenMMColvars_SetPythonException(const char* message) {
    PyObject* module = PyImport_ImportModule("openmm");
    PyObject* exceptionType = module == nullptr ? nullptr :
        PyObject_GetAttrString(module, "OpenMMException");
    if (exceptionType != nullptr && PyExceptionClass_Check(exceptionType)) {
        PyErr_SetString(exceptionType, message);
    } else {
        PyErr_Clear();
        PyErr_SetString(PyExc_RuntimeError, message);
    }
    Py_XDECREF(exceptionType);
    Py_XDECREF(module);
}
%}

%import(module="openmm.openmm") "openmm_colvars_openmm_import.i"

namespace std {
    %template(vector_double) vector<double>;
}

namespace ColvarsPlugin {

class AlchemicalPMEForce : public OpenMM::Force {
public:
    enum NonbondedMethod {
        NoCutoff = 0,
        CutoffPeriodic = 1,
        PME = 2
    };

    AlchemicalPMEForce();
    int addParticle(double charge0, double charge1,
                    double sigma0, double sigma1,
                    double epsilon0, double epsilon1);
    int getNumParticles() const;
    void getParticleParameters(int index,
                               double& charge0, double& charge1,
                               double& sigma0, double& sigma1,
                               double& epsilon0, double& epsilon1) const;
    void setParticleParameters(int index,
                               double charge0, double charge1,
                               double sigma0, double sigma1,
                               double epsilon0, double epsilon1);
    int addException(int particle1, int particle2,
                     double chargeProd0, double chargeProd1,
                     double sigma0, double sigma1,
                     double epsilon0, double epsilon1);
    int getNumExceptions() const;
    void getExceptionParameters(int index,
                                int& particle1, int& particle2,
                                double& chargeProd0, double& chargeProd1,
                                double& sigma0, double& sigma1,
                                double& epsilon0, double& epsilon1) const;
    void setExceptionParameters(int index,
                                int particle1, int particle2,
                                double chargeProd0, double chargeProd1,
                                double sigma0, double sigma1,
                                double epsilon0, double epsilon1);

    const std::string& getLambdaParameterName() const;
    void setLambdaParameterName(const std::string& name);
    double getElectrostaticLambdaStart() const;
    void setElectrostaticLambdaStart(double lambdaStart);

    NonbondedMethod getNonbondedMethod() const;
    void setNonbondedMethod(NonbondedMethod method);
    double getCutoffDistance() const;
    void setCutoffDistance(double distance);
    double getReactionFieldDielectric() const;
    void setReactionFieldDielectric(double dielectric);
    void setPMEParameters(double alpha, int nx, int ny, int nz);
    int getPMEInterpolationOrder() const;
    void setPMEInterpolationOrder(int order);
    bool usesPeriodicBoundaryConditions() const;
    bool getExceptionsUsePeriodicBoundaryConditions() const;
    void setExceptionsUsePeriodicBoundaryConditions(bool periodic);
};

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

    void setParticleCharges(const std::vector<double>& charges);
    const std::vector<double>& getParticleCharges() const;
    void setParticleCharge(int particleIndex, double charge);
    bool hasParticleCharge(int particleIndex) const;
    double getParticleCharge(int particleIndex) const;

    bool usesPeriodicBoundaryConditions() const;
    void setUsesPeriodicBoundaryConditions(bool usesPbc);
    PbcMode getPbcMode() const;
    void setPbcMode(PbcMode mode);

    void finishRun(OpenMM::Context& context) const;
};

class TemperatureScalingIntegrator : public OpenMM::CustomIntegrator {
public:
    TemperatureScalingIntegrator(double stepSize,
                                 double temperature,
                                 double frictionCoeff,
                                 double initialFactor = 1.0,
                                 int physicalForceGroup = 0,
                                 int colvarsForceGroup = 1);

    double getInitialFactor() const;
    int getPhysicalForceGroup() const;
    int getColvarsForceGroup() const;
};

} // namespace ColvarsPlugin
