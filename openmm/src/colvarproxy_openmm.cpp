#include "colvarproxy_openmm.h"

#include "openmm/CompoundIntegrator.h"
#include "openmm/Context.h"
#include "openmm/CustomIntegrator.h"
#include "openmm/Force.h"
#include "openmm/AndersenThermostat.h"
#include "openmm/CMMotionRemover.h"
#include "openmm/Integrator.h"
#include "openmm/MonteCarloAnisotropicBarostat.h"
#include "openmm/MonteCarloBarostat.h"
#include "openmm/MonteCarloFlexibleBarostat.h"
#include "openmm/MonteCarloMembraneBarostat.h"
#include "openmm/NonbondedForce.h"
#include "openmm/OpenMMException.h"
#include "openmm/System.h"
#include "openmm/VariableLangevinIntegrator.h"
#include "openmm/VariableVerletIntegrator.h"
#include "openmm/internal/ContextImpl.h"
#include "ReferenceVirtualSites.h"
#ifdef OPENMM_COLVARS_HAVE_CPU_FORCE_BUFFERS
#include "CpuPlatform.h"
#endif

#include "colvaratoms.h"
#include "colvarbias.h"
#include "colvarmodule.h"
#include "colvarproxy_openmm_version.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <sstream>

using namespace OpenMM;
using namespace ColvarsPlugin;

namespace {

bool starts_with_record(const std::string& line)
{
    return line.rfind("ATOM  ", 0) == 0 || line.rfind("HETATM", 0) == 0;
}

double parse_pdb_double(const std::string& line, size_t offset, size_t count)
{
    if (line.size() < offset + count) {
        throw OpenMMException("PDB record is shorter than expected");
    }
    return std::stod(line.substr(offset, count));
}

char normalized_pdb_field(const std::string& field)
{
    if (field.empty()) {
        return '\0';
    }
    return static_cast<char>(std::toupper(static_cast<unsigned char>(field[0])));
}

double pdb_field_value(const std::string& line, char field)
{
    switch (field) {
        case 'O':
            return parse_pdb_double(line, 54, 6);
        case 'B':
            return parse_pdb_double(line, 60, 6);
        case 'X':
            return parse_pdb_double(line, 30, 8);
        case 'Y':
            return parse_pdb_double(line, 38, 8);
        case 'Z':
            return parse_pdb_double(line, 46, 8);
        default:
            throw OpenMMException("Unsupported PDB selector field");
    }
}

bool pdb_field_matches(const std::string& line, char field, double requestedValue)
{
    if (field == '\0') {
        return true;
    }
    const double value = pdb_field_value(line, field);
    if (requestedValue != 0.0) {
        return value == requestedValue;
    }
    return value != 0.0;
}

cvm::atom_pos pdb_position_angstrom(const std::string& line)
{
    return cvm::atom_pos(parse_pdb_double(line, 30, 8),
                         parse_pdb_double(line, 38, 8),
                         parse_pdb_double(line, 46, 8));
}

bool is_orthorhombic(const Vec3& a, const Vec3& b, const Vec3& c)
{
    constexpr double kTolerance = 1.0e-12;
    return std::abs(a[1]) < kTolerance && std::abs(a[2]) < kTolerance &&
           std::abs(b[0]) < kTolerance && std::abs(b[2]) < kTolerance &&
           std::abs(c[0]) < kTolerance && std::abs(c[1]) < kTolerance;
}

bool same_vec3(const Vec3& lhs, const Vec3& rhs)
{
    constexpr double kTolerance = 1.0e-12;
    return std::abs(lhs[0] - rhs[0]) < kTolerance &&
           std::abs(lhs[1] - rhs[1]) < kTolerance &&
           std::abs(lhs[2] - rhs[2]) < kTolerance;
}

bool same_position(const Vec3& lhs, const Vec3& rhs)
{
    // CUDA mixed precision can return the same stored position with sub-micro-nanometer
    // differences when it is downloaded again for a reporter force evaluation.
    constexpr double kToleranceNm = 1.0e-6;
    return std::abs(lhs[0] - rhs[0]) < kToleranceNm &&
           std::abs(lhs[1] - rhs[1]) < kToleranceNm &&
           std::abs(lhs[2] - rhs[2]) < kToleranceNm;
}

bool same_scalar(double lhs, double rhs)
{
    if (lhs == rhs) {
        return true;
    }
    if (!std::isfinite(lhs) || !std::isfinite(rhs)) {
        return false;
    }
    constexpr double kTolerance = 1.0e-12;
    const double scale = std::max({1.0, std::abs(lhs), std::abs(rhs)});
    return std::abs(lhs - rhs) < kTolerance * scale;
}

std::string format_colvars_error(const std::string& message)
{
    if (message.empty()) {
        return "Error in Colvars-OpenMM interface";
    }
    return "Colvars-OpenMM: " + message;
}

bool is_repeated_extended_coordinate_message(const std::string& line)
{
    return line.find("Reinitializing extended coordinate to last value") != std::string::npos ||
           line.find("Reinitializing extended coordinate to colvar value") != std::string::npos;
}

std::uint64_t splitmix64(std::uint64_t& state)
{
    state += 0x9e3779b97f4a7c15ULL;
    std::uint64_t value = state;
    value = (value ^ (value >> 30)) * 0xbf58476d1ce4e5b9ULL;
    value = (value ^ (value >> 27)) * 0x94d049bb133111ebULL;
    return value ^ (value >> 31);
}

std::uint64_t make_random_seed(int seed)
{
    if (seed != 0) {
        return static_cast<std::uint64_t>(seed);
    }
    const auto now = std::chrono::high_resolution_clock::now().time_since_epoch().count();
    std::uint64_t state = static_cast<std::uint64_t>(now);
    return splitmix64(state);
}

cvm::real uniform_open_0_1(std::uint64_t& state)
{
    const std::uint64_t value = splitmix64(state);
    const double uniform = static_cast<double>(value >> 11) * (1.0 / 9007199254740992.0);
    return static_cast<cvm::real>(std::max(uniform, std::numeric_limits<double>::min()));
}

std::string strip_colvars_comments(const std::string& input)
{
    std::string output;
    output.reserve(input.size());
    bool inComment = false;
    for (char ch : input) {
        if (inComment) {
            if (ch == '\n' || ch == '\r') {
                inComment = false;
                output.push_back(' ');
            }
            continue;
        }
        if (ch == '#') {
            inComment = true;
            continue;
        }
        output.push_back(ch);
    }
    return output;
}

std::vector<std::string> tokenize_colvars_config(const std::string& input)
{
    std::vector<std::string> tokens;
    std::string token;
    for (unsigned char ch : input) {
        if (ch == '{' || ch == '}') {
            if (!token.empty()) {
                tokens.push_back(token);
                token.clear();
            }
            tokens.emplace_back(1, static_cast<char>(ch));
            continue;
        }
        if (std::isspace(ch)) {
            if (!token.empty()) {
                tokens.push_back(token);
                token.clear();
            }
            continue;
        }
        token.push_back(static_cast<char>(std::tolower(ch)));
    }
    if (!token.empty()) {
        tokens.push_back(token);
    }
    return tokens;
}

std::vector<std::vector<std::string>> top_level_blocks(const std::vector<std::string>& tokens,
                                                       const std::string& keyword)
{
    std::vector<std::vector<std::string>> blocks;
    for (size_t index = 0; index + 1 < tokens.size(); ++index) {
        if (tokens[index] != keyword || tokens[index + 1] != "{") {
            continue;
        }
        int depth = 1;
        const size_t begin = index + 2;
        size_t end = begin;
        for (; end < tokens.size(); ++end) {
            if (tokens[end] == "{") {
                ++depth;
            } else if (tokens[end] == "}") {
                --depth;
                if (depth == 0) {
                    blocks.emplace_back(tokens.begin() + static_cast<std::ptrdiff_t>(begin),
                                        tokens.begin() + static_cast<std::ptrdiff_t>(end));
                    index = end;
                    break;
                }
            }
        }
    }
    return blocks;
}

bool token_value_is_on(const std::vector<std::string>& tokens, const std::string& key)
{
    for (size_t index = 0; index + 1 < tokens.size(); ++index) {
        if (tokens[index] == key) {
            return tokens[index + 1] == "on" || tokens[index + 1] == "yes" ||
                   tokens[index + 1] == "true" || tokens[index + 1] == "1";
        }
    }
    return false;
}

std::string token_value_after(const std::vector<std::string>& tokens, const std::string& key)
{
    for (size_t index = 0; index + 1 < tokens.size(); ++index) {
        if (tokens[index] == key && tokens[index + 1] != "{") {
            return tokens[index + 1];
        }
    }
    return {};
}

bool contains_token(const std::vector<std::string>& tokens, const std::string& value)
{
    return std::find(tokens.begin(), tokens.end(), value) != tokens.end();
}

std::vector<std::string> abf_colvars(const std::vector<std::string>& tokens)
{
    static const std::set<std::string> abfKeys = {
        "name", "stepzerodata", "timestepfactor", "outputenergy", "outputfreq",
        "applybias", "hidejacobian", "fullsamples", "minsamples", "inputprefix",
        "historyfreq", "shared", "sharedfreq", "updatebias", "maxforce",
        "czarestimator", "integrate", "uiestimator"
    };

    for (size_t index = 0; index + 1 < tokens.size(); ++index) {
        if (tokens[index] != "colvars") {
            continue;
        }
        std::vector<std::string> names;
        size_t cursor = index + 1;
        if (tokens[cursor] == "{") {
            ++cursor;
            while (cursor < tokens.size() && tokens[cursor] != "}") {
                if (tokens[cursor] != "{") {
                    names.push_back(tokens[cursor]);
                }
                ++cursor;
            }
            return names;
        }
        while (cursor < tokens.size() && tokens[cursor] != "}" &&
               abfKeys.find(tokens[cursor]) == abfKeys.end()) {
            if (tokens[cursor] != "{") {
                names.push_back(tokens[cursor]);
            }
            ++cursor;
        }
        return names;
    }
    return {};
}

bool config_has_geometrical_eabf(const std::string& configText)
{
    const auto tokens = tokenize_colvars_config(strip_colvars_comments(configText));
    std::set<std::string> geometricalExtendedColvars;
    int unnamedColvarIndex = 0;

    for (const auto& block : top_level_blocks(tokens, "colvar")) {
        std::string name = token_value_after(block, "name");
        if (name.empty()) {
            name = "colvar" + std::to_string(unnamedColvarIndex);
        }
        ++unnamedColvarIndex;

        const bool extended = token_value_is_on(block, "extendedlagrangian");
        const bool external = contains_token(block, "alchlambda") || contains_token(block, "tabfalpha");
        if (extended && !external) {
            geometricalExtendedColvars.insert(name);
        }
    }

    if (geometricalExtendedColvars.empty()) {
        return false;
    }

    for (const auto& block : top_level_blocks(tokens, "abf")) {
        for (const std::string& name : abf_colvars(block)) {
            if (geometricalExtendedColvars.find(name) != geometricalExtendedColvars.end()) {
                return true;
            }
        }
    }
    return false;
}

std::string owner_config_text(const ColvarsForce& owner)
{
    if (owner.getConfigSource() == ColvarsForce::ConfigSource::String) {
        return owner.getConfig();
    }
    std::ifstream configFile(owner.getConfig());
    if (!configFile) {
        return {};
    }
    std::ostringstream buffer;
    buffer << configFile.rdbuf();
    return buffer.str();
}

bool config_tabf_alpha_boundaries(const std::string& configText,
                                  cvm::real& lower,
                                  cvm::real& upper)
{
    const auto tokens = tokenize_colvars_config(strip_colvars_comments(configText));
    for (const auto& block : top_level_blocks(tokens, "colvar")) {
        if (!contains_token(block, "tabfalpha")) {
            continue;
        }
        const std::string lowerText = token_value_after(block, "lowerboundary");
        const std::string upperText = token_value_after(block, "upperboundary");
        if (lowerText.empty() || upperText.empty()) {
            return false;
        }
        try {
            const double parsedLower = std::stod(lowerText);
            const double parsedUpper = std::stod(upperText);
            if (!std::isfinite(parsedLower) || !std::isfinite(parsedUpper) ||
                parsedLower >= parsedUpper) {
                return false;
            }
            lower = static_cast<cvm::real>(parsedLower);
            upper = static_cast<cvm::real>(parsedUpper);
            return true;
        } catch (const std::exception&) {
            return false;
        }
    }
    return false;
}

bool is_monte_carlo_barostat(const Force& force)
{
    return dynamic_cast<const MonteCarloBarostat*>(&force) != nullptr ||
           dynamic_cast<const MonteCarloAnisotropicBarostat*>(&force) != nullptr ||
           dynamic_cast<const MonteCarloFlexibleBarostat*>(&force) != nullptr ||
           dynamic_cast<const MonteCarloMembraneBarostat*>(&force) != nullptr;
}

/// Built-in integrators always call updateContextState(), custom ones may not
bool calls_update_context_state(const Integrator& integrator)
{
    if (const auto* compound = dynamic_cast<const CompoundIntegrator*>(&integrator)) {
        for (int i = 0; i < compound->getNumIntegrators(); ++i) {
            if (!calls_update_context_state(compound->getIntegrator(i))) {
                return false;
            }
        }
        return true;
    }
    const auto* custom = dynamic_cast<const CustomIntegrator*>(&integrator);
    if (custom == nullptr) {
        return true;
    }
    for (int i = 0; i < custom->getNumComputations(); ++i) {
        CustomIntegrator::ComputationType type;
        std::string variable, expression;
        custom->getComputationStep(i, type, variable, expression);
        if (type == CustomIntegrator::UpdateContextState) {
            return true;
        }
    }
    return false;
}

/// Sets the trial flag for the duration of one evaluation, including when it throws
class ScopedTrialEvaluation {
public:
    ScopedTrialEvaluation(colvarmodule* cvmodule, bool trial) : cvmodule_(cvmodule)
    {
        cvmodule_->set_trial_evaluation(trial);
    }
    ~ScopedTrialEvaluation() { cvmodule_->set_trial_evaluation(false); }
    ScopedTrialEvaluation(const ScopedTrialEvaluation&) = delete;
    ScopedTrialEvaluation& operator=(const ScopedTrialEvaluation&) = delete;

private:
    colvarmodule* cvmodule_;
};

} // namespace

colvarproxy_openmm::colvarproxy_openmm(const ColvarsForce& owner, const System& system)
    : owner_(owner),
      system_(system),
      currentContext_(nullptr),
      biasEnergy_(0.0),
      isInitialized_(false),
      autoPbcResolved_(false),
      cachedAutoPbc_(false),
      reportedRepeatedExtendedCoordinate_(false),
      totalForcesSameStep_(true),
      stepMappingInitialized_(false),
      openmmInitialStep_(0),
      colvarsInitialStep_(0),
      lastLambdaWritebackStep_(-1),
      lastTabfAlphaWritebackStep_(-1),
      lastIntegrationTimestepFs_(-1.0),
      gaussianRngState_(make_random_seed(owner_.getRandomSeed())),
      gaussianRngHasSpare_(false),
      gaussianRngSpare_(0.0),
      currentLambdaDerivativeValid_(false),
      currentLambdaDerivative_(0.0),
      tabfAlphaBoundariesValid_(false),
      tabfAlphaLowerBoundary_(0.0),
      tabfAlphaUpperBoundary_(0.0),
      cacheValid_(false),
      cachedOpenmmStep_(-1),
      cachedUsesPbc_(false),
      cachedLambdaValue_(0.0),
      cachedTabfAlphaValue_(1.0),
      cachedBiasEnergy_(0.0)
{
    tabfAlphaBoundariesValid_ = config_tabf_alpha_boundaries(
        owner_config_text(owner_), tabfAlphaLowerBoundary_, tabfAlphaUpperBoundary_);

    version_int = get_version_from_string(COLVARPROXY_VERSION);
    engine_name_ = "OpenMM";

    cvmodule = new colvarmodule(this);
    cvmodule->log("Using OpenMM interface, version " +
                  cvm::to_str(COLVARPROXY_VERSION) + ".\n");
    totalForcesSameStep_ = inferTotalForcesSameStep();

    set_output_prefix(owner_.getOutputPrefix());
    set_restart_output_prefix(owner_.getRestartOutputPrefix());
    if (!owner_.getRestartInputPrefix().empty()) {
        set_input_prefix(owner_.getRestartInputPrefix());
    }
    set_default_restart_frequency(owner_.getRestartFrequency());

    if (owner_.getConfigSource() == ColvarsForce::ConfigSource::File) {
        add_config("configfile", owner_.getConfig());
    } else {
        add_config("config", owner_.getConfig());
    }

    initializeColvars();
    if (total_forces_enabled()) {
        for (int i = 0; i < system_.getNumParticles(); ++i) {
            if (system_.isVirtualSite(i)) {
                virtualSites_ = std::make_unique<ReferenceVirtualSites>(system_);
                break;
            }
        }
    }
}

colvarproxy_openmm::~colvarproxy_openmm()
{
    close_output_streams();
}

void colvarproxy_openmm::initializeColvars()
{
    int errorCode = COLVARS_OK;
    errorCode |= set_unit_system(owner_.getUnitSystem(), false);
    errorCode |= set_target_temperature(owner_.getTargetTemperature());
    errorCode |= parse_module_config();
    errorCode |= setup();
    errorCode |= cvmodule->setup_input();
    errorCode |= cvmodule->setup_output();
    if (errorCode != COLVARS_OK || cvmodule->get_error() != COLVARS_OK) {
        throw OpenMMException(format_colvars_error(get_error_msgs()));
    }
    isInitialized_ = true;
}

int colvarproxy_openmm::setup()
{
    int errorCode = colvarproxy::setup();
    errorCode |= cvmodule->update_engine_parameters();
    return errorCode;
}

int colvarproxy_openmm::init_atom(int atomNumber)
{
    int atomId = atomNumber - 1;

    // Check if atom already exists
    auto it = std::find(atoms_ids.begin(), atoms_ids.end(), atomId);
    if (it != atoms_ids.end()) {
        size_t index = std::distance(atoms_ids.begin(), it);
        atoms_refcount[index] += 1;
        return static_cast<int>(index);
    }

    atomId = check_atom_id(atomNumber);
    if (atomId < 0 || cvmodule->get_error() != COLVARS_OK) {
        return COLVARS_INPUT_ERROR;
    }

    const int proxyIndex = add_atom_slot(atomId);
    // Update mass and charge from OpenMM system
    atoms_masses[proxyIndex] = system_.getParticleMass(atomId);
    atoms_charges[proxyIndex] = owner_.getParticleCharge(atomId);

    invalidateCache();
    return proxyIndex;
}

void colvarproxy_openmm::clear_atom(int index)
{
    colvarproxy::clear_atom(index);
    invalidateCache();
}

int colvarproxy_openmm::check_atom_id(int atomNumber)
{
    const int atomId = atomNumber - 1;
    if (atomId < 0 || atomId >= system_.getNumParticles()) {
        cvmodule->error("Error: invalid atom number specified, " + cvm::to_str(atomNumber) + "\n",
                        COLVARS_INPUT_ERROR);
        return -1;
    }
    return atomId;
}

void colvarproxy_openmm::request_total_force(bool yesno)
{
    total_force_requested = yesno;
}

bool colvarproxy_openmm::total_forces_enabled() const
{
    return total_force_requested;
}

bool colvarproxy_openmm::total_forces_same_step() const
{
    return totalForcesSameStep_;
}

int colvarproxy_openmm::set_unit_system(std::string const& unitsIn, bool checkOnly)
{
    // OpenMM uses gromacs units (nm, kJ/mol)
    static constexpr std::string_view kSupportedUnits = "gromacs";

    if (checkOnly) {
        return (unitsIn == kSupportedUnits || unitsIn == units) ? COLVARS_OK : COLVARS_ERROR;
    }

    if (unitsIn != kSupportedUnits) {
        cvmodule->error("Error: the OpenMM Colvars interface only supports \"gromacs\" units (nm, kJ/mol).\n",
                        COLVARS_INPUT_ERROR);
        return COLVARS_ERROR;
    }

    units = kSupportedUnits;
    angstrom_value_ = 0.1;      // 1 Angstrom = 0.1 nm
    kcal_mol_value_ = 4.184;   // 1 kcal/mol = 4.184 kJ/mol
    boltzmann_ = 0.001987191 * 4.184; // kJ/mol/K
    return COLVARS_OK;
}

void colvarproxy_openmm::add_energy(cvm::real energy)
{
    biasEnergy_ += energy;
}

void colvarproxy_openmm::log(std::string const& message)
{
    std::istringstream lines(message);
    std::string line;
    while (std::getline(lines, line)) {
        if (is_repeated_extended_coordinate_message(line)) {
            if (!reportedRepeatedExtendedCoordinate_) {
                std::cout << "colvars: Reinitializing extended coordinate after repeated "
                             "OpenMM force evaluation at the same step; further messages suppressed.\n";
                reportedRepeatedExtendedCoordinate_ = true;
            }
            continue;
        }
        std::cout << "colvars: " << line << '\n';
    }
}

void colvarproxy_openmm::error(std::string const& message)
{
    add_error_msg(message);
    throw OpenMMException(format_colvars_error(message));
}

cvm::real colvarproxy_openmm::rand_gaussian()
{
    if (gaussianRngHasSpare_) {
        gaussianRngHasSpare_ = false;
        return gaussianRngSpare_;
    }

    const cvm::real u1 = uniform_open_0_1(gaussianRngState_);
    const cvm::real u2 = uniform_open_0_1(gaussianRngState_);
    constexpr cvm::real twoPi = 6.283185307179586476925286766559;
    const cvm::real radius = std::sqrt(-2.0 * std::log(u1));
    const cvm::real angle = twoPi * u2;
    gaussianRngSpare_ = radius * std::sin(angle);
    gaussianRngHasSpare_ = true;
    return radius * std::cos(angle);
}

int colvarproxy_openmm::get_alch_lambda(cvm::real* lambda)
{
    if (!owner_.getAlchemyEnabled()) {
        return cvmodule->error("Error: alchemical lambda support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (lambda == nullptr) {
        return COLVARS_BUG_ERROR;
    }
    if (currentContext_ == nullptr) {
        *lambda = 0.0;
        return COLVARS_OK;
    }
    *lambda = contextParameter(*currentContext_, owner_.getLambdaParameterName(), 0.0);
    return COLVARS_OK;
}

int colvarproxy_openmm::send_alch_lambda()
{
    if (!owner_.getAlchemyEnabled()) {
        return cvmodule->error("Error: alchemical lambda support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (currentContext_ != nullptr && cached_alch_lambda_changed) {
        setContextParameter(*currentContext_, owner_.getLambdaParameterName(), cached_alch_lambda);
        cached_alch_lambda_changed = false;
    }
    return COLVARS_OK;
}

int colvarproxy_openmm::request_alch_energy_freq(int freq)
{
    if (!owner_.getAlchemyEnabled()) {
        return cvmodule->error("Error: alchemical lambda support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (freq != 1) {
        return cvmodule->error("Error: alchemical Colvars in OpenMM require timeStepFactor 1.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    return COLVARS_OK;
}

int colvarproxy_openmm::get_dE_dlambda(cvm::real* dEdLambda)
{
    if (!owner_.getAlchemyEnabled()) {
        return cvmodule->error("Error: alchemical lambda support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (dEdLambda == nullptr) {
        return COLVARS_BUG_ERROR;
    }
    if (currentContext_ == nullptr) {
        *dEdLambda = 0.0;
        return COLVARS_OK;
    }

    double derivative = currentLambdaDerivative_;
    if (!currentLambdaDerivativeValid_) {
        std::map<std::string, double> derivatives;
        currentContext_->getEnergyParameterDerivatives(derivatives);
        const auto derivative_found = derivatives.find(owner_.getLambdaParameterName());
        if (derivative_found != derivatives.end()) {
            derivative = derivative_found->second;
        } else {
            derivative =
                contextParameter(*currentContext_, owner_.getLambdaDerivativeParameterName(), 0.0);
        }
    }
    if (owner_.getScaleLambdaDerivativeByTabfAlpha()) {
        const double alpha = tabfAlpha(*currentContext_);
        if (alpha <= 0.0) {
            return cvmodule->error("Error: TABF alpha must be positive when scaling dE/dlambda.\n",
                                   COLVARS_ERROR);
        }
        derivative /= alpha;
    }
    *dEdLambda = derivative;
    return COLVARS_OK;
}

#ifdef OPENMM_COLVARS_HAS_TABF_ALPHA
int colvarproxy_openmm::get_tabf_alpha(cvm::real* alpha)
{
    if (!owner_.getTabfEnabled()) {
        return cvmodule->error("Error: TABF alpha support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (alpha == nullptr) {
        return COLVARS_BUG_ERROR;
    }
    if (currentContext_ == nullptr) {
        *alpha = 1.0;
        return COLVARS_OK;
    }
    *alpha = tabfAlpha(*currentContext_);
    return COLVARS_OK;
}

#ifdef OPENMM_COLVARS_HAS_TABF_ALPHA_BOUNDARIES
int colvarproxy_openmm::get_tabf_alpha_boundaries(cvm::real* lower, cvm::real* upper)
{
    if (!owner_.getTabfEnabled()) {
        return cvmodule->error("Error: TABF alpha support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (lower == nullptr || upper == nullptr) {
        return COLVARS_BUG_ERROR;
    }
    if (!tabfAlphaBoundariesValid_) {
        return cvmodule->error(
            "Error: OpenMM TABF alpha requires finite lowerBoundary and upperBoundary "
            "values with lowerBoundary < upperBoundary in the tabfAlpha colvar.\n",
            COLVARS_INPUT_ERROR);
    }
    *lower = tabfAlphaLowerBoundary_;
    *upper = tabfAlphaUpperBoundary_;
    return COLVARS_OK;
}
#endif

int colvarproxy_openmm::send_tabf_alpha()
{
    if (!owner_.getTabfEnabled()) {
        return cvmodule->error("Error: TABF alpha support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (currentContext_ != nullptr && cached_tabf_alpha_changed) {
        if (cached_tabf_alpha <= 0.0) {
            return cvmodule->error("Error: TABF alpha must remain positive.\n", COLVARS_ERROR);
        }
        const bool wroteIntegrator =
            setIntegratorGlobal(*currentContext_, owner_.getTabfAlphaParameterName(), cached_tabf_alpha);
        if (!wroteIntegrator) {
            setContextParameter(*currentContext_, owner_.getTabfAlphaParameterName(), cached_tabf_alpha);
        } else {
            try {
                setContextParameter(*currentContext_, owner_.getTabfAlphaParameterName(), cached_tabf_alpha);
            } catch (const OpenMMException&) {
            }
        }
        cached_tabf_alpha_changed = false;
    }
    return COLVARS_OK;
}

int colvarproxy_openmm::request_tabf_energy_freq(int freq)
{
    if (!owner_.getTabfEnabled()) {
        return cvmodule->error("Error: TABF alpha support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (freq != 1) {
        return cvmodule->error("Error: TABF alpha variables in OpenMM require timeStepFactor 1.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    return COLVARS_OK;
}

int colvarproxy_openmm::get_dE_dtabf_alpha(cvm::real* dEdAlpha)
{
    if (!owner_.getTabfEnabled()) {
        return cvmodule->error("Error: TABF alpha support is disabled for this ColvarsForce.\n",
                               COLVARS_NOT_IMPLEMENTED);
    }
    if (dEdAlpha == nullptr) {
        return COLVARS_BUG_ERROR;
    }
    if (currentContext_ == nullptr) {
        *dEdAlpha = 0.0;
        return COLVARS_OK;
    }

    double derivative =
        integratorGlobal(*currentContext_, owner_.getTabfAlphaDerivativeParameterName(),
                         std::numeric_limits<double>::quiet_NaN());
    if (std::isnan(derivative)) {
        derivative =
            contextParameter(*currentContext_, owner_.getTabfAlphaDerivativeParameterName(), 0.0);
    }
    *dEdAlpha = derivative;
    return COLVARS_OK;
}
#endif

int colvarproxy_openmm::load_atoms_pdb(char const* filename,
                                      cvm::atom_group& atoms,
                                      std::string const& pdbField,
                                      double pdbFieldValue)
{
    const char field = normalized_pdb_field(pdbField);
    if (field == '\0') {
        return cvmodule->error("Error: load_atoms_pdb requires a PDB selector field.\n",
                               COLVARS_INPUT_ERROR);
    }

    const std::string filenameString = filename == nullptr ? std::string() : std::string(filename);
    std::ifstream input(filenameString);
    if (!input) {
        return cvmodule->error("Error: cannot open PDB file \"" + filenameString + "\".\n",
                               COLVARS_FILE_ERROR);
    }

    auto modifyAtoms = atoms.get_atom_modifier();
    std::string line;
    int pdbAtomIndex = 0;
    while (std::getline(input, line)) {
        if (!starts_with_record(line)) {
            continue;
        }
        if (pdb_field_matches(line, field, pdbFieldValue)) {
            if (pdbAtomIndex >= system_.getNumParticles()) {
                return cvmodule->error(
                    "Error: PDB file \"" + filenameString + "\" selects atom number " +
                        std::to_string(pdbAtomIndex + 1) +
                        ", which is outside the OpenMM System.\n",
                    COLVARS_INPUT_ERROR);
            }
            if (atoms.is_enabled(colvardeps::f_ag_scalable)) {
                modifyAtoms.add_atom_id(pdbAtomIndex);
            } else {
                modifyAtoms.add_atom(cvm::atom_group::init_atom_from_proxy(this, pdbAtomIndex + 1));
            }
        }
        ++pdbAtomIndex;
    }
    return cvmodule->get_error() ? COLVARS_ERROR : COLVARS_OK;
}

int colvarproxy_openmm::load_coords_pdb(char const* filename,
                                       std::vector<cvm::atom_pos>& positions,
                                       std::vector<int> const& sortedIds,
                                       std::string const& pdbField,
                                       double pdbFieldValue)
{
    const char field = normalized_pdb_field(pdbField);
    const std::string filenameString = filename == nullptr ? std::string() : std::string(filename);
    int previousId = -1;
    for (int atomId : sortedIds) {
        if (atomId < 0 || atomId >= system_.getNumParticles()) {
            return cvmodule->error(
                "Error: PDB file \"" + filenameString + "\" requested atom number " +
                    std::to_string(atomId + 1) + ", which is outside the OpenMM System.\n",
                COLVARS_INPUT_ERROR);
        }
        if (atomId <= previousId) {
            return cvmodule->error(
                "Error: requested atom numbers for PDB file \"" + filenameString +
                    "\" must be strictly increasing without duplicates.\n",
                COLVARS_INPUT_ERROR);
        }
        previousId = atomId;
    }

    std::ifstream input(filenameString);
    if (!input) {
        return cvmodule->error("Error: cannot open PDB file \"" + filenameString + "\".\n",
                               COLVARS_FILE_ERROR);
    }

    std::vector<cvm::atom_pos> selectedPositions;
    std::string line;
    int pdbAtomIndex = 0;
    size_t nextSortedId = 0;
    while (std::getline(input, line)) {
        if (!starts_with_record(line)) {
            continue;
        }

        bool useThisAtom = pdb_field_matches(line, field, pdbFieldValue);
        if (!sortedIds.empty()) {
            useThisAtom = nextSortedId < sortedIds.size() && sortedIds[nextSortedId] == pdbAtomIndex;
            if (useThisAtom) {
                ++nextSortedId;
            }
        }

        if (useThisAtom) {
            const auto pos = pdb_position_angstrom(line);
            selectedPositions.emplace_back(angstrom_to_internal(pos.x),
                                           angstrom_to_internal(pos.y),
                                           angstrom_to_internal(pos.z));
        }
        ++pdbAtomIndex;
    }

    if (!sortedIds.empty() && nextSortedId != sortedIds.size()) {
        return cvmodule->error("Error: PDB file \"" + filenameString +
                                   "\" does not contain requested atom number " +
                                   std::to_string(sortedIds[nextSortedId] + 1) + ".\n",
                               COLVARS_INPUT_ERROR);
    }
    if (!positions.empty() && positions.size() != selectedPositions.size()) {
        return cvmodule->error("Error: PDB coordinate count does not match requested positions.\n",
                               COLVARS_INPUT_ERROR);
    }

    positions = selectedPositions;
    return COLVARS_OK;
}

int colvarproxy_openmm::check_replicas_enabled()
{
    return COLVARS_NOT_IMPLEMENTED;
}

int colvarproxy_openmm::replica_index()
{
    return 0;
}

int colvarproxy_openmm::num_replicas()
{
    return 1;
}

void colvarproxy_openmm::replica_comm_barrier()
{
}

int colvarproxy_openmm::replica_comm_recv(char*, int, int)
{
    return COLVARS_NOT_IMPLEMENTED;
}

int colvarproxy_openmm::replica_comm_send(char*, int, int)
{
    return COLVARS_NOT_IMPLEMENTED;
}

int colvarproxy_openmm::run_force_callback()
{
    return cvmodule->error("Error: scripted Colvars forces are not supported by the OpenMM v1 interface.\n",
                           COLVARS_NOT_IMPLEMENTED);
}

int colvarproxy_openmm::run_colvar_callback(std::string const&,
                                           std::vector<const colvarvalue*> const&,
                                           colvarvalue&)
{
    return cvmodule->error("Error: scripted Colvars functions are not supported by the OpenMM v1 interface.\n",
                           COLVARS_NOT_IMPLEMENTED);
}

int colvarproxy_openmm::run_colvar_gradient_callback(std::string const&,
                                                    std::vector<const colvarvalue*> const&,
                                                    std::vector<cvm::matrix2d<cvm::real>>&)
{
    return cvmodule->error("Error: scripted Colvars gradients are not supported by the OpenMM v1 interface.\n",
                           COLVARS_NOT_IMPLEMENTED);
}

int colvarproxy_openmm::updateInput(ContextImpl& context, const std::vector<Vec3>& positions,
                                  const std::vector<Vec3>* forceSnapshot)
{
    currentContext_ = &context;
    biasEnergy_ = 0.0;

    updateColvarsStep(context);
    const double timestepFs = 1000.0 * context.getIntegrator().getStepSize();
    if (timestepFs != lastIntegrationTimestepFs_) {
        set_integration_timestep(timestepFs);
        lastIntegrationTimestepFs_ = timestepFs;
    }
    updatePbc(context);
    updatePositions(positions);
    captureLambdaDerivative(context);
    updateTotalForces(context, positions, forceSnapshot);

    auto& appliedForces = *(modify_atom_applied_forces());
    std::fill(appliedForces.begin(), appliedForces.end(), cvm::rvector(0.0, 0.0, 0.0));
    return COLVARS_OK;
}

void colvarproxy_openmm::initializeStepDetection(ContextImpl& context)
{
    detectsSteps_ = calls_update_context_state(context.getIntegrator());
    validateBarostat();
    findPhysicalForceGroups(context);
}

void colvarproxy_openmm::findPhysicalForceGroups(ContextImpl& context)
{
    for (int i = 0; i < system_.getNumForces(); ++i) {
        const Force& force = system_.getForce(i);
        if (&force == &owner_ || is_monte_carlo_barostat(force) ||
            dynamic_cast<const CMMotionRemover*>(&force) != nullptr ||
            dynamic_cast<const AndersenThermostat*>(&force) != nullptr) {
            continue;
        }
        physicalGroups_ |= 1 << force.getForceGroup();
        const auto* nonbonded = dynamic_cast<const NonbondedForce*>(&force);
        if (nonbonded != nullptr && nonbonded->getReciprocalSpaceForceGroup() >= 0) {
            physicalGroups_ |= 1 << nonbonded->getReciprocalSpaceForceGroup();
        }
    }
    physicalGroups_ &= context.getIntegrator().getIntegrationForceGroups();
}

void colvarproxy_openmm::markStep()
{
    if (stepMarked_ && missedTotalForces_) {
        throw OpenMMException("Colvars needs total forces (e.g. for ABF), but the integrator does not evaluate "
                              "all force groups at the same positions as ColvarsForce in each step. With a multiple "
                              "time step integrator, put ColvarsForce in the group evaluated least often. Groups that "
                              "are not integrated can be excluded with setIntegrationForceGroups().");
    }
    stepMarked_ = true;
    missedTotalForces_ = false;
}

bool colvarproxy_openmm::needsOtherForceGroups(int groups) const
{
    return total_force_requested && (physicalGroups_ & ~groups) != 0;
}

void colvarproxy_openmm::saveGroupForces(ContextImpl& context, const std::vector<Vec3>& positions, int groups,
                                         const std::vector<Vec3>* forceSnapshot)
{
    groups &= physicalGroups_;
    if (groups == 0) {
        return;
    }
    auto saved = std::find_if(savedGroupForces_.begin(), savedGroupForces_.end(),
                              [&](const GroupForces& other) { return other.groups == groups; });
    if (saved == savedGroupForces_.end()) {
        saved = savedGroupForces_.insert(saved, GroupForces());
        saved->groups = groups;
    }
    const auto& forces = completeForces(context, positions, forceSnapshot);
    saved->positions = positions;
    saved->forces.clear();
    for (int atomIndex : atoms_ids) {
        saved->forces.push_back(forces.at(atomIndex));
    }
}

bool colvarproxy_openmm::findMissingGroupForces(const std::vector<Vec3>& positions, int groups)
{
    missingGroupForces_.clear();
    int missing = physicalGroups_ & ~groups;
    // Allow for rounding when a GPU platform reorders atoms between two evaluations (in nm)
    constexpr double tolerance = 1.0e-5;
    const auto samePositions = [&](const std::vector<Vec3>& saved) {
        for (size_t i = 0; i < positions.size(); ++i) {
            const Vec3 shift = saved.at(i) - positions[i];
            if ((std::abs(shift[0]) > tolerance || std::abs(shift[1]) > tolerance ||
                 std::abs(shift[2]) > tolerance) &&
                // Reference and CPU only update virtual sites at the end of a CustomIntegrator step
                !system_.isVirtualSite(static_cast<int>(i))) {
                return false;
            }
        }
        return true;
    };
    for (const GroupForces& saved : savedGroupForces_) {
        if ((saved.groups & ~missing) == 0 && saved.forces.size() == atoms_ids.size() &&
            samePositions(saved.positions)) {
            missingGroupForces_.push_back(&saved);
            missing &= ~saved.groups;
        }
    }
    return missing == 0;
}

bool colvarproxy_openmm::beginFinalEvaluation(ContextImpl& context)
{
    const long long step = context.getOwner().getStepCount();
    if (lastRealStep_ == step) {
        return false;
    }
    const Integrator* integrator = &context.getIntegrator();
    while (const auto* compound = dynamic_cast<const CompoundIntegrator*>(integrator)) {
        integrator = &compound->getIntegrator(compound->getCurrentIntegrator());
    }
    if (dynamic_cast<const CustomIntegrator*>(integrator) != nullptr && lastRealStep_ + 1 == step) {
        // Some integrators, such as MTSIntegrator, evaluate forces at the end of each step
        std::vector<Vec3> positions;
        context.getPositions(positions);
        bool unchanged = lastRealPositions_.size() == atoms_ids.size();
        for (size_t i = 0; unchanged && i < atoms_ids.size(); ++i) {
            unchanged = same_vec3(lastRealPositions_[i], positions[atoms_ids[i]]);
        }
        if (unchanged) {
            return false;
        }
    }
    finishing_ = true;
    stepMarked_ = true;
    return true;
}

void colvarproxy_openmm::endFinalEvaluation()
{
    finishing_ = false;
    stepMarked_ = false;
    missedTotalForces_ = false;
}

void colvarproxy_openmm::writeFinalOutput()
{
    if (post_run() != COLVARS_OK || cvmodule->get_error() != COLVARS_OK) {
        throw OpenMMException(format_colvars_error(get_error_msgs()));
    }
}

void colvarproxy_openmm::validateBarostat() const
{
    bool hasBarostat = false;
    bool afterOwner = false;
    for (int i = 0; i < system_.getNumForces(); ++i) {
        const Force& force = system_.getForce(i);
        if (&force == &owner_) {
            afterOwner = true;
        } else if (is_monte_carlo_barostat(force)) {
            hasBarostat = true;
            if (afterOwner) {
                throw OpenMMException("ColvarsForce must be added to the System after any Monte Carlo "
                                      "barostat, so that trial moves can be told apart from real steps.");
            }
        }
    }
    if (!hasBarostat) {
        return;
    }
    if (!detectsSteps_) {
        throw OpenMMException("Using Colvars with a Monte Carlo barostat and a CustomIntegrator requires "
                              "the integrator to call addUpdateContextState().");
    }

    // The energies of trial moves must include all biases, for the trial coordinates
    for (const colvar* cv : *cvmodule->variables()) {
        if (cv->get_time_step_factor() > 1) {
            throw OpenMMException("Colvars timeStepFactor > 1 is not supported with a Monte Carlo barostat: "
                                  "energies would be missing on some steps.");
        }
    }
    for (colvarbias* bias : cvmodule->biases) {
        if (bias->get_time_step_factor() > 1) {
            throw OpenMMException("Colvars timeStepFactor > 1 is not supported with a Monte Carlo barostat: "
                                  "energies would be missing on some steps.");
        }
        if (bias->bias_type != "abf" || bias->num_variables() < 2 ||
            !bias->is_enabled(colvardeps::f_cvb_apply_force)) {
            continue;
        }
        for (size_t i = 0; i < bias->num_variables(); ++i) {
            // The energy of a bias on extended coordinates does not change in a trial move
            if (!bias->variables(i)->is_enabled(colvardeps::f_cv_extended_Lagrangian) ||
                bias->is_enabled(colvardeps::f_cvb_bypass_ext_lagrangian)) {
                throw OpenMMException("ABF on two or more variables does not have a well-defined energy, and "
                                      "cannot be used with a Monte Carlo barostat. Use extended-Lagrangian "
                                      "variables (eABF) instead.");
            }
        }
    }
}

double colvarproxy_openmm::calculate(ContextImpl& context, const std::vector<Vec3>& positions,
                                    bool includeForces, int groups,
                                    const std::vector<Vec3>* forceSnapshot)
{
    if (!isInitialized_) {
        initializeColvars();
    }

    // A CompoundIntegrator can switch to an adaptive integrator between calls.
    const Integrator* integrator = &context.getIntegrator();
    while (const auto* compound = dynamic_cast<const CompoundIntegrator*>(integrator)) {
        integrator = &compound->getIntegrator(compound->getCurrentIntegrator());
    }
    if ((dynamic_cast<const VariableLangevinIntegrator*>(integrator) != nullptr ||
         dynamic_cast<const VariableVerletIntegrator*>(integrator) != nullptr) &&
        cvmodule->num_variables_feature(colvardeps::f_cv_extended_Lagrangian) > 0) {
        // These integrators determine the new step size only after computing forces.
        throw OpenMMException("Colvars extended-Lagrangian dynamics require a step size known "
                              "at force evaluation. OpenMM adaptive integrators are not supported.");
    }

    if (currentContext_ != &context) {
        lastLambdaWritebackStep_ = -1;
        lastTabfAlphaWritebackStep_ = -1;
    }
    currentContext_ = &context;

    const bool hasTotalForces = !total_force_requested || findMissingGroupForces(positions, groups);
    if (detectsSteps_) {
        // Only one force evaluation after updateContextState() is part of the trajectory: the first
        // one, or if Colvars needs total forces, the first one where those of all groups are known
        const bool isRealStep = stepMarked_ && includeForces && hasTotalForces;
        if (stepMarked_ && includeForces) {
            missedTotalForces_ = !hasTotalForces;
        }
        ScopedTrialEvaluation scope(cvmodule, !isRealStep);
        if (!isRealStep) {
            if ((updateInput(context, positions, forceSnapshot) | cvmodule->calc()) != COLVARS_OK ||
                cvmodule->get_error() != COLVARS_OK) {
                throw OpenMMException(format_colvars_error(get_error_msgs()));
            }
            return biasEnergy();
        }
        stepMarked_ = false;
        // Each real step must be computed
        invalidateCache();
        // After finishRun(), the next run starts by repeating the last step, as in other MD engines
        b_simulation_continuing = context.getOwner().getStepCount() == lastRealStep_;
    } else if (includeForces && !hasTotalForces) {
        throw OpenMMException("Colvars needs total forces (e.g. for ABF), but the CustomIntegrator evaluates force "
                              "groups separately. This requires the integrator to call addUpdateContextState().");
    }
    lastRealStep_ = context.getOwner().getStepCount();
    lastRealPositions_.clear();
    for (int atomIndex : atoms_ids) {
        lastRealPositions_.push_back(positions.at(atomIndex));
    }
    // The repeated step will update extended parameters again: let it set them in the Context
    const bool writesParameters = !(detectsSteps_ && finishing_);

    long long openmmStep = 0;
    bool usesPbc = false;
    Vec3 boxA;
    Vec3 boxB;
    Vec3 boxC;
    double lambdaValue = 0.0;
    double tabfAlphaValue = 1.0;
    std::vector<Vec3> requestedPositions;
    const bool canUseCache = buildCacheKey(context,
                                           positions,
                                           openmmStep,
                                           usesPbc,
                                           boxA,
                                           boxB,
                                           boxC,
                                           lambdaValue,
                                           tabfAlphaValue,
                                           requestedPositions);
    if (canUseCache && cacheMatches(openmmStep,
                                    usesPbc,
                                    boxA,
                                    boxB,
                                    boxC,
                                    lambdaValue,
                                    tabfAlphaValue,
                                    requestedPositions)) {
        // Extended coordinates were already integrated with the previous step size:
        // reusing the cached result would silently use the wrong timestep.
        // (A TABF readback of the preceding, completed step is not affected.)
        if (cachedOpenmmStep_ == openmmStep &&
            1000.0 * context.getIntegrator().getStepSize() != lastIntegrationTimestepFs_ &&
            cvmodule->num_variables_feature(colvardeps::f_cv_extended_Lagrangian) > 0) {
            throw OpenMMException("Cannot change the OpenMM step size after Colvars forces were "
                                  "evaluated on the same step with an extended-Lagrangian coordinate. "
                                  "Set the step size before the first force evaluation of a step.");
        }
        biasEnergy_ = cachedBiasEnergy_;
        auto& appliedForces = *(modify_atom_applied_forces());
        appliedForces = cachedAppliedForces_;
        return cachedBiasEnergy_;
    }

    int errorCode = updateInput(context, positions, forceSnapshot);
    errorCode |= cvmodule->calc();
    // OpenMM can re-evaluate forces within a single integrator step.
    // Publish lambda back to the Context only on the first evaluation of that step.
    if (owner_.getAlchemyEnabled() && writesParameters && lastLambdaWritebackStep_ != openmmStep) {
        errorCode |= send_alch_lambda();
        if (errorCode == COLVARS_OK && cvmodule->get_error() == COLVARS_OK) {
            lastLambdaWritebackStep_ = openmmStep;
        }
    }
#ifdef OPENMM_COLVARS_HAS_TABF_ALPHA
    if (owner_.getTabfEnabled() && writesParameters && lastTabfAlphaWritebackStep_ != openmmStep) {
        errorCode |= send_tabf_alpha();
        if (errorCode == COLVARS_OK && cvmodule->get_error() == COLVARS_OK) {
            lastTabfAlphaWritebackStep_ = openmmStep;
        }
    }
#endif
    if (errorCode != COLVARS_OK || cvmodule->get_error() != COLVARS_OK) {
        throw OpenMMException(format_colvars_error(get_error_msgs()));
    }
    const double energy = biasEnergy();
    if (canUseCache) {
        double cacheLambdaValue = lambdaValue;
        if (owner_.getAlchemyEnabled()) {
            cacheLambdaValue = contextParameter(context, owner_.getLambdaParameterName(), lambdaValue);
        }
        double cacheTabfAlphaValue = tabfAlphaValue;
        if (owner_.getTabfEnabled()) {
            cacheTabfAlphaValue = tabfAlpha(context);
        }
        requestedPositions.clear();
        requestedPositions.reserve(atoms_ids.size());
        for (int atomIndex : atoms_ids) {
            if (atomIndex < 0 || atomIndex >= static_cast<int>(positions.size())) {
                invalidateCache();
                return energy;
            }
            requestedPositions.push_back(positions[atomIndex]);
        }
        cachedRequestedPositions_ = std::move(requestedPositions);
        storeCache(openmmStep,
                   usesPbc,
                   boxA,
                   boxB,
                   boxC,
                   cacheLambdaValue,
                   cacheTabfAlphaValue);
    } else {
        invalidateCache();
    }
    return energy;
}

void colvarproxy_openmm::addForcesToOpenMM(std::vector<Vec3>& forces) const
{
    clearPreviousOpenMMForces(forces);

    const auto& appliedForces = *(get_atom_applied_forces());
    previousForceAtoms_.clear();
    previousForceAtoms_.reserve(atoms_ids.size());
    for (size_t proxyIndex = 0; proxyIndex < atoms_ids.size(); ++proxyIndex) {
        const int openmmAtomIndex = atoms_ids[proxyIndex];
        const cvm::rvector& force = appliedForces[proxyIndex];
        forces[openmmAtomIndex][0] = force.x;
        forces[openmmAtomIndex][1] = force.y;
        forces[openmmAtomIndex][2] = force.z;
        previousForceAtoms_.push_back(openmmAtomIndex);
    }
}

double colvarproxy_openmm::biasEnergy() const
{
    return biasEnergy_;
}

void colvarproxy_openmm::updatePbc(ContextImpl& context)
{
    if (!shouldUsePbc(context)) {
        if (boundaries_.type() != cvm::system_boundary_conditions::types::non_periodic) {
            boundaries_.reset();
        }
        return;
    }

    Vec3 a;
    Vec3 b;
    Vec3 c;
    context.getPeriodicBoxVectors(a, b, c);
    if (same_vec3(a, lastPbcA_) &&
        same_vec3(b, lastPbcB_) &&
        same_vec3(c, lastPbcC_)) {
        return;
    }
    const cvm::rvector a1(a[0], a[1], a[2]);
    const cvm::rvector a2(b[0], b[1], b[2]);
    const cvm::rvector a3(c[0], c[1], c[2]);
    const int p1 = ( a1.norm2() ? 1 : 0 );
    const int p2 = ( a2.norm2() ? 1 : 0 );
    const int p3 = ( a3.norm2() ? 1 : 0 );
    boundaries_.set_boundaries(p1, p2, p3, a1, a2, a3);

    lastPbcA_ = a;
    lastPbcB_ = b;
    lastPbcC_ = c;
}

bool colvarproxy_openmm::shouldUsePbc(ContextImpl&) const
{
    switch (owner_.getPbcMode()) {
        case ColvarsForce::PbcMode::Enabled:
            return true;
        case ColvarsForce::PbcMode::Disabled:
            return false;
        case ColvarsForce::PbcMode::Auto:
            if (!autoPbcResolved_) {
                cachedAutoPbc_ = resolveAutoPbcMode();
                autoPbcResolved_ = true;
            }
            return cachedAutoPbc_;
    }
    return false;
}

bool colvarproxy_openmm::resolveAutoPbcMode() const
{
    for (int forceIndex = 0; forceIndex < system_.getNumForces(); ++forceIndex) {
        const Force& force = system_.getForce(forceIndex);
        if (&force == &owner_) {
            continue;
        }
        try {
            if (force.usesPeriodicBoundaryConditions()) {
                return true;
            }
        } catch (const OpenMMException&) {
            continue;
        }
    }
    return false;
}

bool colvarproxy_openmm::buildCacheKey(ContextImpl& context,
                                      const std::vector<Vec3>& positions,
                                      long long& openmmStep,
                                      bool& usesPbc,
                                      Vec3& boxA,
                                      Vec3& boxB,
                                      Vec3& boxC,
                                      double& lambdaValue,
                                      double& tabfAlphaValue,
                                      std::vector<Vec3>& requestedPositions) const
{
    openmmStep = context.getOwner().getStepCount();
    usesPbc = shouldUsePbc(context);
    if (usesPbc) {
        context.getPeriodicBoxVectors(boxA, boxB, boxC);
    } else {
        boxA = Vec3();
        boxB = Vec3();
        boxC = Vec3();
    }

    lambdaValue = 0.0;
    if (owner_.getAlchemyEnabled()) {
        lambdaValue = contextParameter(context, owner_.getLambdaParameterName(), 0.0);
    }
    tabfAlphaValue = owner_.getTabfEnabled() ? tabfAlpha(context) : 1.0;

    requestedPositions.clear();
    requestedPositions.reserve(atoms_ids.size());
    for (int atomIndex : atoms_ids) {
        if (atomIndex < 0 || atomIndex >= static_cast<int>(positions.size())) {
            return false;
        }
        requestedPositions.push_back(positions[atomIndex]);
    }
    return true;
}

bool colvarproxy_openmm::cacheMatches(long long openmmStep,
                                     bool usesPbc,
                                     const Vec3& boxA,
                                     const Vec3& boxB,
                                     const Vec3& boxC,
                                     double lambdaValue,
                                     double tabfAlphaValue,
                                     const std::vector<Vec3>& requestedPositions) const
{
    if (!cacheValid_ || cachedUsesPbc_ != usesPbc) {
        return false;
    }
    const bool tabfPostStepReadback =
        owner_.getTabfEnabled() && cachedOpenmmStep_ + 1 == openmmStep;
    if (cachedOpenmmStep_ != openmmStep && !tabfPostStepReadback) {
        return false;
    }
    if (!same_scalar(lambdaValue, cachedLambdaValue_)) {
        return false;
    }
    if (!same_scalar(tabfAlphaValue, cachedTabfAlphaValue_)) {
        return false;
    }
    if (cachedAtomIds_ != atoms_ids) {
        return false;
    }
    if (usesPbc &&
        (!same_vec3(cachedPbcA_, boxA) ||
         !same_vec3(cachedPbcB_, boxB) ||
         !same_vec3(cachedPbcC_, boxC))) {
        return false;
    }
    if (requestedPositions.size() != cachedRequestedPositions_.size()) {
        return false;
    }
    for (size_t index = 0; index < requestedPositions.size(); ++index) {
        if (!same_position(requestedPositions[index], cachedRequestedPositions_[index])) {
            return false;
        }
    }
    return cachedAppliedForces_.size() == atoms_ids.size();
}

void colvarproxy_openmm::storeCache(long long openmmStep,
                                   bool usesPbc,
                                   const Vec3& boxA,
                                   const Vec3& boxB,
                                   const Vec3& boxC,
                                   double lambdaValue,
                                   double tabfAlphaValue)
{
    cachedOpenmmStep_ = openmmStep;
    cachedUsesPbc_ = usesPbc;
    cachedPbcA_ = boxA;
    cachedPbcB_ = boxB;
    cachedPbcC_ = boxC;
    cachedLambdaValue_ = lambdaValue;
    cachedTabfAlphaValue_ = tabfAlphaValue;
    cachedBiasEnergy_ = biasEnergy();
    cachedAtomIds_ = atoms_ids;
    cachedAppliedForces_ = *(get_atom_applied_forces());
    cacheValid_ = true;
}

void colvarproxy_openmm::invalidateCache()
{
    cacheValid_ = false;
    cachedAtomIds_.clear();
    cachedRequestedPositions_.clear();
    cachedAppliedForces_.clear();
}

void colvarproxy_openmm::updateColvarsStep(ContextImpl& context)
{
    const long long openmmStep = context.getOwner().getStepCount();
    if (!stepMappingInitialized_) {
        openmmInitialStep_ = openmmStep;
        colvarsInitialStep_ = !owner_.getRestartInputPrefix().empty() || cvmodule->it_restart != 0 ?
            cvmodule->it_restart :
            static_cast<cvm::step_number>(openmmStep);
        cvmodule->it = colvarsInitialStep_;
        stepMappingInitialized_ = !cvmodule->trial_evaluation();
        return;
    }

    const long long openmmStepDelta = openmmStep - openmmInitialStep_;
    cvmodule->it = colvarsInitialStep_ + static_cast<cvm::step_number>(openmmStepDelta);
}

void colvarproxy_openmm::updatePositions(const std::vector<Vec3>& positions)
{
    auto& colvarsPositions = *(modify_atom_positions());
    for (size_t proxyIndex = 0; proxyIndex < atoms_ids.size(); ++proxyIndex) {
        const Vec3& position = positions[atoms_ids[proxyIndex]];
        colvarsPositions[proxyIndex] = cvm::rvector(
            position[0],
            position[1],
            position[2]);
    }
}

void colvarproxy_openmm::updateTotalForces(ContextImpl& context, const std::vector<Vec3>& positions,
                                         const std::vector<Vec3>* forceSnapshot)
{
    if (!total_force_requested) {
        return;
    }
    if (cvmodule->trial_evaluation()) {
        set_total_forces_invalid();
        return;
    }

    const auto& forces = completeForces(context, positions, forceSnapshot);
    if (forces.size() != static_cast<size_t>(system_.getNumParticles())) {
        set_total_forces_invalid();
        cvmodule->error("Error: OpenMM did not provide total forces required by ABF.\n",
                        COLVARS_ERROR);
        return;
    }

    auto& totalForces = *(modify_atom_total_forces());
    for (size_t proxyIndex = 0; proxyIndex < atoms_ids.size(); ++proxyIndex) {
        Vec3 force = forces[atoms_ids[proxyIndex]];
        for (const GroupForces* saved : missingGroupForces_) {
            force += saved->forces[proxyIndex];
        }
        totalForces[proxyIndex] = cvm::rvector(
            force[0],
            force[1],
            force[2]);
    }
    set_total_forces_valid();
}

const std::vector<Vec3>& colvarproxy_openmm::completeForces(ContextImpl& context,
                                                            const std::vector<Vec3>& positions,
                                                            const std::vector<Vec3>* forceSnapshot)
{
    if (forceSnapshot != nullptr) {
        return *forceSnapshot;
    }
    context.getForces(systemForceBuffer_);
#ifdef OPENMM_COLVARS_HAVE_CPU_FORCE_BUFFERS
    if (context.getPlatform().getName() == "CPU") {
        // Match the CPU finish kernel's float sum, without modifying its buffers.
        const auto& threadForces = CpuPlatform::getPlatformData(context).threadForce;
        for (size_t i = 0; i < systemForceBuffer_.size(); ++i) {
            float local[3] = {};
            for (const auto& threadForce : threadForces) {
                for (int axis = 0; axis < 3; ++axis) {
                    local[axis] += threadForce[4 * i + axis];
                }
            }
            systemForceBuffer_[i] += Vec3(local[0], local[1], local[2]);
        }
    }
#endif
    if (virtualSites_) {
        Vec3 boxVectors[3];
        context.getPeriodicBoxVectors(boxVectors[0], boxVectors[1], boxVectors[2]);
        // Only redistribute the force snapshot. OpenMM still finishes its own buffer.
        virtualSites_->distributeForces(system_, positions, systemForceBuffer_, boxVectors);
    }
    return systemForceBuffer_;
}

bool colvarproxy_openmm::inferTotalForcesSameStep() const
{
    return !config_has_geometrical_eabf(owner_config_text(owner_));
}

void colvarproxy_openmm::clearPreviousOpenMMForces(std::vector<Vec3>& forces) const
{
    for (int atomIndex : previousForceAtoms_) {
        forces[atomIndex] = Vec3();
    }
}

void colvarproxy_openmm::captureLambdaDerivative(ContextImpl& context)
{
    currentLambdaDerivativeValid_ = false;
    currentLambdaDerivative_ = 0.0;
    if (!owner_.getAlchemyEnabled()) {
        return;
    }

    std::map<std::string, double> derivatives;
    context.getEnergyParameterDerivatives(derivatives);
    const auto derivative_found = derivatives.find(owner_.getLambdaParameterName());
    if (derivative_found != derivatives.end()) {
        currentLambdaDerivative_ = derivative_found->second;
        currentLambdaDerivativeValid_ = true;
        return;
    }

    const auto& parameters = context.getParameters();
    if (parameters.find(owner_.getLambdaDerivativeParameterName()) != parameters.end()) {
        currentLambdaDerivative_ =
            contextParameter(context, owner_.getLambdaDerivativeParameterName(), 0.0);
        currentLambdaDerivativeValid_ = true;
    }
}

double colvarproxy_openmm::contextParameter(ContextImpl& context,
                                           const std::string& name,
                                           double defaultValue) const
{
    try {
        return context.getParameter(name);
    } catch (const OpenMMException&) {
        return defaultValue;
    }
}

void colvarproxy_openmm::setContextParameter(ContextImpl& context,
                                            const std::string& name,
                                            double value) const
{
    try {
        context.setParameter(name, value);
    } catch (const OpenMMException& exception) {
        throw OpenMMException("Colvars-OpenMM failed to set context parameter \"" + name +
                              "\": " + exception.what());
    }
}

double colvarproxy_openmm::integratorGlobal(ContextImpl& context,
                                           const std::string& name,
                                           double defaultValue) const
{
    auto* customIntegrator = dynamic_cast<CustomIntegrator*>(&context.getIntegrator());
    if (customIntegrator == nullptr) {
        return defaultValue;
    }
    try {
        return customIntegrator->getGlobalVariableByName(name);
    } catch (const OpenMMException&) {
        return defaultValue;
    }
}

bool colvarproxy_openmm::setIntegratorGlobal(ContextImpl& context,
                                            const std::string& name,
                                            double value) const
{
    auto* customIntegrator = dynamic_cast<CustomIntegrator*>(&context.getIntegrator());
    if (customIntegrator == nullptr) {
        return false;
    }
    try {
        customIntegrator->setGlobalVariableByName(name, value);
        return true;
    } catch (const OpenMMException&) {
        return false;
    }
}

double colvarproxy_openmm::tabfAlpha(ContextImpl& context) const
{
    return integratorGlobal(context,
                            owner_.getTabfAlphaParameterName(),
                            contextParameter(context, owner_.getTabfAlphaParameterName(), 1.0));
}
