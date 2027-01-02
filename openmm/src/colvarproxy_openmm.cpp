#include "colvarproxy_openmm.h"
#include "AlchemicalPMEForce.h"
#include "TemperatureScalingIntegrator.h"

#include "openmm/CompoundIntegrator.h"
#include "openmm/Context.h"
#include "openmm/CustomAngleForce.h"
#include "openmm/CustomBondForce.h"
#include "openmm/CustomCentroidBondForce.h"
#include "openmm/CustomCompoundBondForce.h"
#include "openmm/CustomCVForce.h"
#include "openmm/CustomExternalForce.h"
#include "openmm/CustomGBForce.h"
#include "openmm/CustomHbondForce.h"
#include "openmm/CustomIntegrator.h"
#include "openmm/CustomManyParticleForce.h"
#include "openmm/CustomNonbondedForce.h"
#include "openmm/CustomTorsionForce.h"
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
#include "openmm/internal/ForceImpl.h"
#include "ReferenceVirtualSites.h"
#ifdef OPENMM_COLVARS_HAVE_CPU_FORCE_BUFFERS
#include "CpuPlatform.h"
#endif

#include "colvaratoms.h"
#include "colvar.h"
#include "colvarbias.h"
#include "colvarcomp.h"
#include "colvarmodule.h"
#include "colvarproxy_openmm_version.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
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

/// Read a number from fixed columns; returns false if it is missing or invalid
bool read_pdb_number(const std::string& line, size_t offset, size_t count, double& value)
{
    if (line.size() <= offset) {
        return false;
    }
    const std::string field = line.substr(offset, count);
    char* end = nullptr;
    value = std::strtod(field.c_str(), &end);
    return end != field.c_str() && field.find_first_not_of(" \t\r", end - field.c_str()) == std::string::npos;
}

char normalized_pdb_field(const std::string& field)
{
    if (field.empty()) {
        return '\0';
    }
    return static_cast<char>(std::toupper(static_cast<unsigned char>(field[0])));
}

bool is_pdb_selector_field(char field)
{
    return field != '\0' && std::string("OBXYZ").find(field) != std::string::npos;
}

/// Is this atom selected by the given field? Returns false if the field cannot be read
bool match_pdb_field(const std::string& line, char field, double requestedValue, bool& matches)
{
    static const std::map<char, std::pair<size_t, size_t>> columns = {
        {'O', {54, 6}}, {'B', {60, 6}}, {'X', {30, 8}}, {'Y', {38, 8}}, {'Z', {46, 8}}};
    double value = 0.0;
    const auto& column = columns.at(field);
    if (!read_pdb_number(line, column.first, column.second, value)) {
        return false;
    }
    matches = requestedValue != 0.0 ? value == requestedValue : value != 0.0;
    return true;
}

bool read_pdb_position(const std::string& line, cvm::atom_pos& position)
{
    return read_pdb_number(line, 30, 8, position.x) && read_pdb_number(line, 38, 8, position.y) &&
           read_pdb_number(line, 46, 8, position.z);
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

std::string lowercase_token(std::string token)
{
    std::transform(token.begin(), token.end(), token.begin(), [](unsigned char ch) {
        return static_cast<char>(std::tolower(ch));
    });
    return token;
}

bool token_equals(const std::string& token, const std::string& keyword)
{
    return lowercase_token(token) == lowercase_token(keyword);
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
        token.push_back(static_cast<char>(ch));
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
        if (!token_equals(tokens[index], keyword) || tokens[index + 1] != "{") {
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
        if (token_equals(tokens[index], key)) {
            return token_equals(tokens[index + 1], "on") || token_equals(tokens[index + 1], "yes") ||
                   token_equals(tokens[index + 1], "true") || tokens[index + 1] == "1";
        }
    }
    return false;
}

std::string token_value_after(const std::vector<std::string>& tokens, const std::string& key)
{
    for (size_t index = 0; index + 1 < tokens.size(); ++index) {
        if (token_equals(tokens[index], key) && tokens[index + 1] != "{") {
            return tokens[index + 1];
        }
    }
    return {};
}

bool contains_token(const std::vector<std::string>& tokens, const std::string& value)
{
    return std::find_if(tokens.begin(), tokens.end(), [&](const std::string& token) {
        return token_equals(token, value);
    }) != tokens.end();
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
        if (!token_equals(tokens[index], "colvars")) {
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
               abfKeys.find(lowercase_token(tokens[cursor])) == abfKeys.end()) {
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
    int colvarIndex = 1;

    for (const auto& block : top_level_blocks(tokens, "colvar")) {
        std::string name = token_value_after(block, "name");
        if (name.empty()) {
            name = "colvar" + std::to_string(colvarIndex);
        }
        ++colvarIndex;

        const bool extended = token_value_is_on(block, "extendedlagrangian");
        const bool external = contains_token(block, "alchlambda") ||
            contains_token(block, "temperaturescaling") || contains_token(block, "externalparameter");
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

bool is_monte_carlo_barostat(const Force& force)
{
    return dynamic_cast<const MonteCarloBarostat*>(&force) != nullptr ||
           dynamic_cast<const MonteCarloAnisotropicBarostat*>(&force) != nullptr ||
           dynamic_cast<const MonteCarloFlexibleBarostat*>(&force) != nullptr ||
           dynamic_cast<const MonteCarloMembraneBarostat*>(&force) != nullptr;
}

/// Is this one of the variables "f" or "f0" to "f31" of a CustomIntegrator? Gives the force groups that it includes
bool parse_force_variable(const std::string& token, int allGroups, int& groups)
{
    if (token.empty() || token[0] != 'f' || token.size() > 3 ||
        !std::all_of(token.begin() + 1, token.end(), [](unsigned char c) { return std::isdigit(c); })) {
        return false;
    }
    groups = token.size() == 1 ? allGroups : 1 << std::stoi(token.substr(1));
    return true;
}

/// Force groups used by an expression of a CustomIntegrator, one bit mask per force variable
std::vector<int> force_groups_in_expression(const std::string& expression, int allGroups)
{
    std::vector<int> result;
    std::string token;
    for (const char c : expression + " ") {
        if (std::isalnum(static_cast<unsigned char>(c)) || c == '_') {
            token.push_back(c);
            continue;
        }
        int groups = 0;
        if (parse_force_variable(token, allGroups, groups)) {
            result.push_back(groups);
        }
        token.clear();
    }
    return result;
}

/// Does the integrator include Monte Carlo moves and mark its steps? Built-in integrators always do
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

/// When does an integrator evaluate the force group of Colvars within a step?
struct StepEvaluations {
    /// Forces at the initial positions are used, but OpenMM may reuse those of the previous step
    bool atStart = true;
    /// Evaluations at other positions are used too
    bool afterMoves = false;
    /// The last forces computed in a step are those of this group, at the final positions. All platforms
    /// reuse them in the next step, which will not evaluate them again.
    bool endsStep = false;
    /// Number of evaluations after the first move of the particles, up to the first one at the final positions
    int numToEnd = 0;
};

StepEvaluations analyze_step_evaluations(const Integrator& integrator, int colvarsGroup)
{
    StepEvaluations result;
    const auto* custom = dynamic_cast<const CustomIntegrator*>(&integrator);
    if (custom == nullptr) {
        return result;
    }
    int moves = 0;
    // Number of moves before each distinct evaluation, and its groups
    std::vector<std::pair<int, int>> evaluations;
    for (int i = 0; i < custom->getNumComputations(); ++i) {
        CustomIntegrator::ComputationType type;
        std::string variable, expression;
        custom->getComputationStep(i, type, variable, expression);
        if (type == CustomIntegrator::ComputePerDof || type == CustomIntegrator::ComputeSum) {
            for (const int groups : force_groups_in_expression(expression, custom->getIntegrationForceGroups())) {
                const auto evaluation = std::make_pair(moves, groups);
                if (std::find(evaluations.begin(), evaluations.end(), evaluation) == evaluations.end()) {
                    evaluations.push_back(evaluation);
                }
            }
        }
        if ((type == CustomIntegrator::ComputePerDof && variable == "x") ||
            type == CustomIntegrator::ConstrainPositions) {
            ++moves;
        }
    }
    result.atStart = false;
    int numAfterMoves = 0;
    for (const auto& evaluation : evaluations) {
        if ((evaluation.second & (1 << colvarsGroup)) == 0) {
            continue;
        }
        if (evaluation.first == 0) {
            result.atStart = true;
            continue;
        }
        result.afterMoves = true;
        ++numAfterMoves;
        if (evaluation.first == moves && result.numToEnd == 0) {
            result.numToEnd = numAfterMoves;
        }
    }
    result.endsStep = result.atStart && result.numToEnd > 0 &&
        (evaluations.back().second & (1 << colvarsGroup)) != 0;
    return result;
}

const Integrator& current_integrator(const Integrator& integrator)
{
    const Integrator* current = &integrator;
    while (const auto* compound = dynamic_cast<const CompoundIntegrator*>(current)) {
        current = &compound->getIntegrator(compound->getCurrentIntegrator());
    }
    return *current;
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

colvarproxy_openmm::colvarproxy_openmm(const ColvarsForce& owner, ContextImpl& context)
    : owner_(owner),
      system_(context.getSystem()),
      currentContext_(&context),
      biasEnergy_(0.0),
      isInitialized_(false),
      autoPbcResolved_(false),
      cachedAutoPbc_(false),
      reportedRepeatedExtendedCoordinate_(false),
      totalForcesSameStep_(true),
      stepMappingInitialized_(false),
      openmmInitialStep_(0),
      colvarsInitialStep_(0),
      lastIntegrationTimestepFs_(-1.0),
      gaussianRngState_(make_random_seed(owner_.getRandomSeed())),
      gaussianRngHasSpare_(false),
      gaussianRngSpare_(0.0),
      scalingIntegrator_(dynamic_cast<TemperatureScalingIntegrator*>(&context.getIntegrator()))
{
    if (scalingIntegrator_ != nullptr) {
        initialTemperatureScaling_ = scalingIntegrator_->getInitialFactor();
    }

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

    initializeCharges();
    initializeColvars();
    initializeParameterDerivatives(context);
    readDerivatives_ = [&context](std::map<std::string, double>& derivatives) {
        context.getEnergyParameterDerivatives(derivatives);
    };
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

void colvarproxy_openmm::initializeCharges()
{
    const int numParticles = system_.getNumParticles();
    owner_.validateParticleCharges(numParticles);

    std::vector<const NonbondedForce*> nonbondedForces;
    std::vector<const AlchemicalPMEForce*> alchemicalForces;
    for (int i = 0; i < system_.getNumForces(); ++i) {
        if (const auto* nonbonded = dynamic_cast<const NonbondedForce*>(&system_.getForce(i))) {
            nonbondedForces.push_back(nonbonded);
        } else if (const auto* alchemical = dynamic_cast<const AlchemicalPMEForce*>(&system_.getForce(i))) {
            alchemicalForces.push_back(alchemical);
        }
    }

    charges_.assign(numParticles, 0.0);
    std::vector<bool> found(numParticles, false);
    const auto addCharge = [&](int particle, double charge) {
        if (found[particle] && charge != charges_[particle]) {
            unknownCharges_[particle] = "has different charges in several forces";
        }
        found[particle] = true;
        charges_[particle] = charge;
    };
    double charge = 0.0, otherCharge = 0.0, sigma = 0.0, epsilon = 0.0;
    if (!alchemicalForces.empty()) {
        // This force replaces the electrostatics of NonbondedForce, where openmm_fep sets charges to zero
        for (const AlchemicalPMEForce* force : alchemicalForces) {
            for (int i = 0; i < std::min(force->getNumParticles(), numParticles); ++i) {
                double otherSigma = 0.0, otherEpsilon = 0.0;
                force->getParticleParameters(i, charge, otherCharge, sigma, otherSigma, epsilon, otherEpsilon);
                addCharge(i, charge);
                if (charge != otherCharge) {
                    unknownCharges_[i] = "has a charge that depends on " + force->getLambdaParameterName();
                }
            }
        }
    } else {
        for (const NonbondedForce* force : nonbondedForces) {
            for (int i = 0; i < std::min(force->getNumParticles(), numParticles); ++i) {
                force->getParticleParameters(i, charge, sigma, epsilon);
                addCharge(i, charge);
            }
            for (int i = 0; i < force->getNumParticleParameterOffsets(); ++i) {
                std::string parameter;
                int particle = 0;
                force->getParticleParameterOffset(i, parameter, particle, charge, sigma, epsilon);
                if (charge != 0.0) {
                    unknownCharges_[particle] = "has a charge that depends on " + parameter;
                }
            }
        }
    }

    for (int i = 0; i < numParticles; ++i) {
        if (owner_.hasParticleCharge(i)) {
            charges_[i] = owner_.getParticleCharge(i);
            unknownCharges_.erase(i);
        } else if (!found[i]) {
            unknownCharges_[i] = "has no charge, because the System contains no NonbondedForce";
        }
    }
    updated_masses_ = updated_charges_ = true;
}

int colvarproxy_openmm::checkCharges()
{
    if (unknownCharges_.empty()) {
        return COLVARS_OK;
    }
    for (const colvar* cv : *cvmodule->variables()) {
        for (const auto& component : cv->get_cvcs()) {
            // Includes the groups of components used by this one, e.g. in linearCombination
            for (const colvardeps* child : component->get_children()) {
                const auto* group = dynamic_cast<const cvm::atom_group*>(child);
                if (group == nullptr || !group->is_enabled(colvardeps::f_ag_charges)) {
                    continue;
                }
                for (const int atomId : group->ids()) {
                    const auto unknown = unknownCharges_.find(atomId);
                    if (unknown != unknownCharges_.end()) {
                        return cvmodule->error("Error: variable \"" + cv->name + "\" uses the charges of its atoms, but atom number " +
                                                   std::to_string(atomId + 1) + " " + unknown->second +
                                                   ". Set charges with ColvarsForce.setParticleCharges().\n",
                                               COLVARS_INPUT_ERROR);
                    }
                }
            }
        }
    }
    return COLVARS_OK;
}

void colvarproxy_openmm::initializeColvars()
{
    // Stop at the first operation that fails: the next ones could only report its consequences
    throwOnError(set_unit_system(owner_.getUnitSystem(), false));
    throwOnError(set_target_temperature(owner_.getTargetTemperature()));
    throwOnError(parse_module_config());
    throwOnError(checkCharges());
    throwOnError(setup());
    throwOnError(cvmodule->setup_input());
    throwOnError(cvmodule->setup_output());
    isInitialized_ = true;
}

void colvarproxy_openmm::throwOnError(int errorCode)
{
    if (errorCode != COLVARS_OK || cvmodule->get_error() != COLVARS_OK) {
        throw OpenMMException(format_colvars_error(get_error_msgs()));
    }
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
    atoms_masses[proxyIndex] = system_.getParticleMass(atomId);
    atoms_charges[proxyIndex] = charges_[atomId];

    return proxyIndex;
}

void colvarproxy_openmm::clear_atom(int index)
{
    colvarproxy::clear_atom(index);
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
    // Colvars must return normally after an error: throwOnError() raises the exception afterwards
    add_error_msg(message);
    if (!parameterHint_.empty()) {
        add_error_msg(parameterHint_);
        parameterHint_.clear();
    }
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

namespace {

/// Values given by request_engine_external_param(); 0 is the main alchemical lambda in the base class
enum ExternalParameterId { openmm_context_parameter = 1, openmm_temperature_scaling = 2 };

/// How the energy of a force depends on a Context parameter
enum class ParameterUse { None, WithDerivative, WithoutDerivative, Unknown };

template <class ForceType>
bool defines_parameter(const ForceType& force, const std::string& name)
{
    for (int i = 0; i < force.getNumGlobalParameters(); ++i) {
        if (force.getGlobalParameterName(i) == name) {
            return true;
        }
    }
    return false;
}

template <class ForceType>
bool find_use(const Force& force, const std::string& name, ParameterUse& use)
{
    const auto* typed = dynamic_cast<const ForceType*>(&force);
    if (typed == nullptr) {
        return false;
    }
    use = ParameterUse::None;
    if (defines_parameter(*typed, name)) {
        use = ParameterUse::WithoutDerivative;
        for (int i = 0; i < typed->getNumEnergyParameterDerivatives(); ++i) {
            if (typed->getEnergyParameterDerivativeName(i) == name) {
                use = ParameterUse::WithDerivative;
            }
        }
    }
    return true;
}

/// Same, for forces that never provide a derivative
template <class ForceType>
bool find_use_without_derivative(const Force& force, const std::string& name, ParameterUse& use)
{
    const auto* typed = dynamic_cast<const ForceType*>(&force);
    if (typed == nullptr) {
        return false;
    }
    use = defines_parameter(*typed, name) ? ParameterUse::WithoutDerivative : ParameterUse::None;
    return true;
}

ParameterUse parameter_use(const Force& force, const std::string& name)
{
    ParameterUse use = ParameterUse::Unknown;
    if (const auto* cv = dynamic_cast<const CustomCVForce*>(&force)) {
        // Its variables are forces, which may use the same parameter: the derivative includes their
        // contributions if they provide them
        find_use<CustomCVForce>(force, name, use);
        const bool hasDerivative = use == ParameterUse::WithDerivative;
        for (int i = 0; i < cv->getNumCollectiveVariables(); ++i) {
            const ParameterUse inner = parameter_use(cv->getCollectiveVariable(i), name);
            if (inner == ParameterUse::WithoutDerivative ||
                (inner == ParameterUse::WithDerivative && !hasDerivative)) {
                return ParameterUse::WithoutDerivative;
            }
        }
        return use;
    }
    if (const auto* alchemical = dynamic_cast<const AlchemicalPMEForce*>(&force)) {
        return alchemical->getLambdaParameterName() == name ? ParameterUse::WithDerivative : ParameterUse::None;
    }
    if (is_monte_carlo_barostat(force) || dynamic_cast<const AndersenThermostat*>(&force) != nullptr) {
        // Their parameters (e.g. pressure) are not in the potential energy
        return ParameterUse::None;
    }
    if (find_use<CustomNonbondedForce>(force, name, use) || find_use<CustomBondForce>(force, name, use) ||
        find_use<CustomAngleForce>(force, name, use) || find_use<CustomTorsionForce>(force, name, use) ||
        find_use<CustomCompoundBondForce>(force, name, use) ||
        find_use<CustomCentroidBondForce>(force, name, use) || find_use<CustomGBForce>(force, name, use) ||
        find_use_without_derivative<NonbondedForce>(force, name, use) ||
        find_use_without_derivative<CustomExternalForce>(force, name, use) ||
        find_use_without_derivative<CustomHbondForce>(force, name, use) ||
        find_use_without_derivative<CustomManyParticleForce>(force, name, use)) {
        return use;
    }
    return ParameterUse::Unknown;
}

/// Does this integrator restore the parameter values of the start of the step, or compute its own?
bool overwrites_parameters(const Integrator& integrator, const std::string& platform)
{
    if (const auto* compound = dynamic_cast<const CompoundIntegrator*>(&integrator)) {
        for (int i = 0; i < compound->getNumIntegrators(); ++i) {
            const Integrator& child = compound->getIntegrator(i);
            // Inside a CompoundIntegrator, TemperatureScalingIntegrator is only a CustomIntegrator
            if (dynamic_cast<const TemperatureScalingIntegrator*>(&child) != nullptr ||
                overwrites_parameters(child, platform)) {
                return true;
            }
        }
        return false;
    }
    const auto* custom = dynamic_cast<const CustomIntegrator*>(&integrator);
    if (custom == nullptr || dynamic_cast<const TemperatureScalingIntegrator*>(&integrator) != nullptr) {
        return false;
    }
    if (platform == "Reference" || platform == "CPU") {
        return true;
    }
    // GPU platforms only do so if the integrator computes any parameter
    std::set<std::string> variables = {"dt"};
    for (int i = 0; i < custom->getNumGlobalVariables(); ++i) {
        variables.insert(custom->getGlobalVariableName(i));
    }
    for (int i = 0; i < custom->getNumComputations(); ++i) {
        CustomIntegrator::ComputationType type;
        std::string variable, expression;
        custom->getComputationStep(i, type, variable, expression);
        if (type == CustomIntegrator::ComputeGlobal && variables.count(variable) == 0) {
            return true;
        }
    }
    return false;
}

} // namespace

std::vector<std::string> colvarproxy_openmm::get_available_external_params() const
{
    std::vector<std::string> names;
    if (currentContext_ != nullptr) {
        for (const auto& parameter : currentContext_->getParameters()) {
            if (parameter.first != TemperatureScalingIntegrator::factorName() &&
                parameter.first != TemperatureScalingIntegrator::derivativeName()) {
                names.push_back(parameter.first);
            }
        }
    }
    if (scalingIntegrator_ != nullptr) {
        names.push_back(TemperatureScalingIntegrator::factorName());
    }
    return names;
}

int colvarproxy_openmm::request_engine_external_param(std::string const& name, std::string* canonical_name,
                                                      int* engine_id, bool query_only)
{
    parameterHint_.clear();
    if (name == TemperatureScalingIntegrator::factorName()) {
        if (scalingIntegrator_ != nullptr) {
            *canonical_name = name;
            *engine_id = openmm_temperature_scaling;
            return COLVARS_OK;
        }
        parameterHint_ = "It requires a TemperatureScalingIntegrator.\n";
    } else if (name != TemperatureScalingIntegrator::derivativeName() && currentContext_ != nullptr &&
               currentContext_->getParameters().count(name) > 0) {
        *canonical_name = name;
        *engine_id = name == "alchLambda" ? static_cast<int>(external_param_alch_lambda) :
            static_cast<int>(openmm_context_parameter);
        return COLVARS_OK;
    } else {
        parameterHint_ = "It must be a global parameter of a Force added to the System before ColvarsForce.\n";
    }
    if (query_only) {
        return COLVARS_INPUT_ERROR;
    }
    return cvmodule->error("Error: the parameter \"" + name + "\" is not available.\n", COLVARS_INPUT_ERROR);
}

int colvarproxy_openmm::get_external_param_value(int index, cvm::real* value)
{
    if (external_params_ids[index] == openmm_temperature_scaling) {
        *value = temperatureScaling();
    } else {
        *value = currentContext_->getParameter(external_params_names[index]);
    }
    return COLVARS_OK;
}

int colvarproxy_openmm::get_external_param_boundaries(int index, cvm::real* lower, cvm::real* upper)
{
    if (external_params_ids[index] == external_param_alch_lambda) {
        *lower = 0.0;
        *upper = 1.0;
        return COLVARS_OK;
    }
    return COLVARS_NOT_IMPLEMENTED; // Defined by the user in the colvar
}

int colvarproxy_openmm::request_driven_external_param(int index, int freq)
{
    if (freq != 1) {
        return cvmodule->error("Error: the parameter \"" + external_params_names[index] +
                               "\" requires timeStepFactor 1.\n", COLVARS_NOT_IMPLEMENTED);
    }
    // Also called for parameters that are only followed: see initializeParameterDerivatives()
    return COLVARS_OK;
}

int colvarproxy_openmm::send_external_param_value(int index, cvm::real value)
{
    const std::string& name = external_params_names[index];
    const bool scalesTemperature = external_params_ids[index] == openmm_temperature_scaling;
    if (scalesTemperature && !(value > 0.0)) {
        return cvmodule->error("Error: temperatureScaling must be positive.\n", COLVARS_ERROR);
    }
    if (!isInitialized_) {
        // Restarting: the parameter of ColvarsForce itself is not in the Context yet
        if (scalesTemperature) {
            initialTemperatureScaling_ = value;
        } else {
            currentContext_->setParameter(name, value);
        }
        return COLVARS_OK;
    }
    if (!writesParameters()) {
        return COLVARS_OK;
    }
    if (scalingIntegrator_ != nullptr) {
        scalingIntegrator_->setParameterAfterStep(name, value);
    } else {
        currentContext_->setParameter(name, value);
    }
    return COLVARS_OK;
}

int colvarproxy_openmm::get_external_param_dE(int index, cvm::real* dE)
{
    if (external_params_ids[index] == openmm_temperature_scaling) {
        // The energy is U/alpha, and the integrator gives its derivative
        *dE = currentContext_->getParameter(TemperatureScalingIntegrator::derivativeName());
        return COLVARS_OK;
    }
    // Zero if not needed by this configuration, or in a trial evaluation
    const auto found = derivatives_.find(external_params_names[index]);
    *dE = found == derivatives_.end() ? 0.0 : found->second / temperatureScaling();
    return COLVARS_OK;
}

double colvarproxy_openmm::temperatureScaling() const
{
    if (scalingIntegrator_ == nullptr) {
        return 1.0;
    }
    return isInitialized_ ? currentContext_->getParameter(TemperatureScalingIntegrator::factorName()) :
        initialTemperatureScaling_;
}

std::map<std::string, double> colvarproxy_openmm::defaultParameters() const
{
    if (scalingIntegrator_ == nullptr) {
        return {};
    }
    return {{TemperatureScalingIntegrator::factorName(), initialTemperatureScaling_},
            {TemperatureScalingIntegrator::derivativeName(), 0.0}};
}

void colvarproxy_openmm::validateDrivenParameter(ContextImpl& context, const std::string& name) const
{
    const std::string platform = context.getPlatform().getName();
    if (overwrites_parameters(context.getIntegrator(), platform)) {
        throw OpenMMException("Colvars cannot drive the parameter \"" + name + "\" with this CustomIntegrator (e.g. "
                              "MTSIntegrator): on platform " + platform + ", it overwrites the values set during a "
                              "step. Use a standard integrator or TemperatureScalingIntegrator.");
    }
}

void colvarproxy_openmm::initializeParameterDerivatives(ContextImpl& context)
{
    for (const colvar* cv : *cvmodule->variables()) {
        const bool extended = cv->is_enabled(colvardeps::f_cv_extended_Lagrangian);
        for (const auto& component : cv->get_cvcs()) {
            std::string name;
            if (const auto* parameter = dynamic_cast<const colvar::external_parameter*>(component.get())) {
                name = parameter->get_param_name();
                if (extended) {
                    validateDrivenParameter(context, name);
                } else if (!component->is_enabled(colvardeps::f_cvc_inv_gradient)) {
                    continue; // Only follows the value
                }
            } else if (const auto* force = dynamic_cast<const colvar::alch_Flambda*>(component.get())) {
                name = force->get_param_name();
            } else {
                continue;
            }
            if (name != TemperatureScalingIntegrator::factorName()) {
                derivativeNames_.insert(name);
            }
        }
    }

    for (const std::string& name : derivativeNames_) {
        const std::string needed = "Colvars needs the energy derivative with respect to the parameter \"" + name + "\"";
        bool found = false;
        bool afterOwner = false;
        for (int i = 0; i < system_.getNumForces(); ++i) {
            const Force& force = system_.getForce(i);
            if (&force == &owner_) {
                afterOwner = true;
                continue;
            }
            ParameterUse use = parameter_use(force, name);
            if (use == ParameterUse::Unknown && !afterOwner &&
                context.getForceImpls()[i]->getDefaultParameters().count(name) > 0) {
                cvmodule->log("Warning: assuming that " + force.getName() +
                              " provides its energy derivative with respect to " + name + ".\n");
                use = ParameterUse::WithDerivative;
            }
            if (use == ParameterUse::WithoutDerivative) {
                throw OpenMMException(needed + ", but " + force.getName() + " depends on it without providing the "
                                      "derivative. Custom forces need addEnergyParameterDerivative(\"" + name + "\"); "
                                      "NonbondedForce cannot provide it.");
            }
            if (use == ParameterUse::WithDerivative) {
                if (afterOwner) {
                    throw OpenMMException(needed + ": " + force.getName() + ", which depends on it, must be added "
                                          "to the System before ColvarsForce.");
                }
                found = true;
            }
        }
        if (!found) {
            throw OpenMMException(needed + ", but no Force provides it.");
        }
    }
}

void colvarproxy_openmm::updateParameterDerivatives()
{
    derivatives_.clear();
    if (derivativeNames_.empty() || cvmodule->trial_evaluation()) {
        return;
    }
    // OpenMM resets the derivatives in each evaluation: add those of the other force groups
    std::map<std::string, double> current;
    readDerivatives_(current);
    for (const std::string& name : derivativeNames_) {
        double sum = current.count(name) ? current.at(name) : 0.0;
        for (const GroupForces* saved : missingGroupForces_) {
            const auto found = saved->derivatives.find(name);
            if (found != saved->derivatives.end()) {
                sum += found->second;
            }
        }
        derivatives_[name] = sum;
    }
}

int colvarproxy_openmm::load_atoms_pdb(char const* filename,
                                      cvm::atom_group& atoms,
                                      std::string const& pdbField,
                                      double pdbFieldValue)
{
    const char field = normalized_pdb_field(pdbField);
    if (!is_pdb_selector_field(field)) {
        return cvmodule->error("Error: selecting atoms from a PDB file requires one of the fields O, B, X, Y or Z.\n",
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
        bool useThisAtom = false;
        if (!match_pdb_field(line, field, pdbFieldValue, useThisAtom)) {
            return cvmodule->error("Error: cannot read field " + std::string(1, field) + " of atom number " +
                                       std::to_string(pdbAtomIndex + 1) + " in PDB file \"" + filenameString + "\".\n",
                                   COLVARS_INPUT_ERROR);
        }
        if (useThisAtom) {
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
    if (sortedIds.empty() && field != '\0' && !is_pdb_selector_field(field)) {
        return cvmodule->error("Error: the PDB field must be one of O, B, X, Y or Z.\n", COLVARS_INPUT_ERROR);
    }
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

        bool useThisAtom = true;
        bool valid = true;
        if (sortedIds.empty()) {
            valid = field == '\0' || match_pdb_field(line, field, pdbFieldValue, useThisAtom);
        } else {
            useThisAtom = nextSortedId < sortedIds.size() && sortedIds[nextSortedId] == pdbAtomIndex;
            if (useThisAtom) {
                ++nextSortedId;
            }
        }

        cvm::atom_pos pos;
        if (valid && useThisAtom) {
            valid = read_pdb_position(line, pos);
        }
        if (!valid) {
            return cvmodule->error("Error: cannot read atom number " + std::to_string(pdbAtomIndex + 1) +
                                       " in PDB file \"" + filenameString + "\".\n",
                                   COLVARS_INPUT_ERROR);
        }
        if (useThisAtom) {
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
    updateParameterDerivatives();
    updateTotalForces(context, positions, forceSnapshot);

    auto& appliedForces = *(modify_atom_applied_forces());
    std::fill(appliedForces.begin(), appliedForces.end(), cvm::rvector(0.0, 0.0, 0.0));
    return cvmodule->get_error();
}

void colvarproxy_openmm::initializeStepDetection(ContextImpl& context)
{
    if (!calls_update_context_state(context.getIntegrator())) {
        throw OpenMMException("Using Colvars with a CustomIntegrator requires the integrator to call "
                              "addUpdateContextState(), so that simulation steps can be told apart from "
                              "other force evaluations.");
    }
    validateBarostat();
    findPhysicalForceGroups(context);
    if (scalingIntegrator_ != nullptr &&
        (owner_.getForceGroup() != scalingIntegrator_->getColvarsForceGroup() ||
         (physicalGroups_ & ~(1 << scalingIntegrator_->getPhysicalForceGroup())) != 0)) {
        throw OpenMMException("TemperatureScalingIntegrator requires all physical forces in force group " +
                              std::to_string(scalingIntegrator_->getPhysicalForceGroup()) +
                              ", and ColvarsForce in group " +
                              std::to_string(scalingIntegrator_->getColvarsForceGroup()) + ".");
    }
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

namespace {

constexpr const char* incompleteStepMessage =
    "Colvars needs total forces (e.g. for ABF) or energy derivatives, but the integrator does not evaluate "
    "all force groups at the same positions as ColvarsForce in each step. With a multiple "
    "time step integrator, put ColvarsForce in the group evaluated least often. Groups that "
    "are not integrated can be excluded with setIntegrationForceGroups().";

} // namespace

bool colvarproxy_openmm::markStep(ContextImpl& context)
{
    if (stepMarked_ && missedTotalForces_) {
        throw OpenMMException(incompleteStepMessage);
    }
    const Integrator& integrator = current_integrator(context.getIntegrator());
    if (&integrator != analyzedIntegrator_) {
        const StepEvaluations evaluations = analyze_step_evaluations(integrator, owner_.getForceGroup());
        recordsEndOfStep_ = evaluations.endsStep;
        evaluationsToEnd_ = evaluations.numToEnd;
        checksStartPositions_ = evaluations.atStart && evaluations.afterMoves;
        analyzedIntegrator_ = &integrator;
    }
    if (checksStartPositions_) {
        context.getPositions(startPositions_);
    }
    if (recordsEndOfStep_ && lastRealStep_ == context.getOwner().getStepCount() &&
        1000.0 * integrator.getStepSize() != lastIntegrationTimestepFs_ &&
        cvmodule->num_variables_feature(colvardeps::f_cv_extended_Lagrangian) > 0) {
        throw OpenMMException("Cannot change the OpenMM step size with an extended-Lagrangian coordinate "
                              "and this integrator, which evaluates forces at the end of each step: the "
                              "coordinate was already integrated with the previous step size.");
    }
    stepMarked_ = true;
    missedTotalForces_ = false;
    evaluationsAfterMoves_ = 0;

    // Normally, a custom integrator either has recorded this step at the end of the previous one, or will
    // evaluate it now. But it may reuse forces from e.g. getState(), or particles may not have moved enough
    // to recognize the end of the previous step: then ask for an evaluation.
    return dynamic_cast<const CustomIntegrator*>(&integrator) != nullptr &&
        lastRealStep_ != context.getOwner().getStepCount() && (recordsEndOfStep_ || !checksStartPositions_);
}

bool colvarproxy_openmm::writesParameters() const
{
    // After finishRun(), the next run repeats the last step, and updates extended parameters again:
    // let it set them in the Context, unless the integrator has evaluated that step already
    return !finishing_ || recordsEndOfStep_;
}

bool colvarproxy_openmm::isSamePosition(ContextImpl& context, const std::vector<Vec3>& positions,
                                        const std::vector<Vec3>& reference) const
{
    if (reference.size() != positions.size()) {
        return false;
    }
    Vec3 a, b, c;
    context.getPeriodicBoxVectors(a, b, c);
    const double box = std::max({std::abs(a[0]), std::abs(b[1]), std::abs(c[2])});
    // Allow for rounding when a GPU platform reorders atoms between two evaluations
    constexpr double tolerance = 5.0e-7;
    for (size_t i = 0; i < positions.size(); ++i) {
        // Reference and CPU only update virtual sites at the end of a CustomIntegrator step
        if (system_.isVirtualSite(static_cast<int>(i))) {
            continue;
        }
        for (int k = 0; k < 3; ++k) {
            const double scale = 1.0 + std::max(box, std::abs(positions[i][k]));
            if (std::abs(reference[i][k] - positions[i][k]) > tolerance * scale) {
                return false;
            }
        }
    }
    return true;
}

bool colvarproxy_openmm::findRealStep(ContextImpl& context, const std::vector<Vec3>& positions,
                                      bool includeForces, bool hasTotalForces)
{
    const long long step = context.getOwner().getStepCount();
    evaluatedStep_ = step;
    if (!stepMarked_ || !includeForces) {
        return false;
    }
    const bool atStart = finishing_ || !checksStartPositions_ ||
        isSamePosition(context, positions, startPositions_);

    if (recordsEndOfStep_ && !finishing_) {
        if (atStart) {
            // Already computed at the end of the previous step, except at the start of a simulation
            return hasTotalForces && lastRealStep_ != step;
        }
        ++evaluationsAfterMoves_;
        if (evaluationsAfterMoves_ < evaluationsToEnd_) {
            return false;
        }
        // Final positions of this step, i.e. those of the next step number
        evaluatedStep_ = step + 1;
    } else if (!atStart) {
        // OpenMM has reused the forces from the end of the last step for this group, which is not the last one
        throw OpenMMException("The integrator does not evaluate ColvarsForce at the positions of each step. With a "
                              "multiple time step integrator, put ColvarsForce in the group evaluated least often.");
    }
    // Only one force evaluation is part of the trajectory: the first one, or if Colvars
    // needs total forces, the first one where those of all groups are known
    missedTotalForces_ = !hasTotalForces;
    if (hasTotalForces) {
        stepMarked_ = false;
    }
    return hasTotalForces;
}

bool colvarproxy_openmm::needsForcesOfGroups(int groups) const
{
    return needsAllForceGroups() && (physicalGroups_ & groups) != 0;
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
    saved->positions = positions;
    if (total_force_requested) {
        const auto& forces = completeForces(context, positions, forceSnapshot);
        saved->forces.clear();
        for (int atomIndex : atoms_ids) {
            saved->forces.push_back(forces.at(atomIndex));
        }
    } else {
        saved->forces.assign(atoms_ids.size(), Vec3());
    }
    if (!derivativeNames_.empty()) {
        saved->derivatives.clear();
        readDerivatives_(saved->derivatives);
    }
}

bool colvarproxy_openmm::findMissingGroupForces(ContextImpl& context, const std::vector<Vec3>& positions, int groups)
{
    missingGroupForces_.clear();
    int missing = physicalGroups_ & ~groups;
    for (const GroupForces& saved : savedGroupForces_) {
        if ((saved.groups & ~missing) == 0 && saved.forces.size() == atoms_ids.size() &&
            isSamePosition(context, positions, saved.positions)) {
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
    throwOnError(COLVARS_OK); // Do not write the results of a step that failed
    throwOnError(post_run());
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
            // ABF on two or more variables does not report its energy, but moves can still be accepted
            // correctly if all variables are extended (eABF). Acceptance depends only on the difference
            // between two energies computed by the barostat with the same extended coordinates, which trials do not change:
            // - the bias is a function of the extended coordinates only, so its unknown energy is the same
            //   before and after the move, and cancels out;
            // - the move changes only the energy of the springs that couple the variables to the extended
            //   coordinates, which is reported.
            // Without extended coordinates, or when bypassing them, the bias is a function of the atomic
            // coordinates: its energy changes in the move, and that change would be missing.
            // Note that the total energy reported for eABF still lacks the energy of the bias.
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
    // Errors are permanent: the state of Colvars is undefined after a step that failed
    throwOnError(COLVARS_OK);

    // A CompoundIntegrator can switch to an adaptive integrator between calls.
    const Integrator* integrator = &current_integrator(context.getIntegrator());
    if ((dynamic_cast<const VariableLangevinIntegrator*>(integrator) != nullptr ||
         dynamic_cast<const VariableVerletIntegrator*>(integrator) != nullptr) &&
        cvmodule->num_variables_feature(colvardeps::f_cv_extended_Lagrangian) > 0) {
        // These integrators determine the new step size only after computing forces.
        throw OpenMMException("Colvars extended-Lagrangian dynamics require a step size known "
                              "at force evaluation. OpenMM adaptive integrators are not supported.");
    }

    currentContext_ = &context;

    const bool hasTotalForces = !needsAllForceGroups() || findMissingGroupForces(context, positions, groups);
    const bool isRealStep = findRealStep(context, positions, includeForces, hasTotalForces);
    ScopedTrialEvaluation scope(cvmodule, !isRealStep);
    if (isRealStep) {
        // After finishRun(), the next run starts by repeating the last step, as in other MD engines
        b_simulation_continuing = evaluatedStep_ == lastRealStep_;
        lastRealStep_ = evaluatedStep_;
    }

    throwOnError(updateInput(context, positions, forceSnapshot));
    throwOnError(cvmodule->calc());
    return biasEnergy();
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

void colvarproxy_openmm::updateColvarsStep(ContextImpl& context)
{
    if (!stepMappingInitialized_) {
        const long long openmmStep = context.getOwner().getStepCount();
        openmmInitialStep_ = openmmStep;
        colvarsInitialStep_ = !owner_.getRestartInputPrefix().empty() || cvmodule->it_restart != 0 ?
            cvmodule->it_restart :
            static_cast<cvm::step_number>(openmmStep);
        stepMappingInitialized_ = !cvmodule->trial_evaluation();
    }
    cvmodule->it = colvarsInitialStep_ + static_cast<cvm::step_number>(evaluatedStep_ - openmmInitialStep_);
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

    // The physical forces that act on the atoms are divided by the temperature scaling factor
    const double scale = 1.0 / temperatureScaling();
    auto& totalForces = *(modify_atom_total_forces());
    for (size_t proxyIndex = 0; proxyIndex < atoms_ids.size(); ++proxyIndex) {
        Vec3 force = forces[atoms_ids[proxyIndex]];
        for (const GroupForces* saved : missingGroupForces_) {
            force += saved->forces[proxyIndex];
        }
        totalForces[proxyIndex] = cvm::rvector(
            scale * force[0],
            scale * force[1],
            scale * force[2]);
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
