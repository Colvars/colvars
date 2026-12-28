#ifndef COLVARPROXY_OPENMM_H
#define COLVARPROXY_OPENMM_H

#include "ColvarsForce.h"
#include "openmm/Vec3.h"

#include "colvarproxy.h"

#include <cstdint>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMM {
class ContextImpl;
class Integrator;
class ReferenceVirtualSites;
class System;
}

namespace ColvarsPlugin {
class TemperatureScalingIntegrator;
}

using OpenMM::ContextImpl;
using OpenMM::System;
using OpenMM::Vec3;
using ColvarsPlugin::ColvarsForce;

/// Colvars proxy implementation backed by an OpenMM Context.
///
/// The proxy owns no OpenMM objects. Context and position pointers are valid
/// only during the current computeForce() call.
class colvarproxy_openmm final : public colvarproxy {
public:
    colvarproxy_openmm(const ColvarsForce& owner, ContextImpl& context);
    ~colvarproxy_openmm() override;

    int setup() override;

    int init_atom(int atomNumber) override;
    void clear_atom(int index) override;
    int check_atom_id(int atomNumber) override;

    void request_total_force(bool yesno) override;
    bool total_forces_enabled() const override;
    bool total_forces_same_step() const override;

    int set_unit_system(std::string const& unitsIn, bool checkOnly) override;

    void add_energy(cvm::real energy) override;
    void log(std::string const& message) override;
    /// Record an error message, without throwing an exception
    void error(std::string const& message) override;
    cvm::real rand_gaussian() override;

    // Parameters controlled by the engine: the global parameters of the Context, under their own names
    std::vector<std::string> get_available_external_params() const override;
    int get_external_param_value(int index, cvm::real* value) override;
    int get_external_param_boundaries(int index, cvm::real* lower, cvm::real* upper) override;
    int request_driven_external_param(int index, int freq) override;
    int send_external_param_value(int index, cvm::real value) override;
    int get_external_param_dE(int index, cvm::real* dE) override;

    int load_atoms_pdb(char const* filename,
                       cvm::atom_group& atoms,
                       std::string const& pdbField,
                       double pdbFieldValue) override;
    int load_coords_pdb(char const* filename,
                        std::vector<cvm::atom_pos>& positions,
                        std::vector<int> const& sortedIds,
                        std::string const& pdbField,
                        double pdbFieldValue) override;

    int check_replicas_enabled() override;
    int replica_index() override;
    int num_replicas() override;
    void replica_comm_barrier() override;
    int replica_comm_recv(char* msgData, int bufferLength, int sourceReplica) override;
    int replica_comm_send(char* msgData, int messageLength, int destinationReplica) override;

    int run_force_callback() override;
    int run_colvar_callback(std::string const& name,
                            std::vector<const colvarvalue*> const& cvcs,
                            colvarvalue& value) override;
    int run_colvar_gradient_callback(std::string const& name,
                                     std::vector<const colvarvalue*> const& cvcs,
                                     std::vector<cvm::matrix2d<cvm::real>>& gradient) override;

    double calculate(ContextImpl& context, const std::vector<Vec3>& positions, bool includeForces, int groups,
                     const std::vector<Vec3>* forceSnapshot = nullptr);

    /// Check how the integrator reports steps, and whether trial energies are valid for a barostat
    void initializeStepDetection(ContextImpl& context);
    /// The integrator starts a step. Returns true if it must evaluate forces again at the current positions
    bool markStep(ContextImpl& context);

    /// Default values of the parameters that ColvarsForce defines, for TemperatureScalingIntegrator only
    std::map<std::string, double> defaultParameters() const;

    /// Does Colvars need the forces or energy derivatives of an evaluation of these groups, without its own?
    bool needsForcesOfGroups(int groups) const;
    /// Keep the forces of an evaluation that does not include Colvars, to add them to the total force
    void saveGroupForces(ContextImpl& context, const std::vector<Vec3>& positions, int groups,
                         const std::vector<Vec3>* forceSnapshot);

    /// Does Colvars use derivatives of the energy with respect to Context parameters?
    bool needsParameterDerivatives() const { return !derivativeNames_.empty(); }
    /// Replace ContextImpl::getEnergyParameterDerivatives() by a faster function
    void setDerivativeReader(std::function<void(std::map<std::string, double>&)> reader) { readDerivatives_ = reader; }

    /// Prepare for the evaluation that ends a run; returns false if it has been done already
    bool beginFinalEvaluation(ContextImpl& context);
    void endFinalEvaluation();
    void writeFinalOutput();
    bool redistributesVirtualSiteForces() const { return virtualSites_ != nullptr; }
    void addForcesToOpenMM(std::vector<Vec3>& forces) const;

    double biasEnergy() const;

protected:
    int request_engine_external_param(std::string const& name, std::string* canonical_name, int* engine_id,
                                      bool query_only) override;

private:
    int updateInput(ContextImpl& context, const std::vector<Vec3>& positions,
                    const std::vector<Vec3>* forceSnapshot);
    void validateBarostat() const;
    void findPhysicalForceGroups(ContextImpl& context);
    /// Find saved forces for the groups missing from this evaluation, at the same positions
    bool findMissingGroupForces(ContextImpl& context, const std::vector<Vec3>& positions, int groups);
    /// Compare positions, except those of virtual sites
    bool isSamePosition(ContextImpl& context, const std::vector<Vec3>& positions,
                        const std::vector<Vec3>& reference) const;
    /// Is this evaluation part of the trajectory? Also sets evaluatedStep_
    bool findRealStep(ContextImpl& context, const std::vector<Vec3>& positions, bool includeForces,
                      bool hasTotalForces);
    /// Should this evaluation set parameters driven by Colvars in the Context?
    bool writesParameters() const;
    const std::vector<Vec3>& completeForces(ContextImpl& context, const std::vector<Vec3>& positions,
                                            const std::vector<Vec3>* forceSnapshot);
    /// Find the charge of each particle, set by the user or read from the forces
    void initializeCharges();
    /// Check that the charges used by Colvars are known
    int checkCharges();
    void initializeColvars();
    /// Raise recorded errors as an exception; only to be used outside of calls to the Colvars library
    void throwOnError(int errorCode);
    void updateAtomIndexMap();
    void updatePbc(ContextImpl& context);
    bool shouldUsePbc(ContextImpl& context) const;
    bool resolveAutoPbcMode() const;
    void updateColvarsStep(ContextImpl& context);
    void updatePositions(const std::vector<Vec3>& positions);
    void updateTotalForces(ContextImpl& context, const std::vector<Vec3>& positions,
                           const std::vector<Vec3>* forceSnapshot);
    bool inferTotalForcesSameStep() const;
    void clearPreviousOpenMMForces(std::vector<Vec3>& forces) const;
    /// Find the energy derivatives needed by Colvars, and check that OpenMM can compute them
    void initializeParameterDerivatives(ContextImpl& context);
    /// Can OpenMM keep parameter values that are set during a step?
    void validateDrivenParameter(ContextImpl& context, const std::string& name) const;
    void updateParameterDerivatives();
    /// Factor that divides the forces and energies from OpenMM (1 without TemperatureScalingIntegrator)
    double temperatureScaling() const;
    /// Forces or energy derivatives of all force groups are needed at each step
    bool needsAllForceGroups() const { return total_force_requested || !derivativeNames_.empty(); }

    const ColvarsForce& owner_;
    const System& system_;
    std::vector<double> charges_;
    /// Explanation for each particle whose charge is not known
    std::map<int, std::string> unknownCharges_;
    ContextImpl* currentContext_;
    double biasEnergy_;
    bool isInitialized_;
    mutable bool autoPbcResolved_;
    mutable bool cachedAutoPbc_;
    bool reportedRepeatedExtendedCoordinate_;
    bool totalForcesSameStep_;
    bool stepMappingInitialized_;
    /// Has a step started, whose evaluation by Colvars is still to come?
    bool stepMarked_ = false;
    /// Integrator that the following values are for (a CompoundIntegrator may switch)
    const OpenMM::Integrator* analyzedIntegrator_ = nullptr;
    /// The integrator (e.g. MTSIntegrator) evaluates Colvars at the end of each step, and reuses
    /// these forces at the start of the next one: that evaluation belongs to the next step number
    bool recordsEndOfStep_ = false;
    /// Number of evaluations after the first move of particles in a step, until its final positions
    int evaluationsToEnd_ = 0;
    int evaluationsAfterMoves_ = 0;
    /// Is there a need to tell evaluations at the initial positions of a step from later ones?
    bool checksStartPositions_ = false;
    std::vector<Vec3> startPositions_;
    bool finishing_ = false;
    /// Was the last marked step without forces from all groups?
    bool missedTotalForces_ = false;
    long long lastRealStep_ = -1;
    /// OpenMM step count of the positions in the current evaluation
    long long evaluatedStep_ = 0;

    struct GroupForces {
        int groups;
        std::vector<Vec3> positions;
        /// Forces on the atoms requested by Colvars, in the same order
        std::vector<Vec3> forces;
        std::map<std::string, double> derivatives;
    };
    /// Bit mask of the groups that contribute to the total force
    int physicalGroups_ = 0;
    std::vector<GroupForces> savedGroupForces_;
    std::vector<const GroupForces*> missingGroupForces_;
    long long openmmInitialStep_;
    cvm::step_number colvarsInitialStep_;
    Vec3 lastPbcA_;
    Vec3 lastPbcB_;
    Vec3 lastPbcC_;
    double lastIntegrationTimestepFs_;
    mutable std::vector<int> previousForceAtoms_;
    std::vector<Vec3> systemForceBuffer_;
    std::unique_ptr<OpenMM::ReferenceVirtualSites> virtualSites_;
    std::uint64_t gaussianRngState_;
    bool gaussianRngHasSpare_;
    cvm::real gaussianRngSpare_;
    ColvarsPlugin::TemperatureScalingIntegrator* scalingIntegrator_;
    /// Value of the factor when the Context is created
    double initialTemperatureScaling_ = 1.0;
    /// Parameters whose energy derivatives are needed
    std::set<std::string> derivativeNames_;
    std::map<std::string, double> derivatives_;
    std::function<void(std::map<std::string, double>&)> readDerivatives_;
    /// Added to the next error message
    std::string parameterHint_;
};

#endif
