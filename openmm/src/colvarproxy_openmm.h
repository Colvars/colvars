#ifndef COLVARPROXY_OPENMM_H
#define COLVARPROXY_OPENMM_H

#include "ColvarsForce.h"
#include "openmm/Vec3.h"

#include "colvarproxy.h"

#include <memory>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace OpenMM {
class ContextImpl;
class ReferenceVirtualSites;
class System;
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
    colvarproxy_openmm(const ColvarsForce& owner, const System& system);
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
    void error(std::string const& message) override;
    cvm::real rand_gaussian() override;

    int get_alch_lambda(cvm::real* lambda) override;
    int send_alch_lambda() override;
    int request_alch_energy_freq(int freq) override;
    int get_dE_dlambda(cvm::real* dEdLambda) override;

#ifdef OPENMM_COLVARS_HAS_TABF_ALPHA
    int get_tabf_alpha(cvm::real* alpha) override;
#ifdef OPENMM_COLVARS_HAS_TABF_ALPHA_BOUNDARIES
    int get_tabf_alpha_boundaries(cvm::real* lower, cvm::real* upper) override;
#endif
    int send_tabf_alpha() override;
    int request_tabf_energy_freq(int freq) override;
    int get_dE_dtabf_alpha(cvm::real* dEdAlpha) override;
#endif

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
    /// The next force evaluation is the one used by the integrator for the current step
    void markStep();

    /// Does ABF need forces that are not part of an evaluation of these force groups?
    bool needsOtherForceGroups(int groups) const;
    /// Keep the forces of an evaluation that does not include Colvars, to add them to the total force
    void saveGroupForces(ContextImpl& context, const std::vector<Vec3>& positions, int groups,
                         const std::vector<Vec3>* forceSnapshot);

    /// Prepare for the evaluation that ends a run; returns false if it has been done already
    bool beginFinalEvaluation(ContextImpl& context);
    void endFinalEvaluation();
    void writeFinalOutput();
    bool redistributesVirtualSiteForces() const { return virtualSites_ != nullptr; }
    void addForcesToOpenMM(std::vector<Vec3>& forces) const;

    double biasEnergy() const;

private:
    int updateInput(ContextImpl& context, const std::vector<Vec3>& positions,
                    const std::vector<Vec3>* forceSnapshot);
    void validateBarostat() const;
    void findPhysicalForceGroups(ContextImpl& context);
    /// Find saved forces for the groups missing from this evaluation, at the same positions
    bool findMissingGroupForces(const std::vector<Vec3>& positions, int groups);
    const std::vector<Vec3>& completeForces(ContextImpl& context, const std::vector<Vec3>& positions,
                                            const std::vector<Vec3>* forceSnapshot);
    void initializeColvars();
    void updateAtomIndexMap();
    void updatePbc(ContextImpl& context);
    bool shouldUsePbc(ContextImpl& context) const;
    bool resolveAutoPbcMode() const;
    bool buildCacheKey(ContextImpl& context,
                       const std::vector<Vec3>& positions,
                       long long& openmmStep,
                       bool& usesPbc,
                       Vec3& boxA,
                       Vec3& boxB,
                       Vec3& boxC,
                       double& lambdaValue,
                       double& tabfAlphaValue,
                       std::vector<Vec3>& requestedPositions) const;
    bool cacheMatches(long long openmmStep,
                      bool usesPbc,
                      const Vec3& boxA,
                      const Vec3& boxB,
                      const Vec3& boxC,
                      double lambdaValue,
                      double tabfAlphaValue,
                      const std::vector<Vec3>& requestedPositions) const;
    void storeCache(long long openmmStep,
                    bool usesPbc,
                    const Vec3& boxA,
                    const Vec3& boxB,
                    const Vec3& boxC,
                    double lambdaValue,
                    double tabfAlphaValue);
    void invalidateCache();
    void updateColvarsStep(ContextImpl& context);
    void updatePositions(const std::vector<Vec3>& positions);
    void updateTotalForces(ContextImpl& context, const std::vector<Vec3>& positions,
                           const std::vector<Vec3>* forceSnapshot);
    bool inferTotalForcesSameStep() const;
    void clearPreviousOpenMMForces(std::vector<Vec3>& forces) const;
    void captureLambdaDerivative(ContextImpl& context);
    double contextParameter(ContextImpl& context, const std::string& name, double defaultValue) const;
    void setContextParameter(ContextImpl& context, const std::string& name, double value) const;
    double integratorGlobal(ContextImpl& context, const std::string& name, double defaultValue) const;
    bool setIntegratorGlobal(ContextImpl& context, const std::string& name, double value) const;
    double tabfAlpha(ContextImpl& context) const;

    const ColvarsForce& owner_;
    const System& system_;
    ContextImpl* currentContext_;
    double biasEnergy_;
    bool isInitialized_;
    mutable bool autoPbcResolved_;
    mutable bool cachedAutoPbc_;
    bool reportedRepeatedExtendedCoordinate_;
    bool totalForcesSameStep_;
    bool stepMappingInitialized_;
    /// Does every integrator call updateContextState()? If not, all evaluations are real
    bool detectsSteps_ = false;
    bool stepMarked_ = false;
    bool finishing_ = false;
    /// Was the last marked step without forces from all groups?
    bool missedTotalForces_ = false;
    long long lastRealStep_ = -1;
    std::vector<Vec3> lastRealPositions_;

    struct GroupForces {
        int groups;
        std::vector<Vec3> positions;
        /// Forces on the atoms requested by Colvars, in the same order
        std::vector<Vec3> forces;
    };
    /// Bit mask of the groups that contribute to the total force
    int physicalGroups_ = 0;
    std::vector<GroupForces> savedGroupForces_;
    std::vector<const GroupForces*> missingGroupForces_;
    long long openmmInitialStep_;
    cvm::step_number colvarsInitialStep_;
    long long lastLambdaWritebackStep_;
    long long lastTabfAlphaWritebackStep_;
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
    bool currentLambdaDerivativeValid_;
    double currentLambdaDerivative_;
    bool tabfAlphaBoundariesValid_;
    cvm::real tabfAlphaLowerBoundary_;
    cvm::real tabfAlphaUpperBoundary_;

    bool cacheValid_;
    long long cachedOpenmmStep_;
    bool cachedUsesPbc_;
    Vec3 cachedPbcA_;
    Vec3 cachedPbcB_;
    Vec3 cachedPbcC_;
    double cachedLambdaValue_;
    double cachedTabfAlphaValue_;
    double cachedBiasEnergy_;
    std::vector<int> cachedAtomIds_;
    std::vector<Vec3> cachedRequestedPositions_;
    std::vector<cvm::rvector> cachedAppliedForces_;
};

#endif
