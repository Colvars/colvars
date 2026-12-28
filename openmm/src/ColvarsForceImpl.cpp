#include "ColvarsForceImpl.h"
#include "TemperatureScalingIntegrator.h"
#include "colvarproxy_openmm.h"

#include "openmm/CustomExternalForce.h"
#include "openmm/internal/ContextImpl.h"

#include <algorithm>
#include <cstdint>

#ifdef OPENMM_COLVARS_ENABLE_CUDA_KERNELS
#include "openmm/common/ComputeContext.h"
#include "openmm/common/ContextSelector.h"
#include "openmm/cuda/CudaContext.h"
#include "openmm/cuda/CudaIntegrationUtilities.h"
#include "openmm/cuda/CudaPlatform.h"
#endif

using namespace OpenMM;
using namespace ColvarsPlugin;

#ifdef OPENMM_COLVARS_ENABLE_CUDA_KERNELS
namespace {

const char* deferredColvarsForceSource = R"(
KERNEL void addForces(GLOBAL const real* RESTRICT forces,
                      GLOBAL mm_long* RESTRICT forceBuffers,
                      GLOBAL int* RESTRICT atomIndex) {
    for (int atom = GLOBAL_ID; atom < NUM_ATOMS; atom += GLOBAL_SIZE) {
        int index = atomIndex[atom];
        forceBuffers[atom] += (mm_long) (forces[3*index]*0x100000000);
        forceBuffers[atom+PADDED_NUM_ATOMS] +=
            (mm_long) (forces[3*index+1]*0x100000000);
        forceBuffers[atom+2*PADDED_NUM_ATOMS] +=
            (mm_long) (forces[3*index+2]*0x100000000);
    }
}
)";

// Follows the approach of CudaContext::reduceEnergy() in OpenMM (LGPL; copyright Stanford University and the Authors)
const char* derivativeSumSource = R"(
KERNEL void sumDerivatives(GLOBAL const mixed* RESTRICT buffer, GLOBAL mixed* RESTRICT sums,
                           int bufferSize, int numDerivatives) {
    LOCAL mixed local[GROUP_SIZE];
    for (int parameter = 0; parameter < numDerivatives; parameter++) {
        mixed sum = 0;
        for (int index = numDerivatives*GLOBAL_ID+parameter; index < bufferSize; index += numDerivatives*GLOBAL_SIZE)
            sum += buffer[index];
        local[LOCAL_ID] = sum;
        for (int i = 1; i < GROUP_SIZE; i *= 2) {
            SYNC_THREADS;
            if (LOCAL_ID%(i*2) == 0)
                local[LOCAL_ID] += local[LOCAL_ID+i];
        }
        if (LOCAL_ID == 0)
            sums[GROUP_ID*numDerivatives+parameter] = local[0];
        SYNC_THREADS;
    }
}
)";

/// Sums the energy derivatives that OpenMM accumulates for each thread. OpenMM's own function uses a single
/// group of threads, which takes most of the time of a step for small systems.
class CudaDerivativeReader {
public:
    explicit CudaDerivativeReader(CudaContext& context) : context_(context) {}

    void read(std::map<std::string, double>& derivatives)
    {
        const auto& names = context_.getEnergyParamDerivNames();
        const int numDerivatives = static_cast<int>(names.size());
        if (numDerivatives == 0) {
            return;
        }
        ContextSelector selector(context_);
        CudaArray& buffer = context_.getEnergyParamDerivBuffer();
        if (!sums_.isInitialized()) {
            sums_.initialize(context_, NumGroups * numDerivatives, buffer.getElementSize(), "colvarsDerivativeSums");
            std::map<std::string, std::string> defines;
            defines["GROUP_SIZE"] = std::to_string(GroupSize);
            kernel_ = context_.compileProgram(derivativeSumSource, defines)->createKernel("sumDerivatives");
            kernel_->addArg(buffer);
            kernel_->addArg(sums_);
            kernel_->addArg(static_cast<int>(buffer.getSize()));
            kernel_->addArg(numDerivatives);
        }
        kernel_->execute(NumGroups * GroupSize, GroupSize);
        derivatives = context_.getEnergyParamDerivWorkspace();
        if (buffer.getElementSize() == sizeof(double)) {
            add<double>(names, derivatives);
        } else {
            add<float>(names, derivatives);
        }
    }

private:
    static constexpr int NumGroups = 64;
    static constexpr int GroupSize = 256;

    template <class Real>
    void add(const std::vector<std::string>& names, std::map<std::string, double>& derivatives)
    {
        std::vector<Real> values(sums_.getSize());
        sums_.download(values);
        for (size_t i = 0; i < values.size(); ++i) {
            derivatives[names[i % names.size()]] += values[i];
        }
    }

    CudaContext& context_;
    CudaArray sums_;
    ComputeKernel kernel_;
};

// The native virtual-site kernel resolves the current force array at launch.
// Point it at a copy so the live buffer still receives its normal, single redistribution.
class ScopedCudaForceBufferSwap {
public:
    ScopedCudaForceBufferSwap(CudaArray& live, CudaArray& scratch) : live_(live), scratch_(scratch) {
        std::swap(live_.getDevicePointer(), scratch_.getDevicePointer());
    }
    ~ScopedCudaForceBufferSwap() {
        std::swap(live_.getDevicePointer(), scratch_.getDevicePointer());
    }
    ScopedCudaForceBufferSwap(const ScopedCudaForceBufferSwap&) = delete;
    ScopedCudaForceBufferSwap& operator=(const ScopedCudaForceBufferSwap&) = delete;

private:
    CudaArray& live_;
    CudaArray& scratch_;
};

class DeferredCudaColvarsComputation final : public ComputeContext::ForcePostComputation {
public:
    DeferredCudaColvarsComputation(ContextImpl& context,
                                   CudaContext& computeContext,
                                   ColvarsForceImpl& force,
                                   bool snapshotVirtualSiteForces)
        : context_(context),
          computeContext_(computeContext),
          cudaContext_(computeContext),
          force_(force),
          derivativeReader_(computeContext),
          snapshotVirtualSiteForces_(snapshotVirtualSiteForces),
          forceGroupFlag_(std::uint32_t{1} <<
                          static_cast<unsigned>(force.getOwner().getForceGroup()))
    {
        force_.getProxy().setDerivativeReader([this](std::map<std::string, double>& derivatives) {
            derivativeReader_.read(derivatives);
        });
        ContextSelector selector(computeContext_);
        const int numParticles = context_.getSystem().getNumParticles();
        const int paddedNumParticles = computeContext_.getPaddedNumAtoms();
        positions_.resize(numParticles);
        forces_.resize(numParticles);
        floatForces_.resize(3 * numParticles);
        const int elementSize =
            computeContext_.getUseDoublePrecision() ? sizeof(double) : sizeof(float);
        forceArray_.initialize(computeContext_,
                               3 * numParticles,
                               elementSize,
                               "deferredColvarsForces");
        std::map<std::string, std::string> defines;
        defines["NUM_ATOMS"] = computeContext_.intToString(numParticles);
        defines["PADDED_NUM_ATOMS"] =
            computeContext_.intToString(computeContext_.getPaddedNumAtoms());
        ComputeProgram program =
            computeContext_.compileProgram(deferredColvarsForceSource, defines);
        addForcesKernel_ = program->createKernel("addForces");
        addForcesKernel_->addArg(forceArray_);
        addForcesKernel_->addArg(computeContext_.getLongForceBuffer());
        addForcesKernel_->addArg(computeContext_.getAtomIndexArray());
    }

    double computeForceAndEnergy(bool includeForces,
                                 bool includeEnergy,
                                 int groups) override
    {
        (void) includeEnergy;
        if (!computeContext_.getForcesValid()) {
            // The neighbor list was too small: OpenMM will enlarge it, and repeat this evaluation
            return 0.0;
        }
        const bool evaluatesColvars = (static_cast<std::uint32_t>(groups) & forceGroupFlag_) != 0;
        if (!evaluatesColvars && !(includeForces && force_.getProxy().needsForcesOfGroups(groups))) {
            return 0.0;
        }

        cudaContext_.flushQueue();
        context_.getPositions(positions_);
        const std::vector<Vec3>* snapshot = nullptr;
        if (includeForces && snapshotVirtualSiteForces_) {
            ContextSelector selector(computeContext_);
            auto& live = cudaContext_.getLongForceBuffer();
            if (!scratch_.isInitialized()) {
                scratch_.initialize(cudaContext_, live.getSize(), live.getElementSize(), "colvarsVirtualSiteForces");
            }
            live.copyTo(scratch_);
            ScopedCudaForceBufferSwap useScratch(live, scratch_);
            cudaContext_.getIntegrationUtilities().distributeForcesFromVirtualSites();
            context_.getForces(snapshotForces_);
            snapshot = &snapshotForces_;
        }
        if (!evaluatesColvars) {
            force_.getProxy().saveGroupForces(context_, positions_, groups, snapshot);
            return 0.0;
        }
        const double energy =
            force_.computeForce(context_, positions_, forces_, includeForces, groups, snapshot);
        if (!includeForces) {
            return energy;
        }

        ContextSelector selector(computeContext_);
        if (computeContext_.getUseDoublePrecision()) {
            forceArray_.upload(reinterpret_cast<const double*>(forces_.data()));
        } else {
            for (int i = 0; i < static_cast<int>(forces_.size()); ++i) {
                floatForces_[3 * i] = static_cast<float>(forces_[i][0]);
                floatForces_[3 * i + 1] = static_cast<float>(forces_[i][1]);
                floatForces_[3 * i + 2] = static_cast<float>(forces_[i][2]);
            }
            forceArray_.upload(floatForces_);
        }
        addForcesKernel_->execute(computeContext_.getNumAtoms());
        return energy;
    }

private:
    ContextImpl& context_;
    ComputeContext& computeContext_;
    CudaContext& cudaContext_;
    ColvarsForceImpl& force_;
    CudaDerivativeReader derivativeReader_;
    bool snapshotVirtualSiteForces_;
    std::uint32_t forceGroupFlag_;
    CudaArray scratch_;
    std::vector<Vec3> snapshotForces_;
    ComputeArray forceArray_;
    ComputeKernel addForcesKernel_;
    std::vector<Vec3> positions_;
    std::vector<Vec3> forces_;
    std::vector<float> floatForces_;
};

class KeepDeferredColvarsLast final : public ComputeContext::ForcePreComputation {
public:
    KeepDeferredColvarsLast(ComputeContext& context,
                            ComputeContext::ForcePostComputation* colvars)
        : context_(context), colvars_(colvars)
    {
    }

    void computeForceAndEnergy(bool includeForces,
                               bool includeEnergy,
                               int groups) override
    {
        (void) includeForces;
        (void) includeEnergy;
        (void) groups;
        auto& computations = context_.getPostComputations();
        const auto found = std::find(computations.begin(), computations.end(), colvars_);
        if (found != computations.end() && found + 1 != computations.end()) {
            computations.erase(found);
            computations.push_back(colvars_);
        }
    }

private:
    ComputeContext& context_;
    ComputeContext::ForcePostComputation* colvars_;
};

} // namespace
#endif

ColvarsForceImpl::ColvarsForceImpl(const ColvarsForce& owner)
    : CustomCPPForceImpl(owner),
      owner_(owner),
      usesDeferredCudaComputation_(false)
{
}

namespace {

bool isOwnerLastForce(const System& system, const Force& owner)
{
    const int numForces = system.getNumForces();
    return numForces > 0 && &system.getForce(numForces - 1) == &owner;
}

bool isSafeAfterColvarsForTotalForces(const Force& force)
{
    const auto* external = dynamic_cast<const CustomExternalForce*>(&force);
    return external != nullptr && external->getEnergyFunction() == "0";
}

bool hasOnlySafeForcesAfterOwner(const System& system, const Force& owner)
{
    bool afterOwner = false;
    for (int forceIndex = 0; forceIndex < system.getNumForces(); ++forceIndex) {
        const Force& force = system.getForce(forceIndex);
        if (&force == &owner) {
            afterOwner = true;
            continue;
        }
        if (afterOwner && !isSafeAfterColvarsForTotalForces(force)) {
            return false;
        }
    }
    return afterOwner;
}

void validateTotalForceOrdering(const ContextImpl& context,
                                const ColvarsForce& owner,
                                const colvarproxy_openmm& proxy)
{
    if (!proxy.total_forces_enabled() || isOwnerLastForce(context.getSystem(), owner) ||
        hasOnlySafeForcesAfterOwner(context.getSystem(), owner)) {
        return;
    }
    throw OpenMMException(
        "Colvars configurations that request total forces, such as ABF/eABF, "
        "require ColvarsForce to execute after every physical Force on Reference "
        "and CPU platforms so the current OpenMM force buffer is complete.");
}

void validateTotalForceConfiguration(ContextImpl& context,
                                     const ColvarsForce& owner,
                                     const colvarproxy_openmm& proxy,
                                     bool usesDeferredCudaComputation)
{
    if (!proxy.total_forces_enabled()) {
        return;
    }

    int colvarsForces = 0;
    for (int forceIndex = 0; forceIndex < context.getSystem().getNumForces(); ++forceIndex) {
        if (dynamic_cast<const ColvarsForce*>(&context.getSystem().getForce(forceIndex)) != nullptr) {
            ++colvarsForces;
        }
    }
    if (colvarsForces > 1) {
        throw OpenMMException(
            "A System containing a Colvars configuration that requests total forces "
            "may contain only one ColvarsForce. Put multiple Colvars biases in one configuration.");
    }

    const std::string platformName = context.getPlatform().getName();
    if (usesDeferredCudaComputation) {
        return;
    }
    if (platformName != "Reference" && platformName != "CPU") {
        throw OpenMMException(
            "Colvars total-force sampling is unsupported on platform \"" + platformName +
            "\" because the completed force buffer is unavailable. Use Reference or CPU, "
            "or build with OPENMM_COLVARS_ENABLE_CUDA_KERNELS=ON and use CUDA.");
    }
#ifndef OPENMM_COLVARS_HAVE_CPU_FORCE_BUFFERS
    if (platformName == "CPU") {
        throw OpenMMException(
            "Colvars total-force sampling on CPU requires the matching OpenMMCPU "
            "library and headers at build time to read thread-local forces. Use Reference "
            "or rebuild with the OpenMM CPU development files available.");
    }
#endif
    validateTotalForceOrdering(context, owner, proxy);
}

void validateDerivativePlatform(ContextImpl& context, const colvarproxy_openmm& proxy)
{
    // Other platforms compute ColvarsForce at the same time as the other forces
    const std::string platformName = context.getPlatform().getName();
    if (proxy.needsParameterDerivatives() && platformName != "Reference" && platformName != "CPU") {
        throw OpenMMException(
            "Colvars cannot use energy derivatives (e.g. to drive alchLambda) on platform \"" + platformName +
            "\". Use Reference or CPU, or build with OPENMM_COLVARS_ENABLE_CUDA_KERNELS=ON and use CUDA.");
    }
}

void validateNonDeferredForceGroup(const ColvarsForce& owner)
{
    if (owner.getForceGroup() == 31) {
        throw OpenMMException(
            "ColvarsForce group 31 is unsupported on the non-deferred CustomCPPForce path "
            "because this OpenMM dependency uses a signed force-group shift. Use group 0-30, "
            "or use a deferred CUDA build.");
    }
}

} // namespace

const ColvarsForce& ColvarsForceImpl::getOwner() const
{
    return owner_;
}

void ColvarsForceImpl::initialize(ContextImpl& context)
{
#ifdef OPENMM_COLVARS_ENABLE_CUDA_KERNELS
    if (context.getPlatform().getName() == "CUDA") {
        auto* data =
            reinterpret_cast<CudaPlatform::PlatformData*>(context.getPlatformData());
        if (data == nullptr || data->contexts.size() != 1) {
            throw OpenMMException(
                "CUDA ColvarsForce currently supports a single CUDA context only");
        }
        proxy_ = std::make_unique<colvarproxy_openmm>(owner_, context);
        validateTotalForceConfiguration(context, owner_, *proxy_, true);
        proxy_->initializeStepDetection(context);
        CudaContext& computeContext = *data->contexts[0];
        auto* deferred =
            new DeferredCudaColvarsComputation(context, computeContext, *this, proxy_->redistributesVirtualSiteForces());
        computeContext.addPostComputation(deferred);
        computeContext.addPreComputation(
            new KeepDeferredColvarsLast(computeContext, deferred));
        usesDeferredCudaComputation_ = true;
        return;
    }
#endif
    validateNonDeferredForceGroup(owner_);
    CustomCPPForceImpl::initialize(context);
    proxy_ = std::make_unique<colvarproxy_openmm>(owner_, context);
    validateTotalForceConfiguration(context, owner_, *proxy_, false);
    validateDerivativePlatform(context, *proxy_);
    proxy_->initializeStepDetection(context);
}

double ColvarsForceImpl::calcForcesAndEnergy(ContextImpl& context,
                                             bool includeForces,
                                             bool includeEnergy,
                                             int groups)
{
    if (usesDeferredCudaComputation_) {
        return 0.0;
    }
    if ((groups & (1 << owner_.getForceGroup())) == 0) {
        // The preceding forces have been computed: ABF may need them later in this step
        if (includeForces && proxy_->needsForcesOfGroups(groups)) {
            std::vector<Vec3> positions;
            context.getPositions(positions);
            proxy_->saveGroupForces(context, positions, groups, nullptr);
        }
        return 0.0;
    }
    includeForces_ = includeForces;
    groups_ = groups;
    return CustomCPPForceImpl::calcForcesAndEnergy(
        context, includeForces, includeEnergy, groups);
}

void ColvarsForceImpl::updateContextState(ContextImpl& context, bool& forcesInvalid)
{
    if (proxy_->markStep(context)) {
        forcesInvalid = true;
    }
}

void ColvarsForceImpl::finishRun(ContextImpl& context)
{
    if (proxy_->beginFinalEvaluation(context)) {
        const int groups = context.getIntegrator().getIntegrationForceGroups();
        try {
            if (auto* scaling = dynamic_cast<TemperatureScalingIntegrator*>(&context.getIntegrator())) {
                scaling->updateDerivative(context);
            }
            context.calcForcesAndEnergy(true, false, groups | (1 << owner_.getForceGroup()));
        } catch (...) {
            proxy_->endFinalEvaluation();
            throw;
        }
        proxy_->endFinalEvaluation();
    }
    proxy_->writeFinalOutput();
}

double ColvarsForceImpl::computeForce(ContextImpl& context,
                                      const std::vector<Vec3>& positions,
                                      std::vector<Vec3>& forces)
{
    return computeForce(context, positions, forces, includeForces_, groups_, nullptr);
}

double ColvarsForceImpl::computeForce(ContextImpl& context,
                                      const std::vector<Vec3>& positions,
                                      std::vector<Vec3>& forces,
                                      bool includeForces,
                                      int groups,
                                      const std::vector<Vec3>* forceSnapshot)
{
    std::fill(forces.begin(), forces.end(), Vec3());
    if (proxy_ == nullptr) {
        proxy_ = std::make_unique<colvarproxy_openmm>(owner_, context);
    }

    const double energy = proxy_->calculate(context, positions, includeForces, groups, forceSnapshot);
    proxy_->addForcesToOpenMM(forces);
    return energy;
}

std::map<std::string, double> ColvarsForceImpl::getDefaultParameters()
{
    return proxy_ == nullptr ? std::map<std::string, double>() : proxy_->defaultParameters();
}
