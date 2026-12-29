#include "CudaGlobalMasterClient.h"
#include "colvar_gpu_support.h"
#include "colvarproxy_cudaglobalmaster.h"
#include "colvarproxy_cudaglobalmaster_kernel.h"
#include "colvarproxy.h"
#include "Controller.h"
#include "DataExchanger.h"
#include "Molecule.h"
#include "NamdState.h"
#include "Node.h"
#include "InfoStream.h"
#include "fstream_namd.h"
#include "CudaUtils.h"
#include "PDB.h"
#include "colvarparse.h"
#include "colvaratoms.h"
#include "ScriptTcl.h"
#include "colvarscript.h"

#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
#include <nvtx3/nvToolsExt.h>
#include <nvtx3/nvToolsExtCuda.h>
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING

#if defined (NAMD_CUDA) || defined (NAMD_HIP)

#if defined (__linux__) || defined (__APPLE__)
extern "C" {
  CudaGlobalMasterColvars* allocator() {
    return new CudaGlobalMasterColvars();
  }
  void deleter(CudaGlobalMasterColvars* ptr) {
    if (ptr != nullptr) {
      delete ptr;
    }
  }
}
#endif

#ifdef WIN32
extern "C" {
  __declspec (dllexport) CudaGlobalMasterColvars* allocator() {
    return new CudaGlobalMasterColvars();
  }
  __declspec (dllexport) void deleter(CudaGlobalMasterColvars* ptr) {
    if (ptr != nullptr) {
      delete ptr;
    }
  }
}
#endif

// Copied from colvarproxy_namd.C
enum e_pdb_field {
  e_pdb_none,
  e_pdb_occ,
  e_pdb_beta,
  e_pdb_x,
  e_pdb_y,
  e_pdb_z,
  e_pdb_ntot
};

// Copied from colvarproxy_namd.C
e_pdb_field pdb_field_str2enum(std::string const &pdb_field_str, colvarmodule* cvmodule)
{
  e_pdb_field pdb_field = e_pdb_none;

  if (colvarparse::to_lower_cppstr(pdb_field_str) ==
      colvarparse::to_lower_cppstr("O")) {
    pdb_field = e_pdb_occ;
  }

  if (colvarparse::to_lower_cppstr(pdb_field_str) ==
      colvarparse::to_lower_cppstr("B")) {
    pdb_field = e_pdb_beta;
  }

  if (colvarparse::to_lower_cppstr(pdb_field_str) ==
      colvarparse::to_lower_cppstr("X")) {
    pdb_field = e_pdb_x;
  }

  if (colvarparse::to_lower_cppstr(pdb_field_str) ==
      colvarparse::to_lower_cppstr("Y")) {
    pdb_field = e_pdb_y;
  }

  if (colvarparse::to_lower_cppstr(pdb_field_str) ==
      colvarparse::to_lower_cppstr("Z")) {
    pdb_field = e_pdb_z;
  }

  if (pdb_field == e_pdb_none) {
    cvmodule->error("Error: unsupported PDB field, \""+
               pdb_field_str+"\".\n", COLVARS_INPUT_ERROR);
  }

  return pdb_field;
}

class colvarproxy_impl: public colvarproxy {
public:
  colvarproxy_impl(SimParameters* s, ScriptTcl* t);
  virtual ~colvarproxy_impl();
  void add_energy(cvm::real energy) override { mBiasEnergy += energy; }
  void log(std::string const &message) override;
  void error(std::string const &message) override;
  int init_atom(int atom_number) override;
  void clear_atom(int index) override;
  int check_atom_id(int atom_number) override;
  void request_total_force(bool yesno) override {total_force_requested = yesno;}
  bool total_forces_enabled() const override { return total_force_requested; };
  bool total_forces_same_step() const override { return false; };
  int setup() override;
  int set_unit_system(std::string const &units_in, bool check_only) override;
  bool accelMD_enabled() const override { return simParams->accelMDOn; }
  cvm::real get_accelMD_factor() const override { return amd_weight_factor; }
  std::vector<std::string> get_available_external_params() const override;
  int get_external_param_value(int index, cvm::real *value) override;
  int get_external_param_boundaries(int index, cvm::real *lower, cvm::real *upper) override;
  bool external_param_clamped(int index) const override;
  int request_driven_external_param(int index, int freq) override;
  int send_external_param_value(int index, cvm::real value) override;
  int get_external_param_dE(int index, cvm::real *dE_dparam) override;
  int check_replicas_enabled() override;
  int replica_index() override;
  int num_replicas() override;
  void replica_comm_barrier() override;
  int replica_comm_recv(char* msg_data, int buf_len, int src_rep) override;
  int replica_comm_send(char* msg_data, int msg_len, int dest_rep) override;
  std::ostream &output_stream(std::string const &output_name,
                              std::string const description) override;
  int flush_output_stream(std::string const &output_name) override;
  int flush_output_streams() override;
  int close_output_stream(std::string const &output_name) override;
  int close_output_streams() override;
  int backup_file(char const *filename) override;
  void initialize_from_cudagm(
    CudaGlobalMasterColvars* client,
    const std::vector<std::string>& arguments,
    const int deviceID, cudaStream_t stream);
  // Colvars can add atoms or request total forces at any time, including in the
  // middle of calculate() from a script. NAMD must only see such changes at the
  // beginning of a step, when the buffers can be reallocated accordingly.
  // updateRequests() publishes the current needs of Colvars to NAMD, and
  // beginStep() does it together with the buffers.
  void updateRequests();
  void beginStep();
  // Whether NAMD should rebuild its list of total forces at this step: this also
  // triggers a copy, so wait for the forces to be saved if they are needed
  bool requestedTotalForcesListUpdate() const {
    return mTotalForcesListChanged && (mCopyTotalForces || !mSaveTotalForces);
  }
  int load_atoms_pdb(char const *filename,
                     cvm::atom_group& atoms,
                     std::string const &pdb_field,
                     double const pdb_field_value) override;
  int load_coords_pdb(char const *filename,
                      std::vector<cvm::atom_pos> &pos,
                      const std::vector<int> &indices,
                      std::string const &pdb_field,
                      double const pdb_field_value) override;
  void calculate();
  void onBuffersUpdated();
  void update_atom_properties(int index);
  // FIXME: This interface does not run Colvars on the same thread as ScriptTcl,
  //        so it is buggy to use the same interpreter as NAMD.
//   void init_tcl_pointers() override {
// #ifdef NAMD_TCL
//     // Store pointer to NAMD's Tcl interpreter
//     iout << "mScriptTcl = " << mScriptTcl << "\n" << endi;
//     if (mScriptTcl != nullptr) {
//       set_tcl_interp(mScriptTcl->get_tcl_interp());
//     } else {
//       colvarproxy::init_tcl_pointers();
//     }
// #else
//     colvarproxy::init_tcl_pointers(); // Create dedicated interpreter
// #endif
//   }
  int run_force_callback() override;
  int run_colvar_callback(
    std::string const &name,
    std::vector<const colvarvalue *> const &cvcs,
    colvarvalue &value) override;
  int run_colvar_gradient_callback(
    std::string const &name,
    std::vector<const colvarvalue *> const &cvcs,
    std::vector<cvm::matrix2d<cvm::real> > &gradient) override;
  int reset() override;
  void reallocate() {
    deallocateDeviceArrays();
    allocateDeviceArrays();
    deallocateDeviceTransposeArrays();
    allocateDeviceTransposeArrays();
    cvmodule->proxy_gpu_buffers_reallocated_done();
  }
  smp_mode_t get_preferred_smp_mode() const override {
    return smp_mode_t::none;
  }
  std::vector<smp_mode_t> get_available_smp_modes() const override {
    std::vector<colvarproxy::smp_mode_t> available_modes{
      smp_mode_t::none,
      smp_mode_t::gpu
    };
    return available_modes;
  }
  int set_smp_mode(smp_mode_t mode) override {
    if ((mode == smp_mode_t::none) || (mode == smp_mode_t::gpu)) {
      smp_mode = mode;
      if (mode == smp_mode_t::gpu) {
        support_gpu = true;
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
        mEventAttrib.message.ascii = "Colvars GPU";
#endif
      } else {
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
        mEventAttrib.message.ascii = "Colvars CPU";
#endif
        support_gpu = false;
      }
      return COLVARS_OK;
    }
    return COLVARS_NOT_IMPLEMENTED;
  }
  float* proxy_atoms_masses_gpu_float() override {return d_mMass;}
  float* proxy_atoms_charges_gpu_float() override {return d_mCharges;}
  cvm::real* proxy_atoms_positions_gpu() override {return d_mPositions;}
  cvm::real* proxy_atoms_total_forces_gpu() override {return d_mTotalForces;}
  cvm::real* proxy_atoms_new_colvar_forces_gpu() override {return d_mAppliedForces;}
  cudaStream_t get_default_stream() override {return mStream;}
  void set_lattice();
  cvm::system_boundary_conditions get_system_boundaries()  override {
    if (mClient->requestUpdateLattice()) {
      if (has_gpu_support()) {
        cudaCheck(cudaEventSynchronize(get_event(colvarproxy::event_type::update_lattice)));
      }
      set_lattice();
    }
    return boundaries_;
  };
  friend class CudaGlobalMasterColvars;
protected:
  // IDs of NAMD parameters, in addition to external_param_alch_lambda
  // (same value as in colvarproxy_namd.h)
  enum namd_external_param_ids {
    namd_param_temperature_scaling = 10
  };
  int request_engine_external_param(std::string const &name, std::string *canonical_name,
                                    int *engine_id, bool query_only = false) override;
private:
  void allocateDeviceArrays();
  void deallocateDeviceArrays();
  void allocateDeviceTransposeArrays();
  void deallocateDeviceTransposeArrays();
  int update_target_temperature();
  void update_accelMD_info();
  double* d_mPositions;
  double* d_mAppliedForces;
  double* d_mTotalForces;
  double* d_mLattice;
  float*  d_mMass;
  float*  d_mCharges;
  // For transpose
  cvm::rvector* d_trans_mPositions;
  cvm::rvector* d_trans_mAppliedForces;
  cvm::rvector* d_trans_mTotalForces;
  cvm::real*    d_trans_mMass;
  cvm::real*    d_trans_mCharges;
  double* h_mLattice;
  double mBiasEnergy;
  cudaStream_t mStream;
  // Whether the atoms of Colvars have changed after the last call to beginStep()
  bool mAtomsChanged;
  // Atoms known to NAMD, i.e. the first ones of atoms_ids (atoms are only
  // appended to that list, except by reset())
  std::vector<AtomID> mRequestedAtoms;
  // Whether the requests to NAMD have changed at this step
  bool mRequestsChanged;
  // Whether NAMD is asked to save the total forces of this step
  bool mSaveTotalForces;
  // Whether NAMD saved the total forces at the last step
  bool mTotalForcesSaved;
  // Whether NAMD should copy the saved total forces to the buffers
  bool mCopyTotalForces;
  // Whether NAMD needs to rebuild its list of total forces to copy
  bool mTotalForcesListChanged;
  // Whether reset() was called after the last call to updateRequests()
  bool mAtomsReset;
  bool first_timestep;
  cvm::step_number previous_NAMD_step;
  std::vector<std::string> mConfigFiles;
  SimParameters* simParams;
  Controller const *controller;
  cvm::real amd_weight_factor;
  CudaGlobalMasterColvars* mClient;
  ScriptTcl* mScriptTcl;
  int m_device_id;
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  nvtxEventAttributes_t mEventAttrib;
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
};

colvarproxy_impl::colvarproxy_impl(
  SimParameters* s, ScriptTcl* t): colvarproxy(),
  d_mPositions(nullptr), d_mAppliedForces(nullptr),
  d_mTotalForces(nullptr), d_mLattice(nullptr),
  d_mMass(nullptr), d_mCharges(nullptr),
  d_trans_mPositions(nullptr),
  d_trans_mAppliedForces(nullptr),
  d_trans_mTotalForces(nullptr),
  d_trans_mMass(nullptr),
  d_trans_mCharges(nullptr),
  h_mLattice(nullptr),
  mBiasEnergy(0), mStream(0),
  mAtomsChanged(false),
  mRequestsChanged(true), mSaveTotalForces(false),
  mTotalForcesSaved(false), mCopyTotalForces(false),
  mTotalForcesListChanged(false), mAtomsReset(false),
  first_timestep(true), previous_NAMD_step(0),
  simParams(s), controller(nullptr), amd_weight_factor(1.0), mScriptTcl(t) {
  // colvars = nullptr;
  cvmodule = nullptr;
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  mEventAttrib.version = NVTX_VERSION;
  mEventAttrib.size = NVTX_EVENT_ATTRIB_STRUCT_SIZE;
  mEventAttrib.colorType = NVTX_COLOR_ARGB;
  mEventAttrib.color = 0xFF880000;
  mEventAttrib.messageType = NVTX_MESSAGE_TYPE_ASCII;
  mEventAttrib.message.ascii = "Colvars CPU";
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  boltzmann_ = 0.001987191;
  angstrom_value_ = 1.;
}

colvarproxy_impl::~colvarproxy_impl() {
  deallocateDeviceArrays();
  deallocateDeviceTransposeArrays();
}

int colvarproxy_impl::reset() {
  int error_code = COLVARS_OK;
  // The buffers may still be in use by NAMD: beginStep() will reallocate them
  mAtomsChanged = true;
  mAtomsReset = true;
  error_code |= colvarproxy::reset();
  return error_code;
}

int colvarproxy_impl::setup() {
  colvarproxy::parse_module_config();
  int error_code = colvarproxy::setup();
  if (cvmodule->size() == 0) {
    // Module is empty, nothing to do
    return COLVARS_OK;
  }
  if (simParams->wrapAll) {
    log("Warning: enabling wrapAll can lead to inconsistent results "
        "for Colvars calculations: please disable wrapAll, "
        "as is the default option in NAMD.\n");
  }
  set_integration_timestep(simParams->dt);
  log("updating target temperature (T = "+
      cvm::to_str(target_temperature())+" K).\n");
  error_code |= cvmodule->update_engine_parameters();
  error_code |= cvmodule->setup_input();
  error_code |= cvmodule->setup_output();
  if (has_gpu_support()) {
    cvmodule->log("Warning: the GPU support in Colvars is still experimental!\n");
  }
  return error_code;
}

void colvarproxy_impl::initialize_from_cudagm(
  CudaGlobalMasterColvars* client,
  const std::vector<std::string>& arguments,
  const int deviceID, cudaStream_t stream) {
  mClient = client;
  mStream = stream;
  m_device_id = deviceID;
  int savedDevice;
  cudaCheck(cudaGetDevice(&savedDevice));
  cudaCheck(cudaSetDevice(m_device_id));
  allocate_device<double>(&d_mLattice, sizeof(double)*4*3);
  allocate_host<double>(&h_mLattice, sizeof(double)*4*3);
  cudaCheck(cudaSetDevice(savedDevice));
  if (arguments.size() < 3) {
    const std::string error = "Wrong number of arguments of CudaGlobalMasterColvars.";
    NAMD_die(error.c_str());
  }
  mConfigFiles.clear();
  mConfigFiles.insert(mConfigFiles.end(), arguments.begin()+2, arguments.end());
  // const int64_t step = mClient->getStep();
  // both fields are taken from data structures already available
  updated_masses_ = updated_charges_ = true;
  engine_name_ = "NAMD_CUDAGLOBALMASTER";
  // if (colvars != nullptr) delete colvars;
  if (cvmodule == nullptr) {
    // std::cerr << "Creating cvmodule" << std::endl;
    // printf("Creating cvmodule\n");
    cvmodule = new colvarmodule(this);
  }
  cvmodule->log("Using " + engine_name_ + " interface, version "+
           cvm::to_str(0)+".\n");
  cvmodule->cite_feature("NAMD engine");
  cvmodule->cite_feature("Colvars-NAMD interface");
  for (auto it = mConfigFiles.begin(); it != mConfigFiles.end(); ++it) {
    add_config("configfile", *it);
  }
  update_target_temperature();
  setup();
  if (simParams->firstTimestep != 0) {
    cvmodule->set_initial_step(static_cast<cvm::step_number>(simParams->firstTimestep));
  }
  colvarproxy::set_output_prefix(std::string(simParams->outputFilename));
  colvarproxy::set_restart_output_prefix(std::string(simParams->restartFilename));
  colvarproxy::set_default_restart_frequency(simParams->restartFrequency);
  updateRequests();
}

void colvarproxy_impl::updateRequests() {
  mRequestedAtoms = *(get_atom_ids());
  mSaveTotalForces = total_forces_enabled();
  mAtomsReset = false;
}

void colvarproxy_impl::beginStep() {
  mRequestsChanged =
    mAtomsChanged || (total_forces_enabled() != mSaveTotalForces) ||
    (total_forces_enabled() && d_mTotalForces == nullptr && !atoms_ids.empty());
  if (mRequestsChanged) {
    updateRequests();
    // Also when total forces are not needed any more, NAMD must forget the old
    // buffer, because it may still copy total forces to other clients
    mTotalForcesListChanged = mSaveTotalForces || (d_mTotalForces != nullptr);
    reallocate();
    // Changes made from now on will be handled at the next step
    mAtomsChanged = false;
  }
  // If NAMD did not save the forces of the last step there is nothing to copy
  mCopyTotalForces = mSaveTotalForces &&
    (mTotalForcesSaved || mRequestedAtoms.empty());
}

// Copied from colvarproxy_namd.C
int colvarproxy_impl::update_target_temperature()
{
  int error_code = COLVARS_OK;
  if (simParams->rescaleFreq > 0) {
    error_code |= set_target_temperature(simParams->rescaleTemp);
  } else if (simParams->reassignFreq > 0) {
    error_code |= set_target_temperature(simParams->reassignTemp);
  } else if (simParams->langevinOn) {
    error_code |= set_target_temperature(simParams->langevinTemp);
  } else if (simParams->tCoupleOn) {
    error_code |= set_target_temperature(simParams->tCoupleTemp);
  } else if (simParams->loweAndersenOn) {
    error_code |= set_target_temperature(simParams->loweAndersenTemp);
  } else if (simParams->stochRescaleOn) {
    error_code |= set_target_temperature(simParams->stochRescaleTemp);
  } else {
    error_code |= set_target_temperature(0.0);
  }
  return error_code;
}

// Copied from colvarproxy_namd.C
void colvarproxy_impl::update_accelMD_info() {
  // This aMD factor is from previous step!
  amd_weight_factor = std::exp(controller->accelMDdV / (target_temperature() * boltzmann()));
}

// The functions below are copied from colvarproxy_namd.C, only for the
// temperatureScaling parameter: this plugin does not support alchemical lambdas
std::vector<std::string> colvarproxy_impl::get_available_external_params() const
{
  std::vector<std::string> names = colvarproxy::get_available_external_params();
#if defined(NAMD_SUPPORT_TABF)
  names.push_back("temperatureScaling");
#endif
  return names;
}

int colvarproxy_impl::request_engine_external_param(std::string const &name,
                                                    std::string *canonical_name, int *engine_id,
                                                    bool query_only)
{
  if (name == "temperatureScaling") {
#if defined(NAMD_SUPPORT_TABF)
    *canonical_name = name;
    *engine_id = namd_param_temperature_scaling;
    return COLVARS_OK;
#else
    if (query_only) return COLVARS_NOT_IMPLEMENTED;
    return cvmodule->error("Error: the parameter \"" + name + "\" requires a NAMD build "
                           "supporting temperature scaling.\n", COLVARS_NOT_IMPLEMENTED);
#endif
  }
  return colvarproxy::request_engine_external_param(name, canonical_name, engine_id, query_only);
}

int colvarproxy_impl::get_external_param_value(int index, cvm::real *value)
{
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    *value = simParams->tabfAlpha;
    return COLVARS_OK;
  }
#endif
  return colvarproxy::get_external_param_value(index, value);
}

int colvarproxy_impl::get_external_param_boundaries(int index, cvm::real *lower,
                                                    cvm::real *upper)
{
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    *lower = simParams->tabfAlphaMin;
    *upper = simParams->tabfAlphaMax;
    return COLVARS_OK;
  }
#endif
  return colvarproxy::get_external_param_boundaries(index, lower, upper);
}

bool colvarproxy_impl::external_param_clamped(int index) const
{
#if defined(NAMD_SUPPORT_TABF)
  // NAMD clamps the temperature scaling factor to [tabfAlphaMin, tabfAlphaMax]
  if (external_params_ids[index] == namd_param_temperature_scaling) return true;
#endif
  return colvarproxy::external_param_clamped(index);
}

int colvarproxy_impl::request_driven_external_param(int index, int freq)
{
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    if (freq != 1) {
      return cvmodule->error("Error: temperatureScaling currently requires timeStepFactor 1.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (!simParams->tabfOn) {
      return cvmodule->error("Error: driving temperatureScaling requires \"temperatureScaling on\" "
                             "in the NAMD configuration.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (simParams->nonbondedFrequency != 1) {
      return cvmodule->error("Error: driving temperatureScaling requires nonbondedFrequency 1.\n",
                             COLVARS_INPUT_ERROR);
    }
    // NAMD uses zero when the full-electrostatics schedule is inactive.
    // An active schedule must run every step.
    if (simParams->fullElectFrequency != 0 && simParams->fullElectFrequency != 1) {
      return cvmodule->error("Error: driving temperatureScaling requires fullElectFrequency 1 "
                             "when the full-electrostatics schedule is active.\n",
                             COLVARS_INPUT_ERROR);
    }
    if (simParams->globalMasterFrequency != 1) {
      return cvmodule->error("Error: driving temperatureScaling requires "
                             "globalMasterFrequency 1.\n", COLVARS_INPUT_ERROR);
    }
    return COLVARS_OK;
  }
#endif
  return colvarproxy::request_driven_external_param(index, freq);
}

int colvarproxy_impl::send_external_param_value(int index, cvm::real value)
{
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    // Values outside the range are clamped (also done by NAMD at each step)
    if (value < simParams->tabfAlphaMin) value = simParams->tabfAlphaMin;
    if (value > simParams->tabfAlphaMax) value = simParams->tabfAlphaMax;
    simParams->tabfAlpha = value;
    return COLVARS_OK;
  }
#endif
  return colvarproxy::send_external_param_value(index, value);
}

int colvarproxy_impl::get_external_param_dE(int index, cvm::real *dE_dparam)
{
#if defined(NAMD_SUPPORT_TABF)
  if (external_params_ids[index] == namd_param_temperature_scaling) {
    // dE/dalpha = -U/alpha^2; force data at step zero is not available
    if (cvmodule->step_relative() > 0) {
      *dE_dparam = controller->tabfDEdAlpha;
    } else {
      *dE_dparam = 0.0;
    }
    return COLVARS_OK;
  }
#endif
  return colvarproxy::get_external_param_dE(index, dE_dparam);
}

int colvarproxy_impl::init_atom(int atom_number) {
  int aid = check_atom_id(atom_number);

  if (aid < 0) {
    return COLVARS_INPUT_ERROR;
  }

  int index = find_atom_by_id(aid);

  if (index >= 0) {
    increase_refcount(index);
    return index;
  }

  index = add_atom_slot(aid);
  update_atom_properties(index);
  mAtomsChanged = true;
  return index;
}

void colvarproxy_impl::update_atom_properties(int index)
{
  // update mass
  double const mass = mClient->getNAMDMolecule()->atommass(atoms_ids[index]);
  // this->log("id = " + cvm::to_str(atoms_ids[index]) + "\n");
  if (mass <= 0.001) {
    this->log("Warning: near-zero mass for atom "+
              cvm::to_str(atoms_ids[index]+1)+
              "; expect unstable dynamics if you apply forces to it.\n");
  }
  atoms_masses[index] = mass;
  // update charge
  atoms_charges[index] = mClient->getNAMDMolecule()->atomcharge(atoms_ids[index]);
}

void colvarproxy_impl::clear_atom(int index) {
  colvarproxy::clear_atom(index);
  mAtomsChanged = true;
}

// Copied from colvarproxy_namd.C
int colvarproxy_impl::check_atom_id(int atom_number) {
  int const aid = atom_number - 1;
  if (cvm::debug())
    log("Adding atom "+cvm::to_str(atom_number)+
        " for collective variables calculation.\n");
  if ((aid < 0) || (aid >= mClient->getNAMDMolecule()->numAtoms)) {
    cvmodule->error("Error: invalid atom number specified, "+
               cvm::to_str(atom_number)+"\n", COLVARS_INPUT_ERROR);
    return COLVARS_INPUT_ERROR;
  }
  return aid;
}

// Copied from colvarproxy_namd.C
int colvarproxy_impl::set_unit_system(std::string const &units_in, bool /*check_only*/) {
  cvmodule->log("units_in = " + units_in + "\n");
  if (units_in != "real") {
    cvmodule->error("Error: Specified unit system \"" + units_in + "\" is unsupported in NAMD. Supported units are \"real\" (A, kcal/mol).\n");
    return COLVARS_ERROR;
  }
  return COLVARS_OK;
}

// Copied from colvarproxy_namd.C
void colvarproxy_impl::log(std::string const &message) {
  std::istringstream is(message);
  std::string line;
  while (std::getline(is, line))
    iout << "colvars: " << line << "\n";
  iout << endi;
}

// Copied from colvarproxy_namd.C
void colvarproxy_impl::error(std::string const &message)
{
  log(message);
  switch (cvmodule->get_error()) {
  case COLVARS_FILE_ERROR:
    errno = EIO; break;
  case COLVARS_NOT_IMPLEMENTED:
    errno = ENOSYS; break;
  case COLVARS_MEMORY_ERROR:
    errno = ENOMEM; break;
  }
  char const *msg = "Error in the collective variables module "
    "(see above for details)";
  if (errno) {
    NAMD_err(msg);
  } else {
    NAMD_die(msg);
  }
}

// Copied from colvarproxy_namd.C
int colvarproxy_impl::load_coords_pdb(char const *pdb_filename,
                                      std::vector<cvm::atom_pos> &pos,
                                      const std::vector<int> &indices,
                                      std::string const &pdb_field_str,
                                      double const pdb_field_value)
{
  if (pdb_field_str.size() == 0 && indices.size() == 0) {
    cvmodule->error("Bug alert: either PDB field should be defined or list of "
               "atom IDs should be available when loading atom coordinates!\n", COLVARS_BUG_ERROR);
  }

  e_pdb_field pdb_field_index;
  bool const use_pdb_field = (pdb_field_str.size() > 0);
  if (use_pdb_field) {
    pdb_field_index = pdb_field_str2enum(pdb_field_str, this->cvmodule);
  }

  // next index to be looked up in PDB file (if list is supplied)
  std::vector<int>::const_iterator current_index = indices.begin();

  PDB *pdb = new PDB(pdb_filename);
  size_t const pdb_natoms = pdb->num_atoms();

  if (pos.size() != pdb_natoms) {

    bool const pos_allocated = (pos.size() > 0);

    size_t ipos = 0, ipdb = 0;
    for ( ; ipdb < pdb_natoms; ipdb++) {

      if (use_pdb_field) {
        // PDB field mode: skip atoms with wrong value in PDB field
        double atom_pdb_field_value = 0.0;

        switch (pdb_field_index) {
        case e_pdb_occ:
          atom_pdb_field_value = (pdb->atom(ipdb))->occupancy();
          break;
        case e_pdb_beta:
          atom_pdb_field_value = (pdb->atom(ipdb))->temperaturefactor();
          break;
        case e_pdb_x:
          atom_pdb_field_value = (pdb->atom(ipdb))->xcoor();
          break;
        case e_pdb_y:
          atom_pdb_field_value = (pdb->atom(ipdb))->ycoor();
          break;
        case e_pdb_z:
          atom_pdb_field_value = (pdb->atom(ipdb))->zcoor();
          break;
        default:
          break;
        }

        if ( (pdb_field_value) &&
             (atom_pdb_field_value != pdb_field_value) ) {
          continue;
        } else if (atom_pdb_field_value == 0.0) {
          continue;
        }

      } else {
        // Atom ID mode: use predefined atom IDs from the atom group
        if (((int) ipdb) != *current_index) {
          // Skip atoms not in the list
          continue;
        } else {
          current_index++;
        }
      }

      if (!pos_allocated) {
        pos.push_back(cvm::atom_pos(0.0, 0.0, 0.0));
      } else if (ipos >= pos.size()) {
        cvmodule->error("Error: the PDB file \""+
                   std::string(pdb_filename)+
                   "\" contains coordinates for "
                   "more atoms than needed.\n", COLVARS_BUG_ERROR);
      }

      pos[ipos] = cvm::atom_pos((pdb->atom(ipdb))->xcoor(),
                                (pdb->atom(ipdb))->ycoor(),
                                (pdb->atom(ipdb))->zcoor());
      ipos++;
      if (!use_pdb_field && current_index == indices.end())
        break;
    }

    if (ipos < pos.size() || (!use_pdb_field && current_index != indices.end())) {
      size_t n_requested = use_pdb_field ? pos.size() : indices.size();
      cvmodule->error("Error: number of matching records in the PDB file \""+
                 std::string(pdb_filename)+"\" ("+cvm::to_str(ipos)+
                 ") does not match the number of requested coordinates ("+
                 cvm::to_str(n_requested)+").\n", COLVARS_INPUT_ERROR);
      return COLVARS_ERROR;
    }
  } else {

    // when the PDB contains exactly the number of atoms of the array,
    // ignore the fields and just read coordinates
    for (size_t ia = 0; ia < pos.size(); ia++) {
      pos[ia] = cvm::atom_pos((pdb->atom(ia))->xcoor(),
                              (pdb->atom(ia))->ycoor(),
                              (pdb->atom(ia))->zcoor());
    }
  }

  delete pdb;
  return COLVARS_OK;
}

// Copied from colvarproxy_namd.C
int colvarproxy_impl::load_atoms_pdb(char const *pdb_filename,
                                     cvm::atom_group& atoms,
                                     std::string const &pdb_field_str,
                                     double const pdb_field_value)
{
  if (pdb_field_str.size() == 0)
    cvmodule->error("Error: must define which PDB field to use "
               "in order to define atoms from a PDB file.\n", COLVARS_INPUT_ERROR);

  PDB *pdb = new PDB(pdb_filename);
  size_t const pdb_natoms = pdb->num_atoms();

  e_pdb_field pdb_field_index = pdb_field_str2enum(pdb_field_str, cvmodule);
  auto modify_atoms = atoms.get_atom_modifier();
  for (size_t ipdb = 0; ipdb < pdb_natoms; ipdb++) {

    double atom_pdb_field_value = 0.0;

    switch (pdb_field_index) {
    case e_pdb_occ:
      atom_pdb_field_value = (pdb->atom(ipdb))->occupancy();
      break;
    case e_pdb_beta:
      atom_pdb_field_value = (pdb->atom(ipdb))->temperaturefactor();
      break;
    case e_pdb_x:
      atom_pdb_field_value = (pdb->atom(ipdb))->xcoor();
      break;
    case e_pdb_y:
      atom_pdb_field_value = (pdb->atom(ipdb))->ycoor();
      break;
    case e_pdb_z:
      atom_pdb_field_value = (pdb->atom(ipdb))->zcoor();
      break;
    default:
      break;
    }

    if ( (pdb_field_value) &&
         (atom_pdb_field_value != pdb_field_value) ) {
      continue;
    } else if (atom_pdb_field_value == 0.0) {
      continue;
    }
    if (atoms.is_enabled(colvardeps::f_ag_scalable)) {
      modify_atoms.add_atom_id(ipdb);
    } else {
      modify_atoms.add_atom(
        cvm::atom_group::init_atom_from_proxy(this, ipdb+1));
    }
  }

  delete pdb;
  return (cvmodule->get_error() ? COLVARS_ERROR : COLVARS_OK);
}

void colvarproxy_impl::allocateDeviceArrays() {
  const int numAtoms = mRequestedAtoms.size();
  int savedDevice;
  cudaCheck(cudaGetDevice(&savedDevice));
  cudaCheck(cudaSetDevice(m_device_id));
  allocate_device<double>(&d_mPositions, 3*numAtoms);
  allocate_device<double>(&d_mAppliedForces, 3*numAtoms);
  if (mSaveTotalForces) {
    allocate_device<double>(&d_mTotalForces, 3*numAtoms);
  }
  allocate_device<float>(&d_mMass, numAtoms);
  allocate_device<float>(&d_mCharges, numAtoms);
  cudaCheck(cudaSetDevice(savedDevice));
}

void colvarproxy_impl::deallocateDeviceArrays() {
  int savedDevice;
  cudaCheck(cudaGetDevice(&savedDevice));
  cudaCheck(cudaSetDevice(m_device_id));
  deallocate_device<double>(&d_mPositions);
  deallocate_device<double>(&d_mAppliedForces);
  deallocate_device<double>(&d_mTotalForces);
  deallocate_device<float>(&d_mMass);
  deallocate_device<float>(&d_mCharges);
  cudaCheck(cudaSetDevice(savedDevice));
}

void colvarproxy_impl::allocateDeviceTransposeArrays() {
  const int numAtoms = mRequestedAtoms.size();
  allocate_device<cvm::rvector>(&d_trans_mPositions, numAtoms);
  allocate_device<cvm::rvector>(&d_trans_mAppliedForces, numAtoms);
  if (mSaveTotalForces) {
    allocate_device<cvm::rvector>(&d_trans_mTotalForces, numAtoms);
  }
  allocate_device<cvm::real>(&d_trans_mMass, numAtoms);
  allocate_device<cvm::real>(&d_trans_mCharges, numAtoms);
}

void colvarproxy_impl::deallocateDeviceTransposeArrays() {
  deallocate_device<cvm::rvector>(&d_trans_mPositions);
  deallocate_device<cvm::rvector>(&d_trans_mAppliedForces);
  deallocate_device<cvm::rvector>(&d_trans_mTotalForces);
  deallocate_device<cvm::real>(&d_trans_mMass);
  deallocate_device<cvm::real>(&d_trans_mCharges);
}


// The replica functions are copied from colvarproxy_namd.C, because NAMD declares
// those of CudaGlobalMasterClient but does not define them as class members
int colvarproxy_impl::check_replicas_enabled() {
#if CMK_HAS_PARTITION
  return COLVARS_OK;
#else
  return COLVARS_NOT_IMPLEMENTED;
#endif
}

int colvarproxy_impl::replica_index() {
  return CmiMyPartition();
}

int colvarproxy_impl::num_replicas() {
  return CmiNumPartitions();
}

void colvarproxy_impl::replica_comm_barrier() {
  replica_barrier();
}

int colvarproxy_impl::replica_comm_recv(char* msg_data, int buf_len, int src_rep) {
  DataMessage *recvMsg = NULL;
  replica_recv(&recvMsg, src_rep, CkMyPe());
  CmiAssert(recvMsg != NULL);
  int retval = recvMsg->size;
  if (buf_len >= retval) {
    memcpy(msg_data, recvMsg->data, retval);
  } else {
    retval = 0;
  }
  CmiFree(recvMsg);
  return retval;
}

int colvarproxy_impl::replica_comm_send(char* msg_data, int msg_len, int dest_rep) {
  replica_send(msg_data, msg_len, dest_rep, CkMyPe());
  return msg_len;
}

void colvarproxy_impl::onBuffersUpdated() {
  const size_t numAtoms = mRequestedAtoms.size();
  int savedDevice;
  cudaCheck(cudaGetDevice(&savedDevice));
  cudaCheck(cudaSetDevice(m_device_id));
  if (!has_gpu_support()) {
    // Clear the previous applied forces
    auto &colvars_applied_force = *(modify_atom_applied_forces());
    // TODO: Why do I need to clean the applied forces manually?
    std::fill(colvars_applied_force.begin(),
              colvars_applied_force.end(),
              cvm::rvector(0, 0, 0));
  } else {
    cudaCheck(cudaMemsetAsync(proxy_atoms_new_colvar_forces_gpu(), 0, 3 * numAtoms * sizeof(double), mStream));
  }
  // Clear the previous bias energy
  mBiasEnergy = 0;
  bool sync = false;
  if (numAtoms > 0) {
    if (!has_gpu_support()) {
      transpose_to_host_rvector(d_mPositions, d_trans_mPositions, numAtoms, mStream);
      if (mClient->requestUpdateAtomTotalForces()) {
        transpose_to_host_rvector(d_mTotalForces, d_trans_mTotalForces, numAtoms, mStream);
      }
      sync = true;
    }
    if (mClient->requestUpdateMasses()) {
      copy_float_to_host_double(d_mMass, d_trans_mMass, numAtoms, mStream);
      sync = true;
    }
    if (mClient->requestUpdateCharges()) {
      copy_float_to_host_double(d_mCharges, d_trans_mCharges, numAtoms, mStream);
      sync = true;
    }
  }
  if (sync) {
    // Check if CUDA kernels are successfully executed
    cudaCheck(cudaPeekAtLastError());
    // Ensure the above kernels are done before the NB forces
    cudaCheck(cudaStreamSynchronize(mStream));
  }
  // Restore the GPU device
  cudaCheck(cudaSetDevice(savedDevice));
}

void colvarproxy_impl::calculate() {
  const int64_t step = mClient->getStep();
  const size_t numAtoms = mRequestedAtoms.size();
  int savedDevice;
  cudaCheck(cudaGetDevice(&savedDevice));
  cudaCheck(cudaSetDevice(m_device_id));
  if (mClient->requestUpdateLattice()) {
    ::copy_DtoH(d_mLattice, h_mLattice, 3*4, mStream);
    if (has_gpu_support()) {
      cudaCheck(cudaEventRecord(get_event(colvarproxy::event_type::update_lattice), mStream));
    }
  }
#if CUDAGM_VERSION >= 3
  // Total forces may be requested also without atoms. They are not available
  // either at the first step after they were requested, because NAMD did not
  // save those of the step before.
  if (mCopyTotalForces && !mClient->isStartupStep()) {
    set_total_forces_valid();
  } else if (total_forces_valid()) {
    set_total_forces_invalid();
  }
#endif
  // The following memcpy operations are supposed to be overlapped with the NB kernel
  if (numAtoms > 0) {
    if (!has_gpu_support()) {
      // Transform the arrays for Colvars
      auto &colvars_pos = *(modify_atom_positions());
      ::copy_DtoH(d_trans_mPositions, colvars_pos.data(), numAtoms, mStream);
      if (mClient->requestUpdateAtomTotalForces()) {
        auto &colvars_total_force = *(modify_atom_total_forces());
        ::copy_DtoH(d_trans_mTotalForces, colvars_total_force.data(), numAtoms, mStream);
      }
    }
    if (mClient->requestUpdateMasses()) {
      auto &colvars_mass = *(modify_atom_masses());
      ::copy_DtoH(d_trans_mMass, colvars_mass.data(), numAtoms, mStream);
    }
    if (mClient->requestUpdateCharges()) {
      auto &colvars_charge  = *(modify_atom_charges());
      ::copy_DtoH(d_trans_mCharges, colvars_charge.data(), numAtoms, mStream);
    }
    if (has_gpu_support()) {
      cudaCheck(cudaEventRecord(get_event(colvarproxy::event_type::copy_atoms), mStream));
    }
  }
  // NOTE: I think the implementation in Colvars will syncrhonize the stream before
  // calculating CVCs anyway, so I can skip it here.
  if (!has_gpu_support()) {
    // Synchronize the stream to make sure the host buffers are ready
    cudaCheck(cudaStreamSynchronize(mStream));
  }
  if (first_timestep) {
    // setup();
    update_target_temperature();
    cvmodule->update_engine_parameters();
    cvmodule->setup_input();
    cvmodule->setup_output();
    // Controller is only available after full startup phase, so now.
    // Node::state is only set on PE 0, but this function runs on the master PE
    // of the GPU (a CudaGlobalMaster simulation has a single process).
    controller = &Node::ObjectOnPe(0)->state->getController();
    first_timestep = false;
  } else {
    if ( step - previous_NAMD_step == 1 ) {
      cvmodule->it++;
      b_simulation_continuing = false;
    } else {
      // Cases covered by this condition:
      // - run 0
      // - beginning of a new run statement
      // The internal counter is not incremented, and the objects are made
      // aware of this via the following flag
      b_simulation_continuing = true;
      // Update NAMD output and restart prefixes
      colvarproxy::set_output_prefix(std::string(simParams->outputFilename));
      colvarproxy::set_restart_output_prefix(std::string(simParams->restartFilename));
      colvarproxy::set_default_restart_frequency(simParams->restartFrequency);
      cvmodule->setup_output();
    }
  }
  previous_NAMD_step = step;
  if (accelMD_enabled()) update_accelMD_info();
  // Run Colvars
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  nvtxRangePushEx(&mEventAttrib);
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  if (cvm::debug()) {
    print_input_atomic_data();
  }
  if (cvmodule->calc() != COLVARS_OK) {
    cvmodule->error("Error in the collective variables module.\n", COLVARS_ERROR);
  }
  if (cvm::debug()) {
    print_output_atomic_data();
  }
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  nvtxRangePop();
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  // Update applied forces. The buffers do not include the atoms added during
  // this step, whose forces can be applied only from the next step.
  if (mAtomsReset) {
    // The atoms in the buffers are not those of Colvars any more
    if (numAtoms > 0) {
      cudaCheck(cudaMemsetAsync(d_mAppliedForces, 0, 3 * numAtoms * sizeof(double), mStream));
    }
  } else if (!has_gpu_support()) {
    auto &colvars_applied_force = *(modify_atom_applied_forces());
    if (numAtoms > 0) {
      ::copy_HtoD(colvars_applied_force.data(), d_trans_mAppliedForces, numAtoms, mStream);
      transpose_from_host_rvector(
        d_mAppliedForces, d_trans_mAppliedForces,
        numAtoms, mStream);
    }
  }
  // NOTE: I think I can skip the syncrhonization here because this client
  //       share the same stream as the CudaGlobalMasterServer object
  // cudaCheck(cudaStreamSynchronize(mStream));
  // NAMD does not destruct GlobalMaster objects, so we must remember
  // to write all output files at the end of a run
  if (step == simParams->N) {
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  nvtxRangePushEx(&mEventAttrib);
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
    post_run();
#ifdef CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  nvtxRangePop();
#endif // CUDAGLOBALMASTERCOLVARS_CUDA_PROFILING
  }
  // Restore the GPU device
  cudaCheck(cudaSetDevice(savedDevice));
  // From now on NAMD asks which forces to save at the end of this step
  if (requestedTotalForcesListUpdate()) mTotalForcesListChanged = false;
  mCopyTotalForces = mSaveTotalForces;
  mTotalForcesSaved = mSaveTotalForces && !mRequestedAtoms.empty();
}

std::ostream & colvarproxy_impl::output_stream(std::string const &output_name,
                                               std::string const description)
{
  if (cvm::debug()) {
    cvmodule->log("Using colvarproxy_namd::output_stream()\n");
  }

  if (!io_available()) {
    cvmodule->error("Error: trying to access an output file/channel "
               "from the wrong thread.\n", COLVARS_BUG_ERROR);
    return *output_stream_error_;
  }

  if (output_streams_.count(output_name) > 0) {
    return *(output_streams_[output_name]);
  }

  backup_file(output_name.c_str());

  output_streams_[output_name] = new ofstream_namd(output_name.c_str(), std::ios::binary);
  if (! output_streams_[output_name]->good()) {
    cvmodule->error("Error: cannot write to "+description+" \""+output_name+"\".\n",
               COLVARS_FILE_ERROR);
  }

  return *(output_streams_[output_name]);
}


int colvarproxy_impl::flush_output_stream(std::string const &output_name)
{
  if (!io_available()) {
    return COLVARS_OK;
  }

  if (output_streams_.count(output_name) > 0) {
    (reinterpret_cast<ofstream_namd *>(output_streams_[output_name]))->flush();
    return COLVARS_OK;
  }

  return cvmodule->error("Error: trying to flush an output file/channel "
                    "that wasn't open.\n", COLVARS_BUG_ERROR);
}


int colvarproxy_impl::flush_output_streams()
{
  if (!io_available()) {
    return COLVARS_OK;
  }

  for (std::map<std::string, std::ostream *>::iterator osi = output_streams_.begin();
       osi != output_streams_.end();
       osi++) {
    (reinterpret_cast<ofstream_namd *>(osi->second))->flush();
  }

  return COLVARS_OK;
}


int colvarproxy_impl::close_output_stream(std::string const &output_name)
{
  if (!io_available()) {
    return cvmodule->error("Error: trying to access an output file/channel "
                      "from the wrong thread.\n", COLVARS_BUG_ERROR);
  }

  if (output_streams_.count(output_name) > 0) {
    (reinterpret_cast<ofstream_namd *>(output_streams_[output_name]))->close();
    delete output_streams_[output_name];
    output_streams_.erase(output_name);
  }

  return COLVARS_OK;
}


int colvarproxy_impl::close_output_streams()
{
  if (! io_available()) {
    return COLVARS_OK;
  }

  for (std::map<std::string, std::ostream *>::iterator osi = output_streams_.begin();
       osi != output_streams_.end();
       osi++) {
    (reinterpret_cast<ofstream_namd *>(osi->second))->close();
  }
  output_streams_.clear();

  return COLVARS_OK;
}


int colvarproxy_impl::backup_file(char const *filename)
{
  if (std::string(filename).rfind(std::string(".colvars.state")) != std::string::npos) {
    NAMD_backup_file(filename, ".old");
  } else {
    NAMD_backup_file(filename, ".BAK");
  }
  return COLVARS_OK;
}

int colvarproxy_impl::run_force_callback()
{
  return colvarproxy::tcl_run_force_callback();
}

int colvarproxy_impl::run_colvar_callback(
                          std::string const &name,
                          std::vector<const colvarvalue *> const &cvc_values,
                          colvarvalue &value)
{
  return colvarproxy::tcl_run_colvar_callback(name, cvc_values, value);
}

int colvarproxy_impl::run_colvar_gradient_callback(
                          std::string const &name,
                          std::vector<const colvarvalue *> const &cvc_values,
                          std::vector<cvm::matrix2d<cvm::real> > &gradient)
{
  return colvarproxy::tcl_run_colvar_gradient_callback(name, cvc_values,
                                                       gradient);
}

void colvarproxy_impl::set_lattice() {
  const cvm::rvector a1(h_mLattice[0], h_mLattice[1], h_mLattice[2]);
  const cvm::rvector a2(h_mLattice[3], h_mLattice[4], h_mLattice[5]);
  const cvm::rvector a3(h_mLattice[6], h_mLattice[7], h_mLattice[8]);
  // NAMD sets the vectors of the non-periodic dimensions to unit vectors, so
  // the periodicity (constant during a simulation) can't be inferred from them
  const Lattice &lattice = simParams->lattice;
  boundaries_.set_boundaries(lattice.a_p(), lattice.b_p(), lattice.c_p(),
                             a1, a2, a3);
}

CudaGlobalMasterColvars::CudaGlobalMasterColvars():
  CudaGlobalMasterClient()
{
  if (CudaGlobalMasterClient::getSimParameters()->colvarsOn) {
    NAMD_die("This plugin is incompatible with the Colvars bundled with NAMD.");
  }
  mImpl = std::make_unique<colvarproxy_impl>(
    CudaGlobalMasterClient::getSimParameters(),
    CudaGlobalMasterClient::getScript());
}

CudaGlobalMasterColvars::~CudaGlobalMasterColvars() {}

void CudaGlobalMasterColvars::initialize(
  const std::vector<std::string>& arguments,
  int deviceID, cudaStream_t stream) {
  CudaGlobalMasterClient::initialize(arguments, deviceID, stream);
  mImpl->initialize_from_cudagm(this, arguments, deviceID, stream);
}

bool CudaGlobalMasterColvars::requestedAtomsChanged()  {
  return mImpl->mRequestsChanged;
}

const std::vector<AtomID>& CudaGlobalMasterColvars::getRequestedTotalForcesAtoms() const {
  return mImpl->mSaveTotalForces ? mImpl->mRequestedAtoms : mEmpty;
}

bool CudaGlobalMasterColvars::requestedTotalForcesAtomsChanged() {
  return mImpl->requestedTotalForcesListUpdate();
}

bool CudaGlobalMasterColvars::requestUpdateMasses() {
  return mImpl->mRequestsChanged;
}

bool CudaGlobalMasterColvars::requestUpdateCharges() {
  return mImpl->mRequestsChanged;
}

#if CUDAGM_VERSION >= 3
void CudaGlobalMasterColvars::setStep(int64_t step, int startup, int doMigration) {
  CudaGlobalMasterClient::setStep(step, startup, doMigration);
#else
void CudaGlobalMasterColvars::setStep(int64_t step) {
  CudaGlobalMasterClient::setStep(step);
#endif
  mImpl->beginStep();
}

void CudaGlobalMasterColvars::calculate() {
  mImpl->calculate();
}

cudaStream_t CudaGlobalMasterColvars::getStream() {
  return mImpl->mStream;
}

bool CudaGlobalMasterColvars::requestUpdateAtomTotalForces() {
  // At the beginning of a step this is about copying the total forces of the
  // last step, after calculate() about saving those of the current step
  return mImpl->mCopyTotalForces;
}

double CudaGlobalMasterColvars::getEnergy() const {
  return mImpl->mBiasEnergy;
}

double* CudaGlobalMasterColvars::getAppliedForces() const {
  return mImpl->d_mAppliedForces;
}

double* CudaGlobalMasterColvars::getPositions() {
  return mImpl->d_mPositions;
}

float* CudaGlobalMasterColvars::getMasses() {
  return mImpl->d_mMass;
}

float* CudaGlobalMasterColvars::getCharges() {
  return mImpl->d_mCharges;
}

double* CudaGlobalMasterColvars::getTotalForces() {
  return mImpl->d_mTotalForces;
}

double* CudaGlobalMasterColvars::getLattice() {
  return mImpl->d_mLattice;
}

const std::vector<AtomID>& CudaGlobalMasterColvars::getRequestedAtoms() const {
  return mImpl->mRequestedAtoms;
}

void CudaGlobalMasterColvars::onBuffersUpdated() {
  mImpl->onBuffersUpdated();
}

int CudaGlobalMasterColvars::updateFromTCLCommand(const std::vector<std::string>& arguments) {
  mTCLResult.clear();
  if (!mImpl->script || !mImpl->cvmodule) {
    mTCLResult = "Error: the Colvars scripting interface is not available.\n";
    return TCL_ERROR;
  }
  // Prepare the arguments
  const int objc = arguments.size();
  unsigned char** objv = new unsigned char*[objc];
  for (int i = 0; i < objc; ++i) {
    const int len = std::strlen(arguments[i].c_str());
    objv[i] = new unsigned char[len + 1];
    std::strncpy(reinterpret_cast<char*>(objv[i]),
                 arguments[i].c_str(), len + 1);
    objv[i][len] = '\0';
  }
  // Clear the errors of previous commands, as tcl_run_colvarscript_command does
  mImpl->cvmodule->clear_error();
  // Call Colvars scripting interface (objv[0] is the name of this client)
  const int error_code = mImpl->script->run(objc-1, objv+1);
  // NAMD needs to know whether there are atoms before the first step of a run.
  // The atoms remain marked as changed, for beginStep() to update the buffers.
  mImpl->updateRequests();
  // Return the error messages and the result whether or not the command
  // succeeded, so that a failed command reports why
  mTCLResult = mImpl->get_error_msgs() + mImpl->script->str_result();
  // Cleanups
  for (int i = 0; i < objc; ++i) {
    delete[] objv[i];
  }
  delete[] objv;
  return (error_code == COLVARSCRIPT_OK) ? TCL_OK : TCL_ERROR;
}

Molecule* CudaGlobalMasterColvars::getNAMDMolecule() const {
  return getMolecule();
}

#endif // defined (NAMD_CUDA) || defined (NAMD_HIP)
