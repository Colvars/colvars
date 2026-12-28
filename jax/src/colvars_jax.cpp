// -*- c++ -*-

// This file is part of the Collective Variables module (Colvars).
// The original version of Colvars and its updates are located at:
// https://github.com/Colvars/colvars
// Please update all Colvars source files before making any changes.
// If you wish to distribute your changes, please submit them to the
// Colvars repository at GitHub.

// XLA FFI handlers and C functions (called through ctypes) of the JAX interface

#include <dlfcn.h>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <cstdlib>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

#include "xla/ffi/api/ffi.h"

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarscript.h"

#include "colvarproxy_jax.h"

namespace ffi = xla::ffi;

namespace {

/// The few functions of the CUDA driver API that are needed. They are loaded at run time, so that
/// the library can be built without CUDA, and works with any CUDA version used by JAX.
struct cuda_driver {
  using result = int;
  using stream = void *;
  using context = void *;
  using deviceptr = unsigned long long;
  using host_fn = void (*)(void *);

  result (*MemHostAlloc)(void **, size_t, unsigned int) = nullptr;
  result (*MemFreeHost)(void *) = nullptr;
  result (*MemcpyDtoHAsync)(void *, deviceptr, size_t, stream) = nullptr;
  result (*MemcpyHtoDAsync)(deviceptr, void const *, size_t, stream) = nullptr;
  result (*LaunchHostFunc)(stream, host_fn, void *) = nullptr;
  result (*StreamGetCtx)(stream, context *) = nullptr;
  result (*CtxPushCurrent)(context) = nullptr;
  result (*CtxPopCurrent)(context *) = nullptr;
  result (*CtxSynchronize)() = nullptr;
  bool loaded = false;

  // Optional: operations of a stream on a 32-bit value in host memory
  result (*StreamWriteValue32)(stream, deviceptr, std::uint32_t, unsigned int) = nullptr;
  result (*StreamWaitValue32)(stream, deviceptr, std::uint32_t, unsigned int) = nullptr;
  result (*MemHostGetDevicePointer)(deviceptr *, void *, unsigned int) = nullptr;

  cuda_driver()
  {
    void *lib = dlopen("libcuda.so.1", RTLD_NOW | RTLD_LOCAL);
    if (!lib) return;
    loaded = true;
    auto const load = [&](auto &f, char const *name) {
      f = reinterpret_cast<std::decay_t<decltype(f)>>(dlsym(lib, name));
      loaded = loaded && f;
    };
    load(MemHostAlloc, "cuMemHostAlloc");
    load(MemFreeHost, "cuMemFreeHost");
    load(MemcpyDtoHAsync, "cuMemcpyDtoHAsync_v2");
    load(MemcpyHtoDAsync, "cuMemcpyHtoDAsync_v2");
    load(LaunchHostFunc, "cuLaunchHostFunc");
    load(StreamGetCtx, "cuStreamGetCtx");
    load(CtxPushCurrent, "cuCtxPushCurrent_v2");
    load(CtxPopCurrent, "cuCtxPopCurrent_v2");
    load(CtxSynchronize, "cuCtxSynchronize");
    bool const required = loaded;
    load(StreamWriteValue32, "cuStreamWriteValue32_v2");
    load(StreamWaitValue32, "cuStreamWaitValue32_v2");
    load(MemHostGetDevicePointer, "cuMemHostGetDevicePointer_v2");
    if (!loaded || std::getenv("COLVARS_JAX_HOST_FUNC")) StreamWaitValue32 = nullptr;
    loaded = required;
  }

  static cuda_driver &get()
  {
    static cuda_driver driver;
    return driver;
  }
};


/// Runs functions on a thread when the GPU reaches them, like cuLaunchHostFunc(), but with much
/// less delay (a few microseconds instead of more than 100): the stream writes the number of the
/// step to host memory, where this thread polls it, and then waits for the thread's answer.
/// One CPU core is busy while steps are queued; the thread sleeps otherwise.
class gpu_worker {
public:
  using function = void (*)(void *);

  /// \param flags Two values in pinned memory, for the request and the answer
  gpu_worker(std::uint32_t *flags, cuda_driver::deviceptr flags_gpu, void *arg)
    : request(reinterpret_cast<std::atomic<std::uint32_t> *>(flags)),
      answer(reinterpret_cast<std::atomic<std::uint32_t> *>(flags) + stride),
      request_gpu(flags_gpu), answer_gpu(flags_gpu + stride * sizeof(std::uint32_t)), arg(arg)
  {
    request->store(0);
    answer->store(0);
    thread = std::thread([this]() { work(); });
  }

  /// The GPU must have completed all steps
  ~gpu_worker()
  {
    {
      std::lock_guard<std::mutex> lock(mutex);
      stop = true;
    }
    wake.notify_one();
    thread.join();
  }

  /// Enqueue f(arg) on the stream; returns a CUDA error code
  int launch(cuda_driver::stream stream, function f)
  {
    auto &cuda = cuda_driver::get();
    std::uint32_t const number = ++last_launched;
    int const code = cuda.StreamWriteValue32(stream, request_gpu, number, 0);
    if (code != 0) {
      --last_launched;
      return code;
    }
    {
      std::lock_guard<std::mutex> lock(mutex);
      queue.push_back(f);
    }
    wake.notify_one();
    return cuda.StreamWaitValue32(stream, answer_gpu, number, 0 /* greater or equal, cyclic */);
  }

  /// Distance between the two values, on separate cache lines
  static constexpr size_t stride = 64 / sizeof(std::uint32_t);

private:
  void work()
  {
    for (std::uint32_t number = 1;; number++) {
      function f;
      {
        std::unique_lock<std::mutex> lock(mutex);
        wake.wait(lock, [this]() { return stop || !queue.empty(); });
        if (queue.empty()) return;
        f = queue.front();
        queue.pop_front();
      }
      // Poll without pause at first, then give up the CPU: the GPU may be far from this step
      auto const start = std::chrono::steady_clock::now();
      for (unsigned int i = 1; request->load(std::memory_order_acquire) != number; i++) {
        if (i % 1024 == 0 &&
            std::chrono::steady_clock::now() - start > std::chrono::milliseconds(20)) {
          std::this_thread::sleep_for(std::chrono::microseconds(50));
        }
      }
      f(arg);
      answer->store(number, std::memory_order_release);
    }
  }

  std::atomic<std::uint32_t> *request, *answer;
  cuda_driver::deviceptr request_gpu, answer_gpu;
  void *arg;
  std::uint32_t last_launched = 0;
  std::deque<function> queue;
  bool stop = false;
  std::mutex mutex;
  std::condition_variable wake;
  std::thread thread;
};


/// A Colvars object, and its buffers for exchanges with the GPU
struct instance {
  std::unique_ptr<colvarproxy_jax> proxy;

  /// Pinned host memory: input followed by output, sized for double precision
  void *pinned = nullptr;
  size_t pinned_input_bytes = 0;
  cuda_driver::context ctx = nullptr;

  /// Null if the driver lacks the functions for it: cuLaunchHostFunc() is used then
  std::unique_ptr<gpu_worker> worker;

  std::vector<unsigned char> state_buffer;

  ~instance()
  {
    if (pinned) {
      auto &cuda = cuda_driver::get();
      if (cuda.CtxPushCurrent(ctx) == 0) {
        cuda.CtxSynchronize(); // Steps may still be queued on the GPU
        worker.reset();
        cuda.MemFreeHost(pinned);
        cuda.CtxPopCurrent(nullptr);
      }
    }
  }

  template <typename T> static void run_step(void *self_ptr)
  {
    auto *self = static_cast<instance *>(self_ptr);
    auto *in = static_cast<T const *>(self->pinned);
    auto *out = reinterpret_cast<T *>(static_cast<char *>(self->pinned) + self->pinned_input_bytes);
    // Errors are stored in the proxy object, and reported by the next call or by Python
    self->proxy->step<T>(in, out);
  }
};


std::mutex instances_mutex;

/// Never destroyed: at exit the CUDA driver may be gone already (Python deletes the objects before)
std::unordered_map<std::int64_t, std::shared_ptr<instance>> &instances =
  *(new std::unordered_map<std::int64_t, std::shared_ptr<instance>>);

std::int64_t next_handle = 1;

/// Errors raised when there is no object to hold them
thread_local std::string global_error;


std::shared_ptr<instance> find_instance(std::int64_t handle)
{
  std::lock_guard<std::mutex> lock(instances_mutex);
  auto const it = instances.find(handle);
  return it == instances.end() ? nullptr : it->second;
}


ffi::Error check_arguments(instance const *self, ffi::AnyBuffer const &in,
                           ffi::Result<ffi::AnyBuffer> &out)
{
  if (!self) {
    return ffi::Error(ffi::ErrorCode::kFailedPrecondition,
                      "Colvars: this object was already closed");
  }
  if (in.element_type() != out->element_type() ||
      (in.element_type() != ffi::DataType::F32 && in.element_type() != ffi::DataType::F64)) {
    return ffi::Error(ffi::ErrorCode::kInvalidArgument, "Colvars: unsupported data type");
  }
  if (in.element_count() != self->proxy->input_size() ||
      out->element_count() != self->proxy->output_size()) {
    return ffi::Error(ffi::ErrorCode::kInvalidArgument, "Colvars: wrong array sizes");
  }
  return ffi::Error::Success();
}


ffi::Error step_cpu(ffi::AnyBuffer in, ffi::Result<ffi::AnyBuffer> out, std::int64_t handle)
{
  auto const self = find_instance(handle);
  if (ffi::Error err = check_arguments(self.get(), in, out); err.failure()) return err;
  int const code = in.element_type() == ffi::DataType::F64 ?
    self->proxy->step(static_cast<double const *>(in.untyped_data()),
                      static_cast<double *>(out->untyped_data())) :
    self->proxy->step(static_cast<float const *>(in.untyped_data()),
                      static_cast<float *>(out->untyped_data()));
  if (code != COLVARS_OK) {
    return ffi::Error(ffi::ErrorCode::kInternal, "Colvars: " + self->proxy->error_message());
  }
  return ffi::Error::Success();
}


/// Enqueue the copies and the computation on the stream, without waiting for their completion
ffi::Error step_cuda(void *stream, ffi::AnyBuffer in, ffi::Result<ffi::AnyBuffer> out,
                     std::int64_t handle)
{
  auto const self = find_instance(handle);
  if (ffi::Error err = check_arguments(self.get(), in, out); err.failure()) return err;

  auto &cuda = cuda_driver::get();
  if (!cuda.loaded) {
    return ffi::Error(ffi::ErrorCode::kUnavailable, "Colvars: cannot load the CUDA driver");
  }

  cuda_driver::context ctx = nullptr;
  int code = cuda.StreamGetCtx(stream, &ctx);
  if (code == 0) code = cuda.CtxPushCurrent(ctx);
  if (code != 0) {
    return ffi::Error(ffi::ErrorCode::kInternal, "Colvars: CUDA error " + std::to_string(code));
  }

  if (!self->pinned) {
    self->pinned_input_bytes = self->proxy->input_size() * sizeof(double);
    self->ctx = ctx;
    // ... followed by the two values for the worker, aligned on cache lines
    size_t const flags_offset =
      (self->pinned_input_bytes + self->proxy->output_size() * sizeof(double) + 63) / 64 * 64;
    code = cuda.MemHostAlloc(&self->pinned, flags_offset + 128, 0);
    if (code != 0) self->pinned = nullptr;
    cuda_driver::deviceptr pinned_gpu = 0;
    if (code == 0 && cuda.StreamWaitValue32 &&
        cuda.MemHostGetDevicePointer(&pinned_gpu, self->pinned, 0) == 0) {
      auto *flags = reinterpret_cast<std::uint32_t *>(static_cast<char *>(self->pinned) +
                                                      flags_offset);
      self->worker = std::make_unique<gpu_worker>(flags, pinned_gpu + flags_offset, self.get());
    }
  }

  // All steps use the same host memory: their operations are ordered, because the positions at
  // each step depend on the forces from the previous one
  void *host_out = static_cast<char *>(self->pinned) + self->pinned_input_bytes;
  auto const in_ptr = reinterpret_cast<cuda_driver::deviceptr>(in.untyped_data());
  auto const out_ptr = reinterpret_cast<cuda_driver::deviceptr>(out->untyped_data());
  auto const run = in.element_type() == ffi::DataType::F64 ? &instance::run_step<double>
                                                           : &instance::run_step<float>;
  if (code == 0) code = cuda.MemcpyDtoHAsync(self->pinned, in_ptr, in.size_bytes(), stream);
  if (code == 0) {
    code = self->worker ? self->worker->launch(stream, run)
                        : cuda.LaunchHostFunc(stream, run, self.get());
  }
  if (code == 0) code = cuda.MemcpyHtoDAsync(out_ptr, host_out, out->size_bytes(), stream);

  cuda.CtxPopCurrent(nullptr);
  if (code != 0) {
    return ffi::Error(ffi::ErrorCode::kInternal, "Colvars: CUDA error " + std::to_string(code));
  }
  return ffi::Error::Success();
}

} // namespace


XLA_FFI_DEFINE_HANDLER_SYMBOL(colvars_jax_step_cpu, step_cpu,
                              ffi::Ffi::Bind()
                                .Arg<ffi::AnyBuffer>()
                                .Ret<ffi::AnyBuffer>()
                                .Attr<std::int64_t>("handle"));

XLA_FFI_DEFINE_HANDLER_SYMBOL(colvars_jax_step_cuda, step_cuda,
                              ffi::Ffi::Bind()
                                .Ctx<ffi::PlatformStream<void *>>()
                                .Arg<ffi::AnyBuffer>()
                                .Ret<ffi::AnyBuffer>()
                                .Attr<std::int64_t>("handle"));


// C functions. Those returning int give 0 on success; see colvars_jax_error() otherwise.
// Except for creation and deletion, the caller must first wait for all steps to complete.

extern "C" {

/// Version of the Colvars library, e.g. "2026-12-23"
char const *colvars_jax_colvars_version()
{
  return COLVARS_VERSION;
}


std::int64_t colvars_jax_create(std::int64_t num_atoms, double const *masses,
                                double const *charges, double temperature, double timestep,
                                std::uint64_t seed, char const *output_prefix,
                                char const *log_file)
{
  auto self = std::make_shared<instance>();
  self->proxy = std::make_unique<colvarproxy_jax>(num_atoms, masses, charges, temperature,
                                                  timestep, seed, log_file);
  self->proxy->set_output_prefix(output_prefix);
  self->proxy->cvmodule->setup_output();
  if (self->proxy->error_message().size()) {
    global_error = self->proxy->error_message();
    return 0;
  }
  std::lock_guard<std::mutex> lock(instances_mutex);
  instances[next_handle] = std::move(self);
  return next_handle++;
}


void colvars_jax_delete(std::int64_t handle)
{
  std::shared_ptr<instance> self;
  {
    std::lock_guard<std::mutex> lock(instances_mutex);
    auto const it = instances.find(handle);
    if (it == instances.end()) return;
    self = std::move(it->second);
    instances.erase(it);
  }
}


char const *colvars_jax_error(std::int64_t handle)
{
  auto const self = find_instance(handle);
  return self ? self->proxy->error_message().c_str() : global_error.c_str();
}


void colvars_jax_clear_error(std::int64_t handle)
{
  if (auto const self = find_instance(handle)) self->proxy->clear_error();
}


int colvars_jax_config(std::int64_t handle, char const *config)
{
  auto const self = find_instance(handle);
  if (!self) return COLVARS_ERROR;
  std::lock_guard<std::mutex> lock(self->proxy->mutex);
  int code = self->proxy->cvmodule->read_config_string(config);
  if (code == COLVARS_OK) code |= self->proxy->check_charges();
  return code | self->proxy->cvmodule->get_error();
}


/// Get the zero-based indices of the atoms, and forbid requesting others; returns their number
std::int64_t colvars_jax_atoms(std::int64_t handle, int *ids)
{
  auto const self = find_instance(handle);
  if (!self) return -1;
  auto const &atom_ids = self->proxy->atom_ids();
  if (ids) {
    std::copy(atom_ids.begin(), atom_ids.end(), ids);
    self->proxy->freeze_atoms();
  }
  return atom_ids.size();
}


/// Run a scripting command, e.g. {"cv", "colvar", "d", "value"}; the result or the error message
/// is returned by colvars_jax_script_result()
int colvars_jax_script(std::int64_t handle, int argc, unsigned char *const argv[])
{
  auto const self = find_instance(handle);
  if (!self) return COLVARS_ERROR;
  std::lock_guard<std::mutex> lock(self->proxy->mutex);
  return run_colvarscript_command(self->proxy.get(), argc, argv);
}


char const *colvars_jax_script_result(std::int64_t handle)
{
  auto const self = find_instance(handle);
  return self ? get_colvarscript_result(self->proxy.get()) : "";
}


double colvars_jax_energy(std::int64_t handle)
{
  auto const self = find_instance(handle);
  return self ? self->proxy->energy() : 0.0;
}


std::int64_t colvars_jax_current_step(std::int64_t handle)
{
  auto const self = find_instance(handle);
  return self ? static_cast<std::int64_t>(self->proxy->cvmodule->step_absolute()) : -1;
}


/// Write the state in binary format to memory; returns its size
std::int64_t colvars_jax_get_state(std::int64_t handle, unsigned char const **data)
{
  auto const self = find_instance(handle);
  if (!self) return -1;
  std::lock_guard<std::mutex> lock(self->proxy->mutex);
  self->state_buffer.clear();
  if (self->proxy->cvmodule->write_state_buffer(self->state_buffer) != COLVARS_OK) return -1;
  *data = self->state_buffer.data();
  return self->state_buffer.size();
}


int colvars_jax_set_state(std::int64_t handle, std::int64_t size, unsigned char *data)
{
  auto const self = find_instance(handle);
  if (!self) return COLVARS_ERROR;
  std::lock_guard<std::mutex> lock(self->proxy->mutex);
  int code = self->proxy->cvmodule->set_input_state_buffer(size, data);
  code |= self->proxy->cvmodule->setup_input();
  self->proxy->set_restarted();
  return code | self->proxy->cvmodule->get_error();
}


/// Load a state file, text or binary, as written by any engine
int colvars_jax_load_state_file(std::int64_t handle, char const *path)
{
  auto const self = find_instance(handle);
  if (!self) return COLVARS_ERROR;
  std::lock_guard<std::mutex> lock(self->proxy->mutex);
  int code = self->proxy->set_input_prefix(path);
  code |= self->proxy->cvmodule->setup_input();
  self->proxy->set_restarted();
  return code | self->proxy->cvmodule->get_error();
}


/// Copy the unwrapped positions to (get = 1) or from the given array; returns the number of atoms
/// (zero before the first step)
std::int64_t colvars_jax_unwrapped_positions(std::int64_t handle, int get, double *x)
{
  auto const self = find_instance(handle);
  if (!self) return -1;
  auto &positions = self->proxy->unwrapped_positions();
  if (!get) positions.resize(self->proxy->atom_ids().size());
  for (size_t i = 0; x && i < positions.size(); i++) {
    if (get) {
      for (int j = 0; j < 3; j++) x[3*i+j] = positions[i][j];
    } else {
      positions[i] = cvm::rvector(x[3*i], x[3*i+1], x[3*i+2]);
    }
  }
  return positions.size();
}


/// Write the final output files
int colvars_jax_write_output(std::int64_t handle)
{
  auto const self = find_instance(handle);
  if (!self) return COLVARS_ERROR;
  std::lock_guard<std::mutex> lock(self->proxy->mutex);
  return self->proxy->post_run();
}

}
