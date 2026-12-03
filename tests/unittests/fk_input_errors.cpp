// Each invalid fk configuration below must be refused with its message, and the valid ones
// that differ from them only in that keyword must be accepted.  The engines stop at the first
// error, so only a library test can check every refusal in one run.

#include <iostream>
#include <string>
#include <vector>

#include "colvarmodule.h"
#include "colvarproxy.h"
#include "colvarproxy_stub.h"


static std::string const distance_cv = R"(
colvar {
  name d
  width 0.5
  extendedLagrangian on
  extendedFluctuation 0.1
  extendedTemp 300.0
  distance {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
  }
}
)";

static std::string dihedral_cv(std::string const &boundaries)
{
  return R"(
colvar {
  name phi
  width 5.0
  extendedLagrangian on
  extendedFluctuation 5.0
  extendedTemp 300.0
  )" + boundaries + R"(
  dihedral {
    group1 { atomNumbers 1 }
    group2 { atomNumbers 2 }
    group3 { atomNumbers 3 }
    group4 { atomNumbers 4 }
  }
}
)";
}

static std::string fk_on(std::string const &colvars, std::string const &keywords)
{
  return "fk {\n  colvars " + colvars + "\n  " + keywords + "\n}\n";
}


struct fk_case {
  std::string name;
  std::string config;
  std::string message;  // empty: the configuration must be accepted
};


int main(int argc, char *argv[])
{
  colvarproxy_stub *proxy = new colvarproxy_stub();
  proxy->set_unit_system("real", false);
  colvarmodule *cvmodule = proxy->cvmodule;

  std::string const d = distance_cv;
  std::string const sigma = "sigma0 0.1\n  sigmaMin 0.1";
  std::string const valid = d + fk_on("d", sigma);

  std::vector<fk_case> const cases = {
    {"valid", valid, ""},
    {"pace", d + fk_on("d", sigma + "\n  pace 0"), "FK: pace must be > 0."},
    {"refreshStride", d + fk_on("d", sigma + "\n  refreshStride 0"), "FK: refreshStride must be > 0."},
    {"timeStepFactor", d + fk_on("d", sigma + "\n  timeStepFactor 2\n  pace 3\n  refreshStride 10"),
     "must be multiples of timeStepFactor (2)"},
    {"thresh", d + fk_on("d", sigma + "\n  thresh 0"), "FK: thresh must be finite and > 0."},
    {"nsigmaCut", d + fk_on("d", sigma + "\n  nsigmaCut 0"), "FK: nsigmaCut must be finite and > 0."},
    {"biasFactor", d + fk_on("d", sigma + "\n  biasFactor 0.5"), "FK: biasFactor must be >= 1.0"},
    {"historyFreq valid", d + fk_on("d", sigma + "\n  CZARestimator on\n  outputFreq 10\n  historyFreq 20"), ""},
    {"historyFreq negative", d + fk_on("d", sigma + "\n  CZARestimator on\n  historyFreq -10"),
     "FK: historyFreq must be >= 0."},
    {"historyFreq without CZAR", d + fk_on("d", sigma + "\n  CZARestimator off\n  historyFreq 100"),
     "FK: historyFreq requires CZARestimator on."},
    {"historyFreq multiple", d + fk_on("d", sigma + "\n  CZARestimator on\n  outputFreq 10\n  historyFreq 15"),
     "must be a multiple of outputFreq (10)"},
    {"sigmaMaxFactor", d + fk_on("d", sigma + "\n  sigmaMaxFactor 0.5"), "FK: sigmaMaxFactor must be finite and >= 1."},
    {"nlistSkin", d + fk_on("d", sigma + "\n  nlistSkin 0"), "FK: nlistSkin must be finite and > 0."},
    {"z0SampleCap", d + fk_on("d", sigma + "\n  z0SampleCap 3"), "FK: z0SampleCap must be 0 (all kernel centers) or at least"},
    {"adaptiveSigmaStride", d + fk_on("d", "adaptiveSigmaStride 0"), "FK: adaptiveSigmaStride must be > 0."},
    {"stepZeroData", d + fk_on("d", "stepZeroData on"), "FK: stepZeroData requires sigma0"},
    {"periodic valid", dihedral_cv("") + fk_on("phi", "sigma0 5.0"), ""},
    {"sigma0 periodic", dihedral_cv("") + fk_on("phi", "sigma0 100.0"), "FK: sigma0[0]=100 exceeds 0.25*period"},
    {"periodic window valid", dihedral_cv("lowerBoundary -180.0\n  upperBoundary 0.0") + fk_on("phi", "sigma0 5.0"), ""},
    {"periodic window", dihedral_cv("lowerBoundary -180.0\n  upperBoundary 10.0") + fk_on("phi", "sigma0 5.0"),
     "more than half its period"},
    {"valid again", valid, ""},
  };

  int retval = 0;
  for (auto const &c : cases) {
    cvmodule->reset();
    int const err = cvmodule->read_config_string(c.config);
    std::string const msgs = proxy->get_error_msgs();
    if (c.message.empty()) {
      if (err != COLVARS_OK) {
        std::cerr << "Error: case \"" << c.name << "\" was refused:\n" << msgs << "\n";
        retval = 1;
      }
    } else if (err == COLVARS_OK) {
      std::cerr << "Error: case \"" << c.name << "\" was accepted.\n";
      retval = 1;
    } else if (msgs.find(c.message) == std::string::npos) {
      std::cerr << "Error: case \"" << c.name << "\" was refused without the message \"" << c.message
                << "\"; the messages were:\n" << msgs << "\n";
      retval = 1;
    }
  }

  delete proxy;
  return retval;
}
