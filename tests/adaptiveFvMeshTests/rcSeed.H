#ifndef RC_SEED_H
#define RC_SEED_H

#include "Pstream.H"
#include "clock.H"
#include <cstdlib>
#include <string>

// Unless RC_PARAMS says otherwise, few enough scenarios per property for a
// whole test driver run to fit the CI timeout; and all processors must draw
// the same scenarios, so the master picks the seed
inline void shareRcSeed() {
  using namespace Foam;
  const char *env = std::getenv("RC_PARAMS");
  std::string params = env ? env : "";
  if (params.find("max_success=") == std::string::npos) {
    params += (params.empty() ? "" : " ") + std::string("max_success=20");
  }
  if (!Pstream::parRun() || params.find("seed=") != std::string::npos) {
    setenv("RC_PARAMS", params.c_str(), 1);
    return;
  }
  label seed = Pstream::master() ? label(clock::getTime() % 1000000) : 0;
  reduce(seed, sumOp<label>());
  params += (params.empty() ? "" : " ") + std::string("seed=") +
            std::to_string(seed);
  setenv("RC_PARAMS", params.c_str(), 1);
}

#endif
