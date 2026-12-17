#ifndef RC_SEED_H
#define RC_SEED_H

#include "Pstream.H"
#include "clock.H"
#include <cstdlib>
#include <string>

// All processors must draw the same rapidcheck scenarios: unless RC_PARAMS
// names a seed, set one chosen on the master
inline void shareRcSeed() {
  using namespace Foam;
  if (!Pstream::parRun()) {
    return;
  }
  const char *env = std::getenv("RC_PARAMS");
  std::string params = env ? env : "";
  if (params.find("seed=") != std::string::npos) {
    return;
  }
  label seed = Pstream::master() ? label(clock::getTime() % 1000000) : 0;
  reduce(seed, sumOp<label>());
  params += (params.empty() ? "" : " ") + std::string("seed=") +
            std::to_string(seed);
  setenv("RC_PARAMS", params.c_str(), 1);
}

#endif
