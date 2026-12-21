// Local progress_bar shim. Forwards to the glmbayesCore C API already
// wrapped by lmecore::progress_bar().

#include "progress_utils.h"
#include "glmbayesCore_calls.h"

namespace glmbayes {
namespace progress {

void progress_bar(double x, double N, const std::string& prefix) {
  lmecore::progress_bar(x, N, prefix);
}

void progress_bar_finish(bool newline) {
  lmecore::progress_bar_finish(newline);
}

}  // namespace progress
}  // namespace glmbayes
