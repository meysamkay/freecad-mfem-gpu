/* SPDX-License-Identifier: MIT */
#include "user_operator_v1.h"

#include <math.h>

#ifndef MFG_FIXTURE_OPERATOR_ABI_VERSION
#define MFG_FIXTURE_OPERATOR_ABI_VERSION MFG_USER_OPERATOR_ABI_V1
#endif

/* Parameters: direction XYZ, axial and transverse stiffness in N/mm.
 * DOFs: node 0 XYZ and node 1 XYZ, in mm. Outputs are forces in N. */
static int32_t apply(const double *parameters, const double *input, double *output) {
  const double norm = hypot(hypot(parameters[0], parameters[1]), parameters[2]);
  const double axial = parameters[3], transverse = parameters[4];
  if (!isfinite(norm) || !(norm > 0.) || !(axial >= 0.) || !(transverse >= 0.))
    return MFG_USER_OPERATOR_INVALID_INPUT;
  double axis[3], relative[3], stretch = 0.;
  for (int d = 0; d < 3; ++d) {
    axis[d] = parameters[d] / norm;
    relative[d] = input[d + 3] - input[d];
    stretch += relative[d] * axis[d];
  }
  for (int d = 0; d < 3; ++d) {
    output[d + 3] = transverse * relative[d] + (axial - transverse) * stretch * axis[d];
    output[d] = -output[d + 3];
  }
  return MFG_USER_OPERATOR_OK;
}

const mfg_user_operator_descriptor_v1 *mfg_get_user_operator_v1(void) {
  static const mfg_user_operator_descriptor_v1 descriptor = {
      MFG_FIXTURE_OPERATOR_ABI_VERSION,
      sizeof(mfg_user_operator_descriptor_v1),
      MFG_USER_OPERATOR_CPU,
      5,
      6,
      "fixture.transverse_connector.1",
      apply};
  return &descriptor;
}
