/* SPDX-License-Identifier: MIT */
#include "user_material_v1.h"

#include <math.h>

#ifndef MFG_FIXTURE_ABI_VERSION
#define MFG_FIXTURE_ABI_VERSION MFG_USER_MATERIAL_ABI_V1
#endif

/* One deviatoric Maxwell branch plus equilibrium elasticity.
 * Parameters are K, G_eq, G_branch in MPa and relaxation time in seconds.
 * State is the previous six total strains and six branch stresses. */
static int32_t evaluate(const mfg_user_material_input_v1 *input,
                        mfg_user_material_output_v1 *output) {
  const double bulk = input->parameters[0], equilibrium = input->parameters[1];
  const double branch = input->parameters[2], tau = input->parameters[3];
  if (!(bulk > 0.) || !(equilibrium >= 0.) || !(branch > 0.) || !(tau > 0.))
    return MFG_USER_MATERIAL_INVALID_INPUT;

  const double ratio = input->time_increment_s / tau;
  const double decay = exp(-ratio);
  const double ramp = ratio > 0. ? -expm1(-ratio) / ratio : 1.;
  const double trace = input->strain[0] + input->strain[1] + input->strain[2];
  const double old_trace =
      input->committed_state[0] + input->committed_state[1] + input->committed_state[2];
  const double direction_trace =
      input->strain_direction[0] + input->strain_direction[1] + input->strain_direction[2];
  for (int i = 0; i < 6; ++i) {
    const double current = input->strain[i] - (i < 3 ? trace / 3. : 0.);
    const double previous = input->committed_state[i] - (i < 3 ? old_trace / 3. : 0.);
    const double direction = input->strain_direction[i] - (i < 3 ? direction_trace / 3. : 0.);
    const double overstress =
        decay * input->committed_state[6 + i] + 2. * branch * ramp * (current - previous);
    output->stress_MPa[i] = (i < 3 ? bulk * trace : 0.) + 2. * equilibrium * current + overstress;
    output->tangent_action_MPa[i] =
        (i < 3 ? bulk * direction_trace : 0.) + 2. * (equilibrium + branch * ramp) * direction;
    output->trial_state[i] = input->strain[i];
    output->trial_state[6 + i] = overstress;
  }
  return MFG_USER_MATERIAL_OK;
}

const mfg_user_material_descriptor_v1 *mfg_get_user_material_v1(void) {
  static const mfg_user_material_descriptor_v1 descriptor = {
      MFG_FIXTURE_ABI_VERSION,
      sizeof(mfg_user_material_descriptor_v1),
      MFG_USER_MATERIAL_CPU,
      4,
      12,
      "fixture.maxwell.1",
      evaluate};
  return &descriptor;
}
