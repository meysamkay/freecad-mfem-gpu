/* SPDX-License-Identifier: MIT */
#ifndef MFG_USER_MATERIAL_V1_H
#define MFG_USER_MATERIAL_V1_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define MFG_USER_MATERIAL_ABI_V1 1u
#define MFG_USER_MATERIAL_V1_SYMBOL "mfg_get_user_material_v1"
#define MFG_USER_MATERIAL_CPU 1u
/* Reserved for capability queries. Version 1 callbacks accept host memory only. */
#define MFG_USER_MATERIAL_CUDA 2u

enum {
  MFG_USER_MATERIAL_OK = 0,
  MFG_USER_MATERIAL_INVALID_INPUT = 1,
  MFG_USER_MATERIAL_EVALUATION_FAILED = 2
};

/* Small-strain tensors use xx, yy, zz, xy, xz, yz and tensor shears.
 * Strain and its direction are dimensionless. Stress and tangent action use MPa.
 * Parameter and state layouts are defined by the material. */
typedef struct {
  const double *parameters;
  const double *committed_state;
  double strain[6];
  double strain_direction[6];
  double time_increment_s;
} mfg_user_material_input_v1;

typedef struct {
  double stress_MPa[6];
  double tangent_action_MPa[6];
  double *trial_state;
} mfg_user_material_output_v1;

/* Borrow caller-owned host buffers for the duration of the call. Array lengths
 * are the descriptor counts. A zero count permits a null pointer. Leave the
 * committed state and pointer fields unchanged. Fill every output on success.
 * The tangent is taken at fixed committed state and time increment.
 * Return a status code and do not propagate exceptions across the C boundary. */
typedef int32_t (*mfg_user_material_evaluate_v1)(const mfg_user_material_input_v1 *,
                                                 mfg_user_material_output_v1 *);

typedef struct {
  uint32_t abi_version;
  uint32_t struct_size;
  uint32_t supported_devices;
  uint32_t parameter_count;
  uint32_t state_components;
  const char *material_id;
  mfg_user_material_evaluate_v1 evaluate;
} mfg_user_material_descriptor_v1;

/* The descriptor, material ID and callback remain valid while the library is loaded. */
const mfg_user_material_descriptor_v1 *mfg_get_user_material_v1(void);

#ifdef __cplusplus
}
#endif

#endif
