/* SPDX-License-Identifier: MIT */
#ifndef MFG_USER_OPERATOR_V1_H
#define MFG_USER_OPERATOR_V1_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define MFG_USER_OPERATOR_ABI_V1 1u
#define MFG_USER_OPERATOR_V1_SYMBOL "mfg_get_user_operator_v1"
#define MFG_USER_OPERATOR_CPU 1u
/* Reserved for capability queries. Version 1 callbacks accept host memory only. */
#define MFG_USER_OPERATOR_CUDA 2u

enum {
  MFG_USER_OPERATOR_OK = 0,
  MFG_USER_OPERATOR_INVALID_INPUT = 1,
  MFG_USER_OPERATOR_ACTION_FAILED = 2
};

/* A square, linear local action. The descriptor specifies parameter and
 * vector lengths. The extension defines ordering and units; the caller owns
 * gathering, scattering and constraints. Arrays are borrowed host memory.
 * Input and output do not alias. Fill every output on success. Return a
 * status code and do not propagate exceptions across the C boundary. */
typedef int32_t (*mfg_user_operator_apply_v1)(const double *parameters, const double *input,
                                              double *output);

typedef struct {
  uint32_t abi_version;
  uint32_t struct_size;
  uint32_t supported_devices;
  uint32_t parameter_count;
  uint32_t dof_count;
  const char *operator_id;
  mfg_user_operator_apply_v1 apply;
} mfg_user_operator_descriptor_v1;

/* The descriptor, operator ID and callback remain valid while loaded. */
const mfg_user_operator_descriptor_v1 *mfg_get_user_operator_v1(void);

#ifdef __cplusplus
}
#endif

#endif
