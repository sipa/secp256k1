/*********************************************************************************
 * Copyright (c) 2026 Thomas Daede, Cory Fields, Pieter Wuille                   *
 * Distributed under the MIT software license, see the accompanying              *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.          *
 *********************************************************************************/

#ifndef SECP521R1_PRECOMPUTED_ECMULT_GEN_H
#define SECP521R1_PRECOMPUTED_ECMULT_GEN_H

#ifdef __cplusplus
extern "C" {
#endif

#include "group.h"
#include "ecmult_gen.h"
#include "../util_local_visibility.h"

#ifdef EXHAUSTIVE_TEST_ORDER
static secp521r1_ge_storage secp521r1_ecmult_gen_prec_table[SECP521R1_COMB_BLOCKS][SECP521R1_COMB_POINTS];
#else
SECP256K1_LOCAL_VAR const secp521r1_ge_storage secp521r1_ecmult_gen_prec_table[SECP521R1_COMB_BLOCKS][SECP521R1_COMB_POINTS];
#endif /* defined(EXHAUSTIVE_TEST_ORDER) */

#ifdef __cplusplus
}
#endif

#endif /* SECP521R1_PRECOMPUTED_ECMULT_GEN_H */
