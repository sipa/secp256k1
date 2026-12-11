/*****************************************************************************************************
 * Copyright (c) 2026 Pieter Wuille, Andrew Poelstra, Jonas Nick, Russell O'Connor                   *
 * Distributed under the MIT software license, see the accompanying                                  *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.                              *
 *****************************************************************************************************/

#ifndef SECP521R1_PRECOMPUTED_ECMULT_H
#define SECP521R1_PRECOMPUTED_ECMULT_H

#ifdef __cplusplus
extern "C" {
#endif

#include "ecmult.h"
#include "group.h"
#include "../util_local_visibility.h"

#if defined(EXHAUSTIVE_TEST_ORDER)
#    if EXHAUSTIVE_TEST_ORDER == 7
#        define SECP521R1_WINDOW_G 3
#    elif EXHAUSTIVE_TEST_ORDER == 13
#        define SECP521R1_WINDOW_G 4
#    elif EXHAUSTIVE_TEST_ORDER == 199
#        define SECP521R1_WINDOW_G 8
#    else
#        error No known generator for the specified exhaustive test group order.
#    endif
static secp521r1_ge_storage secp521r1_pre_g[ECMULT_TABLE_SIZE(SECP521R1_WINDOW_G)];
static secp521r1_ge_storage secp521r1_pre_g_261[ECMULT_TABLE_SIZE(SECP521R1_WINDOW_G)];
#else /* !defined(EXHAUSTIVE_TEST_ORDER) */
#    define SECP521R1_WINDOW_G SECP521R1_ECMULT_WINDOW_SIZE
SECP256K1_LOCAL_VAR const secp521r1_ge_storage secp521r1_pre_g[ECMULT_TABLE_SIZE(SECP521R1_WINDOW_G)];
SECP256K1_LOCAL_VAR const secp521r1_ge_storage secp521r1_pre_g_261[ECMULT_TABLE_SIZE(SECP521R1_WINDOW_G)];
#endif /* defined(EXHAUSTIVE_TEST_ORDER) */

#ifdef __cplusplus
}
#endif

#endif /* SECP521R1_PRECOMPUTED_ECMULT_H */
