/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille, Gregory Maxwell                   *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_ECMULT_GEN_COMPUTE_TABLE_H
#define SECP521R1_ECMULT_GEN_COMPUTE_TABLE_H

#include "ecmult_gen.h"

static void secp521r1_ecmult_gen_compute_table(secp521r1_ge_storage* table, const secp521r1_ge* gen, int blocks, int teeth, int spacing);

#endif /* SECP521R1_ECMULT_GEN_COMPUTE_TABLE_H */
