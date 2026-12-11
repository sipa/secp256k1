/*****************************************************************************************************
 * Copyright (c) 2026 Pieter Wuille, Andrew Poelstra, Jonas Nick, Russell O'Connor                   *
 * Distributed under the MIT software license, see the accompanying                                  *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.                              *
 *****************************************************************************************************/

#ifndef SECP521R1_ECMULT_COMPUTE_TABLE_H
#define SECP521R1_ECMULT_COMPUTE_TABLE_H

/* Construct table of all odd multiples of gen in range 1..(2**(window_g-1)-1). */
static void secp521r1_ecmult_compute_table(secp521r1_ge_storage* table, int window_g, const secp521r1_gej* gen);

/* Like secp521r1_ecmult_compute_table, but one for both gen and gen*2^261. */
static void secp521r1_ecmult_compute_two_tables(secp521r1_ge_storage* table, secp521r1_ge_storage* table_261, int window_g, const secp521r1_ge* gen);

#endif /* SECP521R1_ECMULT_COMPUTE_TABLE_H */
