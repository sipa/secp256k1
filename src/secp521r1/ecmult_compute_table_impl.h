/*****************************************************************************************************
 * Copyright (c) 2026 Pieter Wuille, Andrew Poelstra, Jonas Nick, Russell O'Connor                   *
 * Distributed under the MIT software license, see the accompanying                                  *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.                              *
 *****************************************************************************************************/

#ifndef SECP521R1_ECMULT_COMPUTE_TABLE_IMPL_H
#define SECP521R1_ECMULT_COMPUTE_TABLE_IMPL_H

#include "ecmult_compute_table.h"
#include "group_impl.h"
#include "field_impl.h"
#include "ecmult.h"
#include "../util.h"

static void secp521r1_ecmult_compute_table(secp521r1_ge_storage* table, int window_g, const secp521r1_gej* gen) {
    secp521r1_gej gj;
    secp521r1_ge ge, dgen;
    size_t j;

    secp521r1_gej_copy(&gj, gen);
    secp521r1_ge_set_gej_var(&ge, &gj);
    secp521r1_ge_to_storage(&table[0], &ge);

    secp521r1_gej_double_var(&gj, gen, NULL);
    secp521r1_ge_set_gej_var(&dgen, &gj);

    for (j = 1; j < ECMULT_TABLE_SIZE(window_g); ++j) {
        secp521r1_gej_set_ge(&gj, &ge);
        secp521r1_gej_add_ge_var(&gj, &gj, &dgen, NULL);
        secp521r1_ge_set_gej_var(&ge, &gj);
        secp521r1_ge_to_storage(&table[j], &ge);
    }
}

/* Like secp521r1_ecmult_compute_table, but one for both gen and gen*2^261. */
static void secp521r1_ecmult_compute_two_tables(secp521r1_ge_storage* table, secp521r1_ge_storage* table_261, int window_g, const secp521r1_ge* gen) {
    secp521r1_gej gj;
    int i;

    secp521r1_gej_set_ge(&gj, gen);
    secp521r1_ecmult_compute_table(table, window_g, &gj);
    for (i = 0; i < 261; ++i) {
        secp521r1_gej_double_var(&gj, &gj, NULL);
    }
    secp521r1_ecmult_compute_table(table_261, window_g, &gj);
}

#endif /* SECP521R1_ECMULT_COMPUTE_TABLE_IMPL_H */
