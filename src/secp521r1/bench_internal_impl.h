/***********************************************************************
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_BENCH_INTERNAL_IMPL_H
#define SECP521R1_BENCH_INTERNAL_IMPL_H

/* Benchmarks for the internal routines of the secp521r1 module. This file is
 * included by bench_internal.c, after secp256k1.c and bench.h. */

#include "field_impl.h"
#include "scalar_impl.h"
#include "group_impl.h"
#include "ecmult_impl.h"
#include "ecmult_gen_impl.h"

typedef struct {
    secp256k1_context* ctx;
    secp521r1_scalar scalar[2];
    secp521r1_fe fe[4];
    secp521r1_ge ge[2];
    secp521r1_gej gej[2];
    int wnaf[SECP521R1_ECMULT_SCALAR_BITS];
} bench_secp521r1_inv;

static void bench_secp521r1_setup(void* arg) {
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    static const unsigned char init[4][66] = {
        /* Initializer for scalar[0], fe[0], the X coordinate of ge[0], and the (implied affine)
           X coordinate of gej[0]. */
        {
            0x00, 0x03, 0x05, 0x07, 0x0b, 0x0d, 0x11, 0x13,
            0x17, 0x1d, 0x1f, 0x25, 0x29, 0x2b, 0x2f, 0x35,
            0x3b, 0x3d, 0x43, 0x47, 0x49, 0x4f, 0x53, 0x59,
            0x61, 0x65, 0x67, 0x6b, 0x6d, 0x71, 0x7f, 0x83,
            0x02, 0x03, 0x05, 0x07, 0x0b, 0x0d, 0x11, 0x13,
            0x17, 0x1d, 0x1f, 0x25, 0x29, 0x2b, 0x2f, 0x35,
            0x3b, 0x3d, 0x43, 0x47, 0x49, 0x4f, 0x53, 0x59,
            0x61, 0x65, 0x67, 0x6b, 0x6d, 0x71, 0x7f, 0x83,
            0x02, 0x04
        },
        /* Initializer for scalar[1], fe[1], the X coordinate of ge[1], and the (implied affine)
           X coordinate of gej[1]. */
        {
            0x00, 0x83, 0x85, 0x87, 0x8b, 0x8d, 0x81, 0x83,
            0x97, 0xad, 0xaf, 0xb5, 0xb9, 0xbb, 0xbf, 0xc5,
            0xdb, 0xdd, 0xe3, 0xe7, 0xe9, 0xef, 0xf3, 0xf9,
            0x11, 0x15, 0x17, 0x1b, 0x1d, 0xb1, 0xbf, 0xd3,
            0x82, 0x83, 0x85, 0x87, 0x8b, 0x8d, 0x81, 0x83,
            0x97, 0xad, 0xaf, 0xb5, 0xb9, 0xbb, 0xbf, 0xc5,
            0xdb, 0xdd, 0xe3, 0xe7, 0xe9, 0xef, 0xf3, 0xf9,
            0x11, 0x15, 0x17, 0x1b, 0x1d, 0xb1, 0xbf, 0xd3,
            0x82, 0x84
        },
        /* Initializer for fe[2] and the Z coordinate of gej[0]. */
        {
            0x01, 0x2d, 0xef, 0xf4, 0x25, 0x98, 0x4f, 0x5d,
            0xe2, 0xca, 0x5f, 0x41, 0x3f, 0x3f, 0xce, 0x44,
            0xaa, 0x2c, 0x53, 0x8a, 0xc6, 0x59, 0x1f, 0x38,
            0x38, 0x23, 0xe4, 0x11, 0x27, 0xc6, 0xa0, 0xe7,
            0x3d, 0x2d, 0xef, 0xf4, 0x25, 0x98, 0x4f, 0x5d,
            0xe2, 0xca, 0x5f, 0x41, 0x3f, 0x3f, 0xce, 0x44,
            0xaa, 0x2c, 0x53, 0x8a, 0xc6, 0x59, 0x1f, 0x38,
            0x38, 0x23, 0xe4, 0x11, 0x27, 0xc6, 0xa0, 0xe7,
            0x3d, 0x2d
        },
        /* Initializer for fe[3] and the Z coordinate of gej[1]. */
        {
            0x01, 0x21, 0xa5, 0xe1, 0x13, 0x50, 0x73, 0x2e,
            0x52, 0x98, 0xc8, 0x9e, 0xab, 0x00, 0xa2, 0x68,
            0x43, 0xf5, 0xd7, 0x49, 0x80, 0x72, 0xa7, 0xf3,
            0xd7, 0x60, 0xe6, 0xab, 0x90, 0x92, 0xdf, 0xc5,
            0xbd, 0x21, 0xa5, 0xe1, 0x13, 0x50, 0x73, 0x2e,
            0x52, 0x98, 0xc8, 0x9e, 0xab, 0x00, 0xa2, 0x68,
            0x43, 0xf5, 0xd7, 0x49, 0x80, 0x72, 0xa7, 0xf3,
            0xd7, 0x60, 0xe6, 0xab, 0x90, 0x92, 0xdf, 0xc5,
            0xbd, 0x21
        }
    };

    secp521r1_scalar_set_b66(&data->scalar[0], init[0], NULL);
    secp521r1_scalar_set_b66(&data->scalar[1], init[1], NULL);
    secp521r1_fe_set_b66_limit(&data->fe[0], init[0]);
    secp521r1_fe_set_b66_limit(&data->fe[1], init[1]);
    secp521r1_fe_set_b66_limit(&data->fe[2], init[2]);
    secp521r1_fe_set_b66_limit(&data->fe[3], init[3]);
    CHECK(secp521r1_ge_set_xo_var(&data->ge[0], &data->fe[0], 0));
    CHECK(secp521r1_ge_set_xo_var(&data->ge[1], &data->fe[1], 1));
    secp521r1_gej_set_ge(&data->gej[0], &data->ge[0]);
    secp521r1_gej_rescale(&data->gej[0], &data->fe[2]);
    secp521r1_gej_set_ge(&data->gej[1], &data->ge[1]);
    secp521r1_gej_rescale(&data->gej[1], &data->fe[3]);
}

static void bench_secp521r1_scalar_add(void* arg, int iters) {
    int i, j = 0;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        j += secp521r1_scalar_add(&data->scalar[0], &data->scalar[0], &data->scalar[1]);
    }
    CHECK(j <= iters);
}

static void bench_secp521r1_scalar_negate(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_scalar_negate(&data->scalar[0], &data->scalar[0]);
    }
}

static void bench_secp521r1_scalar_half(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;
    secp521r1_scalar s = data->scalar[0];

    for (i = 0; i < iters; i++) {
        secp521r1_scalar_half(&s, &s);
    }

    data->scalar[0] = s;
}

static void bench_secp521r1_scalar_mul(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_scalar_mul(&data->scalar[0], &data->scalar[0], &data->scalar[1]);
    }
}

static void bench_secp521r1_field_add(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_add(&data->fe[0], &data->fe[1]);
    }
}

static void bench_secp521r1_field_negate(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_negate(&data->fe[0], &data->fe[0], 1);
    }
}

static void bench_secp521r1_field_half(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_half(&data->fe[0]);
    }
}

static void bench_secp521r1_field_normalize(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_normalize(&data->fe[0]);
    }
}

static void bench_secp521r1_field_normalize_var(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    /* Note that this benchmark measures the optimistic path. The worst-case path with the final
       reduction is very unlikely to be needed, so this is representative of the common case. */
    for (i = 0; i < iters; i++) {
        secp521r1_fe_normalize_var(&data->fe[0]);
    }
}

static void bench_secp521r1_field_normalize_weak(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_normalize_weak(&data->fe[0]);
    }
}

static void bench_secp521r1_field_mul(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_mul(&data->fe[0], &data->fe[0], &data->fe[1]);
    }
}

static void bench_secp521r1_field_sqr(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_sqr(&data->fe[0], &data->fe[0]);
    }
}

static void bench_secp521r1_field_inverse(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_inv(&data->fe[0], &data->fe[0]);
        secp521r1_fe_add(&data->fe[0], &data->fe[1]);
    }
}

static void bench_secp521r1_field_inverse_var(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_fe_inv_var(&data->fe[0], &data->fe[0]);
        secp521r1_fe_add(&data->fe[0], &data->fe[1]);
    }
}

static void bench_secp521r1_field_sqrt(void* arg, int iters) {
    int i, j = 0;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;
    secp521r1_fe t;

    for (i = 0; i < iters; i++) {
        t = data->fe[0];
        j += secp521r1_fe_sqrt(&data->fe[0], &t);
        secp521r1_fe_add(&data->fe[0], &data->fe[1]);
    }
    CHECK(j <= iters);
}

static void bench_secp521r1_group_double_var(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_gej_double_var(&data->gej[0], &data->gej[0], NULL);
    }
}

static void bench_secp521r1_group_add_var(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_gej_add_var(&data->gej[0], &data->gej[0], &data->gej[1], NULL);
    }
}

static void bench_secp521r1_group_add_affine(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_gej_add_ge(&data->gej[0], &data->gej[0], &data->ge[1]);
    }
}

static void bench_secp521r1_group_add_affine_var(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_gej_add_ge_var(&data->gej[0], &data->gej[0], &data->ge[1], NULL);
    }
}

static void bench_secp521r1_group_to_affine_var(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; ++i) {
        secp521r1_ge_set_gej_var(&data->ge[1], &data->gej[0]);
        /* Use the output affine X/Y coordinates to vary the input X/Y/Z coordinates.
           Note that the resulting coordinates will generally not correspond to a point
           on the curve, but this is not a problem for the code being benchmarked here.
           Adding and normalizing have less overhead than EC operations (which could
           guarantee the point remains on the curve). */
        secp521r1_fe_add(&data->gej[0].x, &data->ge[1].y);
        secp521r1_fe_add(&data->gej[0].y, &data->fe[2]);
        secp521r1_fe_add(&data->gej[0].z, &data->ge[1].x);
        secp521r1_fe_normalize_var(&data->gej[0].x);
        secp521r1_fe_normalize_var(&data->gej[0].y);
        secp521r1_fe_normalize_var(&data->gej[0].z);
    }
}

static void bench_secp521r1_ecmult_wnaf(void* arg, int iters) {
    int i, bits = 0, overflow = 0;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        bits += secp521r1_ecmult_wnaf(data->wnaf, SECP521R1_ECMULT_SCALAR_BITS, &data->scalar[0], SECP521R1_WINDOW_A);
        overflow += secp521r1_scalar_add(&data->scalar[0], &data->scalar[0], &data->scalar[1]);
    }
    CHECK(overflow >= 0);
    CHECK(bits <= SECP521R1_ECMULT_SCALAR_BITS*iters);
}

static void bench_secp521r1_ecmult_double(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    /* Compute na*A + ng*G, with the output point as the next A. */
    for (i = 0; i < iters; i++) {
        secp521r1_ecmult(&data->gej[0], &data->gej[0], &data->scalar[0], &data->scalar[1]);
        secp521r1_scalar_add(&data->scalar[0], &data->scalar[0], &data->scalar[1]);
    }
}

static void bench_secp521r1_ecmult_gen(void* arg, int iters) {
    int i;
    bench_secp521r1_inv *data = (bench_secp521r1_inv*)arg;

    for (i = 0; i < iters; i++) {
        secp521r1_ecmult_gen_gej(&data->ctx->secp521r1_ecmult_gen_ctx, &data->gej[0], &data->scalar[0]);
        secp521r1_scalar_add(&data->scalar[0], &data->scalar[0], &data->scalar[1]);
    }
}

static void run_secp521r1_bench_internal(int iters, int argc, char **argv) {
    bench_secp521r1_inv data;
    int d = argc == 1 || have_flag(argc, argv, "secp521r1"); /* default */

    data.ctx = secp256k1_context_create(SECP256K1_CONTEXT_NONE);

    if (d || have_flag(argc, argv, "scalar") || have_flag(argc, argv, "half")) run_benchmark("secp521r1_scalar_half", bench_secp521r1_scalar_half, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "scalar") || have_flag(argc, argv, "add")) run_benchmark("secp521r1_scalar_add", bench_secp521r1_scalar_add, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "scalar") || have_flag(argc, argv, "negate")) run_benchmark("secp521r1_scalar_negate", bench_secp521r1_scalar_negate, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "scalar") || have_flag(argc, argv, "mul")) run_benchmark("secp521r1_scalar_mul", bench_secp521r1_scalar_mul, bench_secp521r1_setup, NULL, &data, 10, iters*10);

    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "add")) run_benchmark("secp521r1_field_add", bench_secp521r1_field_add, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "negate")) run_benchmark("secp521r1_field_negate", bench_secp521r1_field_negate, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "half")) run_benchmark("secp521r1_field_half", bench_secp521r1_field_half, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "normalize")) run_benchmark("secp521r1_field_normalize", bench_secp521r1_field_normalize, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "normalize")) run_benchmark("secp521r1_field_normalize_var", bench_secp521r1_field_normalize_var, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "normalize")) run_benchmark("secp521r1_field_normalize_weak", bench_secp521r1_field_normalize_weak, bench_secp521r1_setup, NULL, &data, 10, iters*100);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "sqr")) run_benchmark("secp521r1_field_sqr", bench_secp521r1_field_sqr, bench_secp521r1_setup, NULL, &data, 10, iters*10);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "mul")) run_benchmark("secp521r1_field_mul", bench_secp521r1_field_mul, bench_secp521r1_setup, NULL, &data, 10, iters*10);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "inverse")) run_benchmark("secp521r1_field_inverse", bench_secp521r1_field_inverse, bench_secp521r1_setup, NULL, &data, 10, iters);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "inverse")) run_benchmark("secp521r1_field_inverse_var", bench_secp521r1_field_inverse_var, bench_secp521r1_setup, NULL, &data, 10, iters);
    if (d || have_flag(argc, argv, "field") || have_flag(argc, argv, "sqrt")) run_benchmark("secp521r1_field_sqrt", bench_secp521r1_field_sqrt, bench_secp521r1_setup, NULL, &data, 10, iters);

    if (d || have_flag(argc, argv, "group") || have_flag(argc, argv, "double")) run_benchmark("secp521r1_group_double_var", bench_secp521r1_group_double_var, bench_secp521r1_setup, NULL, &data, 10, iters*10);
    if (d || have_flag(argc, argv, "group") || have_flag(argc, argv, "add")) run_benchmark("secp521r1_group_add_var", bench_secp521r1_group_add_var, bench_secp521r1_setup, NULL, &data, 10, iters*10);
    if (d || have_flag(argc, argv, "group") || have_flag(argc, argv, "add")) run_benchmark("secp521r1_group_add_affine", bench_secp521r1_group_add_affine, bench_secp521r1_setup, NULL, &data, 10, iters*10);
    if (d || have_flag(argc, argv, "group") || have_flag(argc, argv, "add")) run_benchmark("secp521r1_group_add_affine_var", bench_secp521r1_group_add_affine_var, bench_secp521r1_setup, NULL, &data, 10, iters*10);
    if (d || have_flag(argc, argv, "group") || have_flag(argc, argv, "to_affine")) run_benchmark("secp521r1_group_to_affine_var", bench_secp521r1_group_to_affine_var, bench_secp521r1_setup, NULL, &data, 10, iters);

    if (d || have_flag(argc, argv, "ecmult") || have_flag(argc, argv, "wnaf")) run_benchmark("secp521r1_ecmult_wnaf", bench_secp521r1_ecmult_wnaf, bench_secp521r1_setup, NULL, &data, 10, iters);
    if (d || have_flag(argc, argv, "ecmult")) run_benchmark("secp521r1_ecmult_double", bench_secp521r1_ecmult_double, bench_secp521r1_setup, NULL, &data, 10, 1 + iters/10);
    if (d || have_flag(argc, argv, "ecmult")) run_benchmark("secp521r1_ecmult_gen", bench_secp521r1_ecmult_gen, bench_secp521r1_setup, NULL, &data, 10, 1 + iters/10);

    secp256k1_context_destroy(data.ctx);
}

#endif /* SECP521R1_BENCH_INTERNAL_IMPL_H */
