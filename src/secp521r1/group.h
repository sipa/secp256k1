/***********************************************************************
 * Copyright (c) 2026 Pieter Wuille                                    *
 * Distributed under the MIT software license, see the accompanying    *
 * file COPYING or https://www.opensource.org/licenses/mit-license.php.*
 ***********************************************************************/

#ifndef SECP521R1_GROUP_H
#define SECP521R1_GROUP_H

#include "field.h"

/** A group element in affine coordinates on the P-521 curve.
 *  Note: For exhaustive test mode, P-521 is replaced by a small subgroup of a different curve.
 */
typedef struct secp521r1_ge {
    secp521r1_fe x;
    secp521r1_fe y;
    int infinity; /* whether this represents the point at infinity */
} secp521r1_ge;

#define SECP521R1_GE_CONST(x16, x15, x14, x13, x12, x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y16, y15, y14, y13, y12, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP521R1_FE_CONST((x16),(x15),(x14),(x13),(x12),(x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP521R1_FE_CONST((y16),(y15),(y14),(y13),(y12),(y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0)), 0}

/** A group element of the P-521 curve, in jacobian coordinates.
 *  Note: For exhaustive test mode, P-521 is replaced by a small subgroup of a different curve.
 */
typedef struct secp521r1_gej {
    secp521r1_fe x; /* actual X: x/z^2 */
    secp521r1_fe y; /* actual Y: y/z^3 */
    secp521r1_fe z;
    int infinity; /* whether this represents the point at infinity */
} secp521r1_gej;

#define SECP521R1_GEJ_CONST(x16, x15, x14, x13, x12, x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y16, y15, y14, y13, y12, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP521R1_FE_CONST((x16),(x15),(x14),(x13),(x12),(x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP521R1_FE_CONST((y16),(y15),(y14),(y13),(y12),(y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0)), SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1), 0}
#define SECP521R1_GEJ_CONST_INFINITY {SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0), SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0), SECP521R1_FE_CONST(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0), 1}

typedef struct secp521r1_ge_storage {
    secp521r1_fe_storage x;
    secp521r1_fe_storage y;
} secp521r1_ge_storage;

#define SECP521R1_GE_STORAGE_CONST(x16, x15, x14, x13, x12, x11, x10, x9, x8, x7, x6, x5, x4, x3, x2, x1, x0, y16, y15, y14, y13, y12, y11, y10, y9, y8, y7, y6, y5, y4, y3, y2, y1, y0) {SECP521R1_FE_STORAGE_CONST((x16),(x15),(x14),(x13),(x12),(x11),(x10),(x9),(x8),(x7),(x6),(x5),(x4),(x3),(x2),(x1),(x0)), SECP521R1_FE_STORAGE_CONST((y16),(y15),(y14),(y13),(y12),(y11),(y10),(y9),(y8),(y7),(y6),(y5),(y4),(y3),(y2),(y1),(y0))}

#define SECP521R1_GE_STORAGE_CONST_GET(t) SECP521R1_FE_STORAGE_CONST_GET(t.x), SECP521R1_FE_STORAGE_CONST_GET(t.y)

/** Maximum allowed magnitudes for group element coordinates
 *  in affine (x, y) and jacobian (x, y, z) representation. */
#define SECP521R1_GE_X_MAGNITUDE_MAX  4
#define SECP521R1_GE_Y_MAGNITUDE_MAX  3
#define SECP521R1_GEJ_X_MAGNITUDE_MAX 4
#define SECP521R1_GEJ_Y_MAGNITUDE_MAX 4
#define SECP521R1_GEJ_Z_MAGNITUDE_MAX 1

/** Set a group element equal to the point with given X and Y coordinates */
static void secp521r1_ge_set_xy(secp521r1_ge *r, const secp521r1_fe *x, const secp521r1_fe *y);

/** Set a group element (affine) equal to the point with the given X coordinate, and given oddness
 *  for Y. Return value indicates whether the result is valid. */
static int secp521r1_ge_set_xo_var(secp521r1_ge *r, const secp521r1_fe *x, int odd);

/** Check whether a group element is the point at infinity. */
static int secp521r1_ge_is_infinity(const secp521r1_ge *a);

/** Check whether a group element is valid (i.e., on the curve). */
static int secp521r1_ge_is_valid_var(const secp521r1_ge *a);

/** Set r equal to the inverse of a (i.e., mirrored around the X axis) */
static void secp521r1_ge_neg(secp521r1_ge *r, const secp521r1_ge *a);

/** Set a group element equal to another which is given in jacobian coordinates. Constant time. */
static void secp521r1_ge_set_gej(secp521r1_ge *r, secp521r1_gej *a);

/** Set a group element equal to another which is given in jacobian coordinates. */
static void secp521r1_ge_set_gej_var(secp521r1_ge *r, secp521r1_gej *a);

/** Set group elements r[0:len] (affine) equal to group elements a[0:len] (jacobian). */
static void secp521r1_ge_set_all_gej_var(secp521r1_ge *r, const secp521r1_gej *a, size_t len);


/** Set r to the affine coordinates of the Jacobian point (a.x, a.y, 1/zi), ignoring a.z.
 *  a must not be infinity. */
static void secp521r1_ge_set_gej_zinv(secp521r1_ge *r, const secp521r1_gej *a, const secp521r1_fe *zi);

/** Check two group elements (affine) for equality in variable time. */
static int secp521r1_ge_eq_var(const secp521r1_ge *a, const secp521r1_ge *b);

/** Set a group element (affine) equal to the point at infinity. */
static void secp521r1_ge_set_infinity(secp521r1_ge *r);

/** Set a group element (jacobian) equal to the point at infinity. */
static void secp521r1_gej_set_infinity(secp521r1_gej *r);

/** Set a group element (jacobian) equal to another which is given in affine coordinates. */
static void secp521r1_gej_set_ge(secp521r1_gej *r, const secp521r1_ge *a);

/** Check two group elements (jacobian) for equality in variable time. */
static int secp521r1_gej_eq_var(const secp521r1_gej *a, const secp521r1_gej *b);

/** Check two group elements (jacobian and affine) for equality in variable time. */
static int secp521r1_gej_eq_ge_var(const secp521r1_gej *a, const secp521r1_ge *b);

/** Set r equal to the inverse of a (i.e., mirrored around the X axis) */
static void secp521r1_gej_neg(secp521r1_gej *r, const secp521r1_gej *a);

/** Check whether a group element is the point at infinity. */
static int secp521r1_gej_is_infinity(const secp521r1_gej *a);

/** Set r equal to the double of a. Constant time. */
static void secp521r1_gej_double(secp521r1_gej *r, const secp521r1_gej *a);

/** Set r equal to the double of a. If rzr is not-NULL this sets *rzr such that r->z == a->z * *rzr (where infinity means an implicit z = 0). */
static void secp521r1_gej_double_var(secp521r1_gej *r, const secp521r1_gej *a, secp521r1_fe *rzr);

/** Set r equal to the sum of a and b. If rzr is non-NULL this sets *rzr such that r->z == a->z * *rzr (a cannot be infinity in that case). */
static void secp521r1_gej_add_var(secp521r1_gej *r, const secp521r1_gej *a, const secp521r1_gej *b, secp521r1_fe *rzr);

/** Set r equal to the sum of a and b (with b given in affine coordinates, and not infinity). */
static void secp521r1_gej_add_ge(secp521r1_gej *r, const secp521r1_gej *a, const secp521r1_ge *b);

/** Set r equal to the sum of a and b (with b given in affine coordinates). This is more efficient
    than secp521r1_gej_add_var. It is identical to secp521r1_gej_add_ge but without constant-time
    guarantee, and b is allowed to be infinity. If rzr is non-NULL this sets *rzr such that r->z == a->z * *rzr (a cannot be infinity in that case). */
static void secp521r1_gej_add_ge_var(secp521r1_gej *r, const secp521r1_gej *a, const secp521r1_ge *b, secp521r1_fe *rzr);

/** Clear a secp521r1_gej to prevent leaking sensitive information. */
static void secp521r1_gej_clear(secp521r1_gej *r);

/** Clear a secp521r1_ge to prevent leaking sensitive information. */
static void secp521r1_ge_clear(secp521r1_ge *r);

/** Set a group element equal to another one. This takes the place of an assignment of the
 *  structure, and performs no checks. r and a can be the same group element. */
static void secp521r1_ge_copy(secp521r1_ge *r, const secp521r1_ge *a);

/** Set a group element (jacobian) equal to another one. This takes the place of an assignment
 *  of the structure, and performs no checks. r and a can be the same group element. */
static void secp521r1_gej_copy(secp521r1_gej *r, const secp521r1_gej *a);

/** Convert a group element to the storage type. */
static void secp521r1_ge_to_storage(secp521r1_ge_storage *r, const secp521r1_ge *a);

/** Convert a group element back from the storage type. */
static void secp521r1_ge_from_storage(secp521r1_ge *r, const secp521r1_ge_storage *a);

/** If flag is 1, set *r equal to *a; if flag is 0, leave it. Constant-time.
 * Both *r and *a must be initialized. Flag must be 0 or 1. */
static void secp521r1_ge_storage_cmov(secp521r1_ge_storage *r, const secp521r1_ge_storage *a, int flag);

/** Rescale a jacobian point by b which must be non-zero. Constant-time. */
static void secp521r1_gej_rescale(secp521r1_gej *r, const secp521r1_fe *b);

/** Convert a group element that is not infinity to a 144-byte array. The output
 *  array is platform-dependent. */
static void secp521r1_ge_to_bytes(unsigned char *buf, const secp521r1_ge *a);

/** Convert a 144-byte array into group element. This function assumes that the
 *  provided buffer correctly encodes a group element. */
static void secp521r1_ge_from_bytes(secp521r1_ge *r, const unsigned char *buf);

/** Determine if a point (which is assumed to be on the curve) is in the correct (sub)group of the curve.
 *
 * In normal mode, the used group is P-521, which has cofactor=1 meaning that every point on the curve is in the
 * group, and this function returns always true.
 *
 * When compiling in exhaustive test mode, a slightly different curve equation is used, leading to a group with a
 * (very) small subgroup, and that subgroup is what is used for all cryptographic operations. In that mode, this
 * function checks whether a point that is on the curve is in fact also in that subgroup.
 */
static int secp521r1_ge_is_in_correct_subgroup(const secp521r1_ge* ge);

/** Check invariants on an affine group element (no-op unless VERIFY is enabled). */
static void secp521r1_ge_verify(const secp521r1_ge *a);
#define SECP521R1_GE_VERIFY(a) secp521r1_ge_verify(a)

/** Check invariants on a Jacobian group element (no-op unless VERIFY is enabled). */
static void secp521r1_gej_verify(const secp521r1_gej *a);
#define SECP521R1_GEJ_VERIFY(a) secp521r1_gej_verify(a)

#endif /* SECP521R1_GROUP_H */
