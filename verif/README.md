# Machine-checked proofs

This directory has proofs, checked by Rocq, that C functions of this library do what their
specifications here say:

- the modular inverse for moduli of up to 521 bits (`secp256k1_modinv64_521` and
  `secp256k1_modinv64_521_var` of `src/modinv64_impl.h`, and what they call);
- the field of the secp521r1 module (`src/secp521r1/field*.h`);
- its scalars (`src/secp521r1/scalar.h`, `scalar_impl.h`, `scalar_9x64*.h`);
- its group (`src/secp521r1/group*.h`);
- its multiplication of points (`src/secp521r1/ecmult.h`, `ecmult_impl.h`);
- its multiplication of the generator in constant time (`secp521r1_ecmult_gen_gej` and
  `secp521r1_ecmult_gen_ge` of `src/secp521r1/ecmult_gen_impl.h`);
- SHA256 (the functions `secp256k1_sha256_...` of `src/hash_impl.h`);
- the module itself (`src/modules/secp521r1/main_impl.h`): secret keys, public keys, keypairs
  and Schnorr signatures, as the BIP draft "Schnorr Signatures for secp521r1" specifies them,
  with its default signing algorithm (the draft is "the document" below; it is not a file of
  this repository);
- the functions below these that they use: functions of the emulated 128-bit integers
  (`src/int128_struct_impl.h`), and `secp256k1_ctz64_var` with its software emulation
  `secp256k1_ctz64_var_debruijn`, `secp256k1_read_be32`, `secp256k1_write_be32`,
  `secp256k1_read_be64`, `secp256k1_write_be64`, `secp256k1_rotr32`, `secp256k1_memczero` and
  `secp256k1_memclear_explicit` of `src/util.h`.

The tools are CompCert's `clightgen`, which translates the C code into a Rocq term, and
Verifiable C (VST), a program logic for that term which is itself proved sound in Rocq with
respect to CompCert's semantics of C.

The main statements are those of the functions of `include/secp256k1_secp521r1.h`: they compute
the algorithms PubKey, Sign and Verify of the document. `Schnorr.v` has these algorithms as
functions of Rocq, line by line, with SHA256 as FIPS 180-4 defines it (`Sha256.v`).
`Schnorr_props.v` proves what the document says about the scheme, for every hash function and
whatever the nonce is derived from: Verify accepts every signature that Sign returns; for every
public key, message and point R there is exactly one s for which Verify accepts (R, s); and keys
and signatures have exactly one encoding.


Below these are the two multiplications. `secp521r1_ecmult`: for a point A of the curve and
scalars na and ng, the result stands for na A + ng G, where G is the base point of the
standards. `secp521r1_ecmult_gen_gej`: for a scalar gn, the result stands for gn G, whatever the
blinding of the context is. Three theorems that are not about code belong to them: the curve has
exactly n points, so n times every point is infinity (`curve_order.v`); the two tables of
`src/secp521r1/precomputed_ecmult.c`, 4096 entries each, hold the odd multiples of G and of
2^261 G that the code takes them for (`pre_g_table.v`); and the table of
`src/secp521r1/precomputed_ecmult_gen.c`, 352 entries, holds the sums of multiples of G that the
comb of `ecmult_gen` takes them for (`pre_gen_table.v`).

`generated/FUNCTIONS.md` lists every function of the program that is verified, with its status,
specification and lemma, and what is assumed. The functions whose names end in `_verify` or
`_verify_magnitude` do nothing in a build without `VERIFY`, and their specifications say nothing
more than that.

## Is the code still the code of the proofs?

    ./check.sh

answers this in a few seconds. The proofs are about the program `generated/fe_ge.v`, which
`clightgen` wrote for `fe_ge.c`, a file that includes the code of the library (and about
`generated/pre_g.v` and `generated/pre_gen.v`, the same for the tables). The script translates
the C code again and compares, ignoring white space. If it says that nothing differs, the proofs
are proofs about the code as it is now, and nothing has to be compiled. That is so after every
change that the translation does not see: comments, white space, the names of macros,
`VERIFY_CHECK`s, and code that the verified functions do not use (other modules, tests,
functions that are not in the list of `generated/FUNCTIONS.md`).

Otherwise the script lists the functions, variables and types whose translation changed, with
the files of the lemmas about them, and fails. Then:

    ./check.sh --update     # writes generated/fe_ge.v again from the C code
    make theorem            # writes the theorem that combines the lemmas again (gen_all.py)
    make -j 40              # compiles what depends on it: nearly everything

and the proofs of the functions that changed have to be repaired where they fail. `./check.sh
--proofs` does the comparison and then compiles all proofs.

What the script does not say: that a function is covered. A function that is new in the headers
is part of the program only if a verified function calls it, or if it is added to the table at
the end of `fe_ge.c`, which names the functions that are verified with everything that they
call. The script then lists it as new, and it needs a specification and a lemma: until it has
them, `generated/FUNCTIONS.md` says "no specification" for it, and the proof of a function that
calls it fails.

Three properties of the C code are there for the proofs, and differ from the code for secp256k1:

- The structures of the program have tags (`typedef struct secp256k1_uint128 { ... }
  secp256k1_uint128;`). `clightgen` numbers a structure without a tag by its position in the
  translation unit, system headers included, so that its name changes with every declaration
  before it. With the module, the context of the library is part of the program, and with it the
  structures of secp256k1 that are its members (`secp256k1_callback`, `secp256k1_fe`,
  `secp256k1_scalar`, `secp256k1_ge`, `secp256k1_ecmult_gen_context`, `secp256k1_hash_ctx`);
  they have tags for this reason only.
- Structures are copied by functions (`secp256k1_modinv64_521_signed62_copy`,
  `secp521r1_fe_copy`, `secp521r1_scalar_copy`, `secp521r1_ge_copy`, `secp521r1_gej_copy`) and
  not by assignments, for which Verifiable C has no rule.
- `secp521r1_keypair_create` makes the keypair of an invalid secret key all zeros by conditional
  moves on the scalar and on the coordinates before they are stored, and not by
  `secp256k1_memczero` on the stored bytes: that function reads the bytes one by one, and what
  the proofs know about the stored form of a point does not say what its bytes are (see "Not
  covered").

## What is proved

`generated/all_correct.v` (written by `gen_all.py`) ends in

    Theorem all_correct :
      semax_func Vprog Gfull (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.

with hypotheses, which are everything that is assumed about code; `Check @all_correct` at the
end of the file prints the statement with them. `all_correct_ext` is the same statement without
hypotheses, for the external specification of Verifiable C in which the external functions of
the hypotheses are, by definition, specified by their specifications (`Espec_ext`). It shows
that the hypotheses do not contradict each other; it does not show that the real functions
satisfy them. "Assumptions" below has the hypotheses.

`prog_ext` is the program: `prog` of `generated/fe_ge.v`, in which the functions that are not
verified are external functions, that is, their definitions are replaced by declarations of the
same type (`prog_ext_defs` states this, and that nothing else differs). `Gfull` gives a
specification to each function: the ones listed in `generated/FUNCTIONS.md`, and one that cannot
be used (its precondition is false) for the other external functions, which are the builtin
functions of the compiler. No function of `prog_ext` calls one of those.
`secp256k1_callback_call` has a body and no specification, so it has the specification that
cannot be used too: the functions of the module call it only where an argument check fails, and
their preconditions exclude that (see "Not covered").

The theorem says that every function body satisfies its specification if the functions that it
calls satisfy theirs. A specification is a precondition and a postcondition in separation logic;
satisfying it means: started in a state that satisfies the precondition, the function does not
go wrong (no access outside of the memory that the precondition gives it, no signed overflow, no
uninitialized read, nothing else that CompCert's semantics of C leaves undefined), and if it
returns, the postcondition holds. Termination is not proved.

This is what the judgement `semax_func` of Verifiable C means, and VST defines that meaning on
its own model of the execution of the program (step-indexed, with memories that carry
permissions). The theorem of VST that turns such judgements into a statement about executions in
CompCert's semantics (`whole_program_sequential_safety_ext`) is about a complete program whose
`main` is verified too. The program here is a library without `main`, and nothing in this
directory instantiates that theorem: there is no theorem here about the executions of one
complete program.

Each function has its own lemma `body_...` in a file `verif_*.v`; `all_correct` only puts them
together and checks that every call was verified against the specification that the callee was
proved against. It does so in parts, which are compiled at the same time, all in `generated/`:
`all_defs.v` has the definitions (`Gall`, `Gfull`, `prog_ext`), every file `all_part_NN.v` the
same statement for the functions of one slice of the program (`funs_slice`, `G_slice`), and
`all_correct.v` joins the slices with the rule `semax_func_app` of Verifiable C.

### What the specifications say

`make specs` prints the specifications themselves, and nothing else (see "Building"). In short:

- Field (`spec_fe.v`, `spec_fe_inner.v`). `fe_rep sh m n x p`: at `p` there is a `secp521r1_fe`
  whose limbs stand for an integer congruent to `x` modulo p = 2^521 - 1, within magnitude `m`,
  and normalized if `n` is true (`Fe.v`: `feval`, `feq`, `fe_mag`, `fe_norm`). The
  specifications follow `field.h`: for instance `fe_mul` takes magnitudes up to 8 and gives
  magnitude 1 and the product; `fe_inv` gives `finv x` (x^(p-2), which `fe_field.v` proves to be
  the inverse); `fe_sqrt` gives `fsqrt x` (x^((p+1)/4)) and reports whether its square is x
  (`inv_sqrt_theory.v` relates this to "x is a square"). `inv_sqrt_facts.v` has what `field.h`
  says in other words: the inverse of 0 is 0, and the result of `fe_sqrt` is a square.
- Scalars (`spec_scalar.v`). `scalar_rep sh x p`: at `p` there is a `secp521r1_scalar` that
  holds the integer `x`, with 0 <= x < n for the number n that the standards give as the order
  of the group (`n521` in `Sc.v`). Its nine limbs of 64 bits are determined by `x` (`sc_limbs`),
  so the specifications name the integer itself. They follow `scalar.h`: `scalar_add` gives (a +
  b) mod n and returns whether a + b was n or more; `scalar_mul` gives a b mod n;
  `scalar_negate` gives (-a) mod n; `scalar_half` gives `sc_half a` (a (n + 1)/2 mod n; twice it
  is a modulo n: `sc_half_double`). `scalar_set_b66` gives the number that the 66 bytes stand
  for, modulo n, and whether that number was n or more; `scalar_set_b66_seckey` also returns
  whether it is in [1, n); `scalar_get_b66` gives the 66 bytes of the scalar.
  `scalar_get_bits_limb32` and `scalar_get_bits_var` give (x / 2^offset) mod 2^count;
  `scalar_split_261` gives x mod 2^261 and x / 2^261. The functions that these are made of have
  specifications about any nine limbs (`sc_at`) or about arrays of limbs: the comparison with n
  (`scalar_check_overflow`), the conditional subtraction of n (`scalar_reduce`), the product in
  18 limbs (`scalar_mul_512`), one step of the reduction (`scalar_fold`: (l mod 2^521) + (l /
  2^521) (2^521 - n), for arrays whose lengths are arguments) and the reduction of a product
  (`scalar_reduce_512`). `scalar_copy` and `scalar_cmov` are for any limbs too.
- Group (`spec_group.v`, `gb_spec.v`, `by_spec.v`). `gej_rep sh x y z inf p`: a `secp521r1_gej`
  with the given coordinates (modulo p) and infinity flag, within the magnitude limits of
  `group.h`. `ge_rep_m sh mx nx my ny x y inf p`: a `secp521r1_ge`, with the magnitude and the
  normalization of each coordinate as parameters (`ge_rep` is the case of the limits of
  `group.h`). The functions with an affine result state what the code gives (for instance
  normalized coordinates of magnitude 1 from `ge_from_storage`), which is more than `group.h`
  promises and what code in the layers above relies on; the functions that only read an affine
  argument accept anything within the limits and give it back as it was. `curve.v` defines the
  points of y^2 = x^3 - 3x + b, the group law (`pt_add`, `pt_double`, `pt_neg`: the chord and
  tangent rules, written out) and which coordinates stand for which point (`ge_pt`, `gej_pt`: x
  = X/Z^2, y = Y/Z^3). The specifications of the additions and doublings say that the result
  stands for `pt_add P Q` (or `pt_double P`) whenever the inputs stand for `P` and `Q`.
  Coordinates that stand for no point (not infinity, Z = 0 modulo p) get memory safety and the
  magnitudes only (not in `ge_set_all_gej_var`, see below). Some specifications need that `P` is
  not a point of order 2 (`pt_odd`); `curve_order2.v` proves that the curve has none
  (`on_curve_odd`: x^3 - 3x + b has no root modulo p). `ge_set_xo_var` returns whether a square
  root test succeeds; `xo_test` in `inv_sqrt_facts.v` proves that it does exactly if the curve
  has a point with that x coordinate. `ge_bytes_rep sh x y buf` is what `ge_to_bytes` leaves in
  its buffer and `ge_from_bytes` reads: 144 bytes of memory that hold the 18 words of a
  `secp521r1_ge_storage` for (x, y), at any alignment (`by_bytes.v`). `ge_to_bytes` and a
  `secp521r1_ge_storage` give this predicate, and so does a buffer of unsigned char with known
  values, for instance 144 zero bytes (`by_uchars.v`). The predicate does not give the values of
  the bytes.
- The group law (`cg_group.v`; not about code). On the points of the curve `pt_add` is closed
  (`pt_add_on_curve`), commutative, associative (`pt_add_assoc`, transported from the elliptic
  curves of Coqprime), has `Inf` as neutral element and `pt_neg` as opposite, and `pt_add P P =
  pt_double P`. So "the result stands for `pt_add P Q`" means the sum in the group of the curve.
- The order of the group (`curve_order.v`, `co_group.v`, `co_gorder.v`; not about code). The
  curve has exactly n points (`curve_card_n521`), for the n of the scalars (`n521` in `Sc.v`),
  so n P is infinity for every point P of the curve (`on_curve_n_torsion`), and k G is infinity
  exactly if n divides k (`G521_mul_Inf`), for the base point G of the standards (`G521` in
  `Ecm.v`). The proof: n G is infinity, by a computation in Rocq (`G521_order`); n is prime, so
  n is the order of G and divides the number of points; that number is at most 2p + 1, which is
  less than 3n, and it is odd because no point has order 2; so it is n. The number of points is
  that of the finite group that Coqprime makes of the curve, with a list of all elements of the
  field that is never computed.
- The number n is prime (`generated/n521_prime.v`; not about code), which the proof above needs.
  The proof is a chain of 24 elliptic curve steps (Goldwasser-Kilian, Atkin-Morain), each "N is
  prime if q is" for a smaller q, down to a prime of 51 bits with a Pocklington certificate.
  PARI found the curves and points (`gen_n521_prime.py`); Rocq checks each step by computation
  with the integers of its standard library (`ecpp_check.v`, on top of the theorem of Coqprime
  about such steps), so nothing about PARI is assumed.
- Modular inverse (`spec_modinv.v`): the result is the inverse modulo the modulus, in [0,
  modulus), and 0 for 0. `spec_modinv_inner.v` and `divstep.v` have the specifications of the
  functions inside it, in terms of the "divsteps" of the safegcd algorithm. The constant-time
  inverse does a fixed number of divsteps, 1220. That this suffices for 521 bits
  (`hdivsteps_converge` in `divstep.v`) is proved in `cv_converge.v`, by a computation inside
  Rocq that follows an over-approximation of all reachable (f, g) by convex polygons
  (`cv_hull.v`, `cv_check.v`). The proof of the variable-time inverse needs no such bound. That
  inverse counts trailing zero bits with `secp256k1_ctz64_var`, whose result for a nonzero x is
  the n for which 2^n divides x and x / 2^n is odd; `ctz_lemmas.v` has why the table lookup of
  `secp256k1_ctz64_var_debruijn` finds it.
- 128-bit integers (`spec_modinv_inner.v`, `spec_int128.v`, `i128_spec.v`, and two in
  `spec_scalar.v`): the functions of the emulated type compute the unsigned or signed 128-bit
  operations.
- Multiplication of points (`spec_ecmult.v`, with the definitions of `Ecm.v`). `pt_mul k P` is
  the multiple k P of a point for an integer k, and `msm` the sum of such multiples; `Ecm.v`
  proves the usual rules for them ((a + b) P = a P + b P, (a b) P = a (b P), k (P + Q) = k P + k
  Q on the curve, and so on). `gej_is sh P p`: at `p` there is a `secp521r1_gej` that stands for
  the point `P`, with some coordinates. `secp521r1_ecmult`: for a point A of the curve, in any
  valid Jacobian coordinates, a scalar na and a scalar ng, the result stands for na A + ng G,
  and for na A if `ng` is a null pointer; `r` can be the same object as `a`.
  `secp521r1_ecmult_strauss_wnaf`, which does the work, has the same statement for arrays of any
  number of points and scalars: the result stands for the sum of the na_i A_i, plus ng G (the
  code calls it with one point). The functions that these are made of:
  `ecmult_odd_multiples_table_gej` fills a table with the points (2i + 1) A; the two
  `ecmult_table_get_ge` functions give the entry of a table for an odd digit, or its opposite
  for a negative one; `ecmult_wnaf` and `ecmult_wnaf_small` write digits that are 0 or odd and
  below 2^(w-1) in absolute value, whose sum with the weights 2^i is the scalar, or the scalar
  minus n for a scalar of 521 bits (`wnaf_scalar`), and return the index after the last digit
  that is not 0.
- The tables (`pre_g_table.v`; not about the program of the other proofs).
  `precomputed_ecmult.c` is a translation unit of its own: `generated/pre_g.v` is what
  `clightgen` writes for it (`pre_g.c` includes nothing else). The entries are computed from the
  initializers of the two variables in that program (`pre_g_list`, `pre_g_261_list`), and
  `pre_g_table_ok` and `pre_g_261_table_ok` say that entry i is (2i + 1) G and (2i + 1) 2^261 G:
  Rocq checks that the first entry is G, respectively 2^261 G, and that each entry is the one
  before plus twice the first. `pre_g_init_at` and `pre_g_261_init_at` say that the initial
  memory of the two variables gives the predicates `pre_g_at` and `pre_g_261_at`, which the
  specifications of the multiplication have as preconditions.
- Multiplication of the generator (`spec_ecmult_gen.v`, with the definitions of `eg_model.v` and
  `eg_comb.v`). `ecmult_gen_ctx_at sh p`: at `p` there is a `secp521r1_ecmult_gen_context` that
  is built, with some blinding: there is a number b for which the member `scalar_offset` is
  (2^528 - 1)/2 - b modulo n and `ge_offset` is the point b G, which is not infinity, and
  `proj_blind` is a field element that is not 0. The predicate does not say which values these
  are, so what is proved holds for every blinding. `secp521r1_ecmult_gen_gej`: for such a
  context and a scalar gn, the result stands for gn G. `secp521r1_ecmult_gen_ge`: the same point
  in affine coordinates; it is infinity for gn = 0 only. The code is the signed-digit multi-comb
  that `ecmult_gen.h` describes, and the proofs are for the configuration of the table in the
  tree: 11 blocks of 6 teeth with spacing 8. `eg_model.v` has the comb as integers: the entries
  that the loops add for the scalar d = gn + scalar_offset are multiples of G/2 whose factors
  add up to 2d - (2^528 - 1) (`eg_acc_final`). `eg_comb.v` has it on points: that multiple of
  G/2, plus the point b G of the context, is gn G (`eg_comb_correct`). The table is a
  precondition (`ecmult_gen_table_at gv`: entry idx of block blk is the multiple `eg_entry blk
  idx` of G/2).
- The table of the generator multiplication (`pre_gen_table.v`; not about the program of the
  other proofs either). `precomputed_ecmult_gen.c` is a translation unit of its own as well:
  `generated/pre_gen.v` is what `clightgen` writes for it (`pre_gen.c` includes nothing else),
  for the default configuration, which is the one of `fe_ge.c`. The 352 entries, 11 rows of 32,
  are computed from the initializer of the variable in that program (`pre_gen_list`), and
  `pre_gen_table_ok` says that the entry idx of the row blk is `eg_table_pt blk idx`: the sum
  over the six teeth t of 2^(48 blk + 8 t) G/2, with the sign + where bit t of idx is set and -
  elsewhere. Rocq checks for each row that the first entry is a point of the curve, that each of
  the 31 others is an earlier entry plus 2^(48 blk + 8 t) G for a tooth t < 5 (as
  `secp521r1_ecmult_gen_compute_table` fills the row), and that the last entry plus the first is
  -2^(48 blk + 40) G; the powers of two times G are computed from G by doublings. This
  determines the first entry, because a point of the curve whose double is k G is k times G/2:
  n, the number of points, is odd (`pgn_comb.v`). `pre_gen_init_at` says that the initial memory
  of the variable gives the predicate `ecmult_gen_table_at`.
- SHA256 (`spec_hash.v`, with the definitions of `Sha256.v`). `Sha256.v` follows FIPS 180-4,
  with the numbers and the names of its sections: the functions on words, the constants, the
  padding, the message schedule, the compression of one block (`sha256_compress`), and `sha256
  m`, the digest of a byte array. Five test vectors are checked there by computation, the
  longest of 640 bytes, which is eleven blocks. `sha256_at sh data p`: at `p` there is a
  `secp256k1_sha256` in the state that `secp256k1_sha256_initialize` and writes of, in total,
  the bytes `data` leave. `secp256k1_sha256_write` appends bytes, `secp256k1_sha256_finalize`
  writes `sha256 data`, and `secp256k1_sha256_initialize_tagged` leaves the state after the 64
  bytes SHA256(tag) || SHA256(tag). `secp256k1_sha256_initialize_midstate` leaves the state
  after bytes that are not hashed again: it is given the eight words of the SHA256 state after
  them, a whole number of blocks, and their length. The functions that hash take a
  `secp256k1_hash_ctx`, which has a pointer to the function that compresses blocks.
  `hash_ctx_at` says that this is a pointer to a function that satisfies
  `sha256_compression_funspec` (the eight words of the state become the hash value after the
  blocks that it is given), whatever function it is; the calls through the pointer are verified
  with that specification. `secp256k1_sha256_transform`, the function that the library puts
  there, is proved to satisfy it.
- The signature scheme (`Schnorr.v`; not about code). The section "Specification" of the
  document as functions of Rocq, with the sentences of the document as comments: `bytes` and
  `int`, the encodings with their header byte (`point_to_bytes`, `scalar_to_bytes`, `sig_to_bytes`,
  and `point_from_bytes`, `scalar_from_bytes_checked`, `scalar_from_bytes_nonzero_checked`,
  `sig_from_bytes`), the tagged hash, `xSHA256`, and the algorithms `PubKey`, `Verify` and `Sign`,
  which give `None` or `false` where the document says "fail". `Sign` is the default signing
  algorithm; the alternative ones of the document (such as cSHAKE128 in the place of `xSHA256`),
  SecKeyGen and BatchVerify are not translated. SHA256 is a parameter of these definitions. `Sign`
  is made of two parts: `default_nonce`, the steps of the document that derive the nonce k, and
  `sign_with_nonce`, the steps from "Fail if k = 0 or k >= n" on, for any nonce. The last of these
  steps is the one of the document that verifies the new signature and fails if that fails.
- What the document says about the scheme (`Schnorr_props.v`, with the lemmas of `sp_*.v`; not
  about code). Everything there is proved for every function in the place of SHA256, so nothing
  depends on what the hash computes or on how the nonce is derived; and nothing depends on an
  axiom (the file prints that). Signing: for every secret key d in 1..n-1, every message and
  every nonce k in 1..n-1, `sign_with_nonce` gives the signature (R, s) with R = k G and s = k +
  e d mod n, and `Verify` accepts it for the public key point_to_bytes(d G) (`sign_with_nonce_ok`).
  So the step that verifies the new signature never fails, and any other way to choose the nonce
  gives a signature that verifies, if the nonce is in 1..n-1 (`sign_any_nonce`). The sentence of the
  document is `Sign_verifies`: if PubKey(sk) is pk and Sign(sk, m, a) is sig, then Verify(pk, m,
  sig) succeeds (`Sign_verifies_key` has it for scalar_to_bytes(d) and point_to_bytes(d G), as the
  specifications of signing and verification below do). `Sign` fails only for 66 bytes that are not
  the encoding of a secret key in 1..n-1, or if the nonce is 0 or not below n (`Sign_none_iff`). One
  s: for every public key that is the encoding of a point, every message and every point R other
  than infinity, exactly one s in 0..n-1 makes sig_to_bytes(R, s) a signature that `Verify` accepts
  (`verify_unique_s`). Whatever `Verify` accepts is the encoding of such a point and of an s below n
  (`verify_sig_form`), so two signatures of a message that it accepts and that have the same R are
  the same 131 bytes (`verify_same_R`). Encodings: `point_from_bytes`, `scalar_from_bytes_checked`,
  `scalar_from_bytes_nonzero_checked` and `sig_from_bytes` return what has the encoding that they
  are given, and fail exactly if nothing has it (`point_from_bytes_point_to_bytes`,
  `point_from_bytes_some`, `point_from_bytes_none`, and the same three for scalars, for scalars
  other than 0 and for signatures); different points, scalars and signatures have different
  encodings (`point_to_bytes_injective`, `scalar_to_bytes_injective`, `sig_to_bytes_injective`);
  what encodes a point does not encode a scalar (`point_from_bytes_not_scalar_from_bytes_checked`);
  and a public key has exactly one secret key (`PubKey_inj`, `PubKey_surj`). The group: every point
  of the curve is k G for exactly one k in 0..n-1 (`curve_generated`, `pt_mul_G521_inj`). This is
  where the number of points of the curve is needed.
- Keys and signatures (`spec_schnorr.v`). The specifications of the functions of
  `include/secp256k1_secp521r1.h` are written with the functions of `Schnorr.v`, for `sha256` of
  `Sha256.v`. `pubkey_at sh P p`: at `p` there is a `secp521r1_pubkey` that holds the point P, a
  point of the curve other than infinity. `keypair_at sh d p`: a `secp521r1_keypair` with the 66
  bytes scalar_to_bytes(d) of the secret key d, which is in 1..n-1, and the public key d G.
  `secp521r1_ec_seckey_verify` returns whether `PubKey` succeeds for the 66 bytes.
  `secp521r1_ec_pubkey_parse` returns whether `point_from_bytes` succeeds, and leaves a public key
  that holds its point, or 144 zero bytes. `secp521r1_ec_pubkey_serialize` writes point_to_bytes(P).
  `secp521r1_keypair_create` returns whether `PubKey` succeeds, and leaves the keypair of
  scalar_from_bytes_nonzero_checked(seckey66), or the zero keypair (`keypair_zero`);
  `secp521r1_keypair_sec` and `secp521r1_keypair_pub` give scalar_to_bytes(d) and the public key of
  d G. So create, pub and serialize together compute `PubKey`. `secp521r1_schnorrsig_sign` returns
  whether `Sign` succeeds for the secret key of the keypair, the message and the auxiliary data (32
  zero bytes if `aux_rand32` is NULL), and writes the signature of `Sign`, or 131 zero bytes. The C
  code does not verify the signature that it made, as the last step of `Sign` does:
  `sign_with_nonce_ok` is why the two agree. `secp521r1_schnorrsig_verify` returns `Verify
  (point_to_bytes P) m sig` for the point P of the public key object. For a public key that
  `secp521r1_ec_pubkey_parse` made of 66 bytes pk, that is Verify(pk, m, sig) of the document, and
  Verify fails for the bytes that the function rejects (`Verify_point_from_bytes` in
  `Schnorr_props.v`). Verification and the functions for keys take any context of the library,
  `secp256k1_context_static` too (`ctx_base_at`); the two functions that multiply the generator need
  one that is not the static one (`ctx_at`). The functions inside the module have their
  specifications in the same file. The ones with mathematics in them: `secp521r1_seckey_parse` and
  `secp521r1_seckey_serialize` (the encoding of secret keys), `secp521r1_point_parse_x` and
  `secp521r1_point_serialize` (the encoding of points), `secp521r1_nonce_sha256_tagged_aux`,
  `secp521r1_nonce_sha256_tagged` and `secp521r1_schnorrsig_sha256_tagged` (the SHA256 state of a
  tagged hash before its input; the code does not hash the tags, it has the states after the 64
  bytes SHA256(tag) || SHA256(tag) as constants, and `midstate_aux_eq`, `midstate_nonce_eq` and
  `midstate_challenge_eq` say, by computing SHA256 as `Sha256.v` defines it, that the constants are
  these states), `secp521r1_xsha256_finalize` (xSHA256 for an output of 66 bytes, from a SHA256
  state: `xsha256_out`), `secp521r1_nonce_derive` (the nonce of the document before its range is
  checked, from the bytes `nonce_rand`), `secp521r1_schnorrsig_challenge` (the challenge e),
  `secp521r1_schnorrsig_serialize` and `secp521r1_schnorrsig_parse` (the encoding of signatures, and
  the checks of sig_from_bytes that need no square root), and `secp521r1_schnorrsig_sign_inner` (the
  signature for a nonce that is given).

## Assumptions

The hypotheses of `all_correct`, each of the form "this external function satisfies this
specification":

- `H_memcpy`: `memcpy` copies memory values: after it the destination holds the list of memory
  values (of CompCert's memory model) that the source holds, whatever they are
  (`memcpy_memvals_spec` in `by_memvals.v`; the regions do not overlap). It is called in
  `secp521r1_fe_impl_normalize`, `secp521r1_ge_impl_to_bytes` and
  `secp521r1_ge_impl_from_bytes`; the specification that the calls are verified with
  (`memcpy_spec` in `spec_libc.v`, for memory that holds 64-bit values) is derived from it. The
  SHA256 functions and the module call it for bytes; the specification for bytes with known
  values (`memcpy_bytes_spec` in `mem_bytes.v`) is derived from it too.
  `secp256k1_sha256_initialize_midstate` calls it for the eight 32-bit words of a state; the
  specification for arrays of `uint32_t` (`memcpy_u32s_spec` in `by_u32.v`) is the third that is
  derived from it.
- `H_memset`: `memset(p, c, n)`, for a byte c and n > 0, writes c to each of the n bytes at `p`
  and returns `p`: afterwards the memory is an array of n unsigned char with the value c
  (`memset_spec` in `mem_bytes.v`). It is called in `secp521r1_ecmult_gen_gej`, for the
  `secp521r1_ge_storage` that the entries of the table are moved into, and in the module, for
  keys, public key objects and keypairs.
- `H_secp256k1_memzero_explicit`: `secp256k1_memzero_explicit` is memory safe
  (`memzero_explicit_spec` in `cl_spec.v`). Its body assigns the function `memset` to a pointer
  variable, for which Verifiable C has no rule (`cl_memzero_note.v` has the details). This
  hypothesis therefore also stands for the call of `memset` inside it.

Beyond these, the result rests on:

- Rocq's kernel, and the axioms that VST and CompCert use: functional and propositional
  extensionality, excluded middle, extensionality of sets (`Ensembles`), `eq_rect_eq` (of
  `Eqdep`), and two axioms of the real numbers of the standard library. `Print Assumptions
  all_correct_ext` at the end of `generated/all_correct.v` lists them. The mathematics
  (`cv_converge.v`, `p521_prime.v`, `fe_field.v`, `inv_sqrt_theory.v`, `Sc.v`,
  `inv_sqrt_facts.v`, `curve_order2.v`, `cg_group.v`, `generated/n521_prime.v`, `Ecm.v`,
  `curve_order.v`, and the statements about the entries of the tables, `pre_g_table_ok`,
  `pre_g_261_table_ok` and `pre_gen_table_ok`) uses no axiom (`cg_assumptions.v` prints this for
  the group law, `co_assumptions.v` for the order of the group).
- The specifications themselves, and the definitions that they use (`Word.v`, `divstep.v`,
  `Fe.v`, `Sc.v`, `curve.v`, `Ecm.v`): the proofs show that the code agrees with them, not that
  they are what one wants. They are meant to be read.
- CompCert's semantics of C, and `clightgen` (which is not verified: the proofs are about its
  output `generated/fe_ge.v`). CompCert's correctness proof, which is about complete programs
  too, carries what holds of the Clight program to the machine code that CompCert produces; for
  any other compiler it is an assumption that the compiler implements a semantics that agrees
  with CompCert's on this code.

The table of `secp256k1_ctz64_var_debruijn` (`src/util.h`) is a constant that appears in the
specifications as a precondition, `ctz64_table_at gv`, for every function that reaches the
inverse in variable time. It is a variable of the program, and `globals_init` in `gl_globals.v`,
which is about the constants of the next paragraph, has it too.

The constants of the code that functions refer to appear in the specifications as preconditions
(`modinfo_fe_at gv` for the field; `sc_order_at gv`, `sc_order_c_at gv`, `sc_order_half_at gv`
for the scalars; `fe_one_rep gv`, `fe_const_b_rep gv` for the group). `globals_check.v` compares
the initializers of the constants of the field and the group with the values of these
predicates. These six are variables of the program, and `gl_globals.v` proves that its initial
memory gives all of them (`globals_init`; it is stated for `prog`, which has the same variables
as `prog_ext`). `gl_main_example.v` shows how a caller gets them, with a `main` function that is
written there for this purpose and is not part of the program. The module and the functions
below it read more constants (`schnorr_consts gv` in `spec_schnorr.v` has all of them): the
scalar 1, the padding of SHA256, the SHA256 states of the three tags, and the zero bytes that
stand for an absent `aux_rand32`. These are variables of the program too, and `gl_schnorr.v`
proves the same for them (`schnorr_globals_init`).

The three tables are not variables of the program: `precomputed_ecmult.c` and
`precomputed_ecmult_gen.c` are other translation units, and `generated/fe_ge.v` only declares
them. Their predicates (`pre_g_at gv`, `pre_g_261_at gv`, in `ecmult_consts gv`;
`ecmult_gen_table_at gv`, in `ecmult_gen_consts gv`) are preconditions that no theorem here
discharges for the program of the other proofs. `pre_g_table.v` and `pre_gen_table.v` prove them
for the initial memory of the programs `generated/pre_g.v` and `generated/pre_gen.v`. That these
programs are linked with the program of the other proofs into one, in which a declaration and
its definition are the same variable, is what a linker does, and is not formalized here (for the
table of the generator multiplication, `pre_gen_ident` and `pre_gen_decl` say that the
declaration has the name, the type and the attributes of the definition). That table is the one
of the default configuration: a build that selects another one (`COMB_BLOCKS`, `COMB_TEETH`)
compiles another table, and `secp521r1_ecmult_gen_gej` with other constants, and neither is
covered.

## The program that is verified

`fe_ge.c` includes the headers of the library as a build without `VERIFY` does, and
`generated/fe_ge.v` is the output of `clightgen -normalize` for it. What differs from how GCC or
Clang compile the same code:

- the 128-bit integers are the emulated ones (`fe_ge.c` defines
  `USE_FORCE_WIDEMUL_INT128_STRUCT`, as the option
  `--with-test-override-wide-multiply=int128_struct` of `configure` does). A build for a
  compiler that has `__int128` takes the functions of `src/int128_native_impl.h` instead, which
  are not covered: the proofs are about the library in the configuration with the emulated type;
- trailing zero bits are counted by the software emulation, `secp256k1_ctz64_var_debruijn`
  (`fe_ge.c` defines `USE_FORCE_CTZ_DEBRUIJN`, as the option `--with-test-override-ctz=debruijn`
  of `configure` does). Without it `secp256k1_ctz64_var` calls a builtin function of the
  compiler where there is one (`__builtin_ctzl` with GCC and Clang), which is not covered:
  Verifiable C has no means to give a specification to a builtin function. Only the inverse in
  variable time counts trailing zero bits;
- `volatile` is defined away (it is on the local copy of the flag in `fe_cmov`,
  `fe_storage_cmov` and `scalar_cmov`, on the mask of a tooth in `ecmult_gen_gej`, and on the
  copy of the flag in `secp256k1_memczero`);
- `ASSERT_INT_CONST_AND_DO(expr, stmt)` is just `stmt` (`fe_ge.c` explains why);
- `restrict` (`SECP256K1_RESTRICT`, on an argument of `fe_mul`, `fe_mul_inner` and `fe_sqrt`)
  has no meaning in CompCert's semantics, so the proofs do not check it as such. The
  specifications of these functions do not allow the object that is written to overlap with that
  argument;
- `fe_ge.c` includes `src/secp256k1.c`, the translation unit that the module is a part of, with
  `SECP256K1_API` defined as `static` (and `SECP256K1_BUILD` and `ENABLE_MODULE_SECP521R1`, as
  the build defines them). The functions of the public headers then have internal linkage, and
  CompCert leaves out those that the verified functions do not use, which is nearly all of the
  library. The functions that are translated are the same as without it;
- `SECP256K1_CHECKMEM_DEFINE`, which `secp256k1_declassify` is made of, is nothing in a build
  without valgrind or the memory sanitizer, so that function only reads the flag;
- CompCert's preprocessor does not define `__GNUC__`, so `util.h` takes its portable variants
  (for instance in `secp256k1_memzero_explicit`).

The first two are configurations of the library that its tests can run. To test the code that
is verified in these respects, build the library with both overrides:

    ./configure --with-test-override-wide-multiply=int128_struct --with-test-override-ctz=debruijn
    make check

(with CMake: `-DSECP256K1_TEST_OVERRIDE_WIDE_MULTIPLY=int128_struct` and
`-DSECP256K1_TEST_OVERRIDE_CTZ=debruijn`). The CI has jobs with both overrides
(`WIDEMUL: 'int128_struct', CTZ: 'debruijn'` in `.github/workflows/ci.yml`).

The proofs are for 64-bit x86 as CompCert models it (`int` 32 bits, `long` and pointers 64 bits,
little endian). The checks of a `VERIFY` build (`VERIFY_CHECK`, the `magnitude` and `normalized`
members of `secp521r1_fe`) are not part of the program; the rules that they check are in the
specifications instead, as preconditions and postconditions (the list of differences below has
the exceptions).

## Not covered

- A statement about the executions of a complete program (see "What is proved").
- Termination, as said above.
- Constant-time behaviour, and everything else that is not about values and memory safety. In
  particular the specifications of the functions that clear memory (`fe_clear`, `scalar_clear`,
  `ge_clear`, `gej_clear`, `secp256k1_memclear_explicit`) only say that they are memory safe.
- The `VERIFY` build, the build with native 128-bit integers, and compilers other than CompCert.
- The configuration of the exhaustive tests (`EXHAUSTIVE_TEST_ORDER`), with its own scalar code
  (`scalar_low*.h`) and its own curve.
- What the bytes are that `secp521r1_ge_to_bytes` writes. Its specification says that
  `secp521r1_ge_from_bytes` reads the coordinates back from them (as an element that is not
  infinity), and that they are 144 bytes of memory, but code that looks at the individual bytes
  cannot be verified with it: what Verifiable C knows about an integer in memory does not
  determine its bytes (in CompCert's memory model a 64-bit integer can also be stored as eight
  "fragments" that read back as the integer but not as bytes).
- What makes the objects that the specifications take as given. The functions of
  `src/secp256k1.c` that create, copy, randomize and destroy contexts are not verified, and
  neither are the functions that they call for this: `secp521r1_ecmult_gen_context_build` and
  `secp521r1_ecmult_gen_blind`, which leave the context of the multiplication of the generator
  (`ecmult_gen_ctx_at`), and `secp256k1_hash_ctx_init`, which sets the pointer to the
  compression function (`hash_ctx_at`). The specifications of the module are for a context as
  these functions leave it; that they leave such a context is by reading. `ctx_base_at` asks for
  the hash context and for the member `declassify`, which `secp256k1_context_static` has too: it
  is the context of every function but `secp521r1_keypair_create` and
  `secp521r1_schnorrsig_sign`. These two multiply the generator, and their `ctx_at` asks for a
  built `secp521r1_ecmult_gen_context` as well, which the header says as "not
  secp256k1_context_static".
- What the functions do for invalid arguments. The specifications are for valid arguments:
  pointers that are not NULL (except where the header allows NULL), a context of the library,
  public key and keypair objects that functions of the library filled in, and a message to
  sign of fewer than 2^32 - 132 bytes (the header: "Must be less than 2^32 - 132"; the document
  has the same limit for the message of Sign). For these no argument check (`ARG_CHECK`) fails.
  The other branch of each check, which calls the illegal-argument callback of the context and
  returns 0, is not reachable then, and `secp256k1_callback_call` has no specification. So
  nothing is said about a keypair that was not made by `secp521r1_keypair_create` with the
  result 1 (the header of `secp521r1_schnorrsig_sign`: "Returns 0: the keypair was invalid"),
  or about a public key object that is all zeros.
- The other functions of `hash_impl.h` (HMAC-SHA256 and the generator of RFC 6979), the programs
  that compute the tables, and the code of the other curve and of the other modules.

### Where a specification says less, or more, than the header

- `secp256k1_modinv64_521_update_fg_62` and `_var`: that the limbs of the result are in range
  has the precondition that the new values of f and g are, which the callers have from the
  bounds on divsteps.
- `i128_rshift` and `u128_rshift` take a shift below 128 (the code has a `VERIFY_CHECK` for it;
  `int128.h` does not say it). `i128_to_i64` accepts any value (the code has a `VERIFY_CHECK`
  against the others).

For the field:

- `fe_add`, `fe_cmov` and `fe_storage_cmov` do not allow both arguments to be the same object.
  No code outside the tests does that.
- `fe_from_storage` and `fe_storage_cmov` need stored values below p, which is what
  `fe_to_storage` writes (the code only splits the words into limbs, so for other values the
  result would not be normalized).
- `fe_copy` is specified for valid elements of any magnitude up to 32, where `field.h` says that
  a copy performs no checks.
- `fe_inv` and `fe_inv_var` give magnitude 1 also for an input of magnitude 0 (the header: 0).
- Stronger than the header, because the code does more than it promises: `fe_set_b66_mod` gives
  a normalized result, `fe_set_b66_limit` leaves a valid element also when it fails, and
  `fe_mul` allows `a` and `b` to be the same object when `r` is another one.

For the scalars:

- The functions that only read a scalar (`scalar_is_zero`, `scalar_eq`, the two
  `scalar_get_bits` functions, `scalar_get_b66`, `scalar_split_261`) and the arguments of the
  arithmetic are specified for scalars below n, which is what a `VERIFY` build checks. The code
  of the first group works on any limbs.
- `scalar_get_bits_limb32` needs the bits to be in one 32-bit part of the scalar, as `scalar.h`
  says; the code needs only that they are in one 64-bit limb.
- `scalar_cmov` does not allow both arguments to be the same object, and `scalar_split_261` does
  not allow `r1` and `r2` to be the same object. No code does that.
- `scalar_reduce` takes 0 or 1 as `overflow`, and for 1 a number that is n or more; its comment
  asks for a number below 2n, which is what makes the result a scalar and what its callers have.
  `scalar_reduce_512` is specified for numbers below 2^1042 (a product of two scalars is), and
  `scalar_fold` for the arguments that make its result exact: the number in `l` is below 2^(521
  + 64 `high_limbs`) (the code ignores the upper 55 bits of the last limb), the result fits in
  `out_limbs` limbs, and `out_limbs` is at least 9 and at least `high_limbs` + 4. The comment of
  `scalar_fold` in the C code leaves these to its callers.
- Stronger than `scalar.h`, because the code does more than it promises: `scalar_set_b66_seckey`
  leaves the number modulo n in `r` also when it returns 0 (the module reads `r` in that case);
  `scalar_copy`, `scalar_cmov`, `scalar_check_overflow`, `scalar_reduce` and `scalar_mul_512`
  are specified for any limbs, which a `VERIFY` build would reject in `scalar_cmov` and
  `scalar_reduce`.

For the group:

- `gej_add_ge` says what the result is for points on the curve only (the formulas of the code
  are for those); `gej_eq_var` and `gej_eq_ge_var` determine the return value for points on the
  curve only.
- `ge_set_gej` and `ge_set_gej_var` say that the Jacobian argument still stands for the same
  point afterwards, not what its coordinates are; for infinity the coordinates of the result are
  not specified.
- `gej_double_var` does not say what `*rzr` is when the input is infinity.
- `gej_double`, `gej_double_var`, `gej_add_var` and `gej_add_ge_var` say what the result is only
  if the first point is not of order 2 (`pt_odd`). Every point of the curve is such a point
  (`on_curve_odd`).
- Where a result is infinity, the specifications give the flag and the magnitudes of the
  coordinates, not their values (the code sets them to 0).
- `gej_add_var` does not allow `r` to be the same object as `b`, and `ge_storage_cmov` does not
  allow both arguments to be the same object. No code outside the tests does that.
- An argument of another type than the result is a separate object: `rzr` (of `gej_double_var`,
  `gej_add_var`, `gej_add_ge_var`) does not point into `r`, `a` or `b`, and the field elements
  that `gej_rescale`, `ge_set_xy` and `ge_set_xo_var` read are not part of `r`. The callers in
  the library pass separate objects.
- `ge_from_storage`, `ge_from_bytes` and `ge_storage_cmov` need stored values below p, as the
  functions of the field do.
- `ge_set_all_gej_var` needs every element of the array to stand for a point (infinity, or Z not
  0 modulo p), and valid pointers also for a length of 0. For other arrays its specification
  says nothing, not even memory safety. `ge_set_gej_zinv` has a case for the third argument
  pointing into the first, which is how `ge_set_all_gej_var` calls it.
- `ge_set_xo_var` takes the parity argument as 0 or 1.
- `ge_copy` and `gej_copy` are specified for valid elements only.
- Stronger than the header, because the code does more than it promises: `ge_set_gej_zinv`,
  `ge_to_storage` and `ge_to_bytes` accept infinity and `gej_rescale` accepts a factor of 0 (the
  code has a `VERIFY_CHECK` against each); `ge_is_in_correct_subgroup` needs only a pointer.

For the multiplication of points:

- Everything is for points of the curve (`on_curve`), in coordinates that stand for them. For
  other coordinates the specifications say nothing, not even memory safety.
- A result is given as the point that it stands for (`gej_is`), not as coordinates.
- `ecmult_wnaf` and `ecmult_wnaf_small` do not say that two digits that are not 0 have at least
  w - 1 zeros between them, which the comment in the C code promises (it matters for the speed,
  not for the result). The result is the index after the last digit that is not 0 (the comment
  calls it the number of set values). The scalar has to fit into `len` digits (below 2^(len-1)
  in absolute value, after the subtraction of n for a scalar of 521 bits), which holds for `len`
  = 521 always, and for the two halves of a scalar that `scalar_split_261` gives with `len` =
  262.
- These two functions take windows up to 30 (`ecmult_wnaf_small`: 8), and are called with 14 or
  less. The `VERIFY_CHECK` in `ecmult_wnaf` allows 31, for which `carry << w` shifts a 1 into
  the sign bit of an `int`, which C leaves undefined; so 30 is the largest window for which the
  code can be proved.
- The two `ecmult_table_get_ge` functions need an odd digit whose entry is in the table (the
  code has a `VERIFY_CHECK` for both).

For the multiplication of the generator:

- `ecmult_gen_gej` and `ecmult_gen_ge` are for a context that is built (the code has a
  `VERIFY_CHECK` for it), and `ecmult_gen_context_is_built` is specified for such a context
  only, where it returns 1.
- A result is given as the point that it stands for (`gej_is`; affine coordinates of that point
  for `ecmult_gen_ge`). Nothing is said about the values that the function leaves in its local
  variables before it clears them: clearing is specified as memory safe, as everywhere.
- The result of `ecmult_gen_ge` is not part of the context. `secp521r1_ecmult_gen_blind`, which
  is not verified, calls it with the member `ge_offset` of the context as the result.
- `memset` is specified for a length that is not 0, which every call has.

For SHA256:

- `secp256k1_sha256_write` is for a total of less than 2^64 bytes, `secp256k1_sha256_finalize`
  for less than 2^61 (the length in bits is a 64-bit number; FIPS 180-4 has the same limit), and
  `secp256k1_sha256_initialize_tagged` for a tag below 2^61 bytes. `hash.h` does not mention a
  limit.
- The functions that take a pointer and a length (`bytes_at0`) need no memory at the pointer for
  the length 0.
- `secp256k1_sha256_finalize` leaves the object without known contents, which is what the code
  does (it does not clear it), and the state must come from `secp256k1_sha256_initialize`,
  `secp256k1_sha256_initialize_tagged` or `secp256k1_sha256_initialize_midstate`, and writes:
  the buffer and the counter agree (`sha256_at`).
- `secp256k1_sha256_initialize_midstate` is for words that are the SHA256 state after some
  bytes, with the length of these bytes, a multiple of 64, as the argument `bytes`. The function
  itself takes any eight words.

For the module:

- The message of a verification is shorter than 2^60 bytes, where the header names no limit.
  The challenge hash takes 196 bytes more than the message, which has to stay below the limit
  of SHA256 above. (The message of a signature is shorter than 2^32 - 132 bytes, as the header
  and the document require.)
- The pointer of an empty message (`msg_at`) is NULL, or points to a byte of memory or just past
  one. The code compares it with NULL and does nothing else with it, and C defines that
  comparison for these pointers.
- The context and the key objects are valid ones: see "Not covered" above for `ctx_base_at` and
  `ctx_at`, and for what is not said about invalid arguments.
- `secp521r1_keypair_create` leaves, for an invalid secret key, 66 zero bytes and the stored
  form of the coordinates (0, 0) (`keypair_zero`). In the memory of the machine that form is 144
  zero bytes; the predicate for stored coordinates (`ge_bytes_rep`) says less, because a group
  element is stored by `memcpy` of 64-bit words. `secp521r1_ec_pubkey_parse` leaves 144 zero
  bytes for a rejected input, as bytes, because it writes them with `memset`.
- `secp521r1_schnorrsig_sign` returns 0 only if the nonce is 0 or not below n, since the keypair
  is valid. Nothing is said about how likely that is.
- The output buffers are separate from the inputs (the signature from the message, the
  serialized key from the key object, and so on). The header does not say whether they may
  overlap.
- `secp256k1_memczero` takes memory with known bytes, and a flag that is 0 or 1 (the comment in
  `util.h` says the same about the flag).
- `Sign`, `Verify` and `PubKey` of `Schnorr.v` are defined for byte lists of any length, where
  the document has arrays of 66 and 131 bytes, and they do not test the length: `Verify` gives
  the same for a signature and for the signature with more bytes after it. The specifications
  use them for lists of these lengths only.

## Files

- `fe_ge.c`: the program, as a file that includes the code of the library. `pre_g.c` and
  `pre_gen.c`: the same for the translation units with the tables (`precomputed_ecmult.c` and
  `precomputed_ecmult_gen.c`).
- `check.sh`: compares the C code with its translation in `generated/` (see above).
- `base.v`: the types of the program and tactics. `spec_*.v`, `*_spec.v`: specifications (a few
  are in the file of their proof; `generated/FUNCTIONS.md` says where each one is).
- `verif_*.v`: one lemma `body_...` per C function. `*_lemmas.v`, `*_model.v`, `*_base.v`,
  `*_tac.v` and the like: what they need. The prefixes: `mi1`..`mi8` modular inverse; `i128`
  128-bit integers; `fe`, `mul`, `sqr`, `norm`, `ops`, `conv`, `inv` field; `cl` clearing; `sc`,
  `sca`..`sch` scalars; `gs`, `ga`, `gc`, `gm`, `gb`, `gej`, `by` group; `ea`..`ec`
  multiplication of points (`ea` tables of odd multiples, `eb` digits, `ec` Strauss' algorithm
  and `secp521r1_ecmult`; `ecm_lemmas.v` has lemmas for several of them); `gl` constants; `eg`
  multiplication of the generator; `mem` `memcpy` and `memset` on bytes; `sha` SHA256; `sb`,
  `sk`, `sn`, `ss` the module (bytes and encodings, keys, hashes and nonces, signing and
  verification).
- `ctz_lemmas.v`, `verif_ctz.v`: counting trailing zero bits (`secp256k1_ctz64_var` and its
  software emulation).
- The mathematics that the specifications and the proof about the number of points use:
  `Word.v`, `Fe.v`, `divstep.v`, `cv_*.v`, `fe_field.v`, `inv_sqrt_theory.v`, `p521_prime.v`
  (2^521 - 1 is prime), `Sc.v`, `inv_sqrt_facts.v`, `curve.v`, `curve_order2.v`, `cg_*.v`,
  `Ecm.v`, `curve_order.v`, `co_*.v` (n is the number of points of the curve),
  `generated/n521_prime*.v`, `ecpp_check.v` (n is prime), `eg_model.v`, `eg_comb.v` (the comb of
  the multiplication of the generator), `Sha256.v` (FIPS 180-4), `Schnorr.v` (the signature
  scheme of the document), `Schnorr_props.v`, `sp_*.v` (what holds of the scheme).
- `pre_g_table.v`, `pg_*.v`: the tables. `pg_decode.v` and `pg_lists.v` compute the entries from
  the initializers in `generated/pre_g.v`, `pg_check_g.v` and `pg_check_g_261.v` check them, and
  `pg_init.v` is about the initial memory.
- `pre_gen_table.v`, `pgn_*.v`: the table of the multiplication of the generator. `pgn_lists.v`
  computes the entries from the initializer in `generated/pre_gen.v`, `pgn_comb.v` has the test
  of such a table and the proof of what it implies, and `pgn_check.v` runs it; `pg_curve.v`,
  `pg_decode.v` and `pg_init.v` are used for this table too.
- `gen_all.py`: writes the theorem that combines everything, and the list of the functions
  (`make theorem`), and prints the specifications (`make specs`).
- `generated/`: the files that tools wrote, and no others. They are not edited by hand.
  `clightgen` wrote the programs `fe_ge.v`, `pre_g.v` and `pre_gen.v` (`./check.sh --update`),
  and `gen_all.py` the theorem, `all_defs.v`, `all_part_*.v` and `all_correct.v`, and
  `FUNCTIONS.md`, which has the status of every function and the hypotheses of the theorem.
- More files of `generated/` only change if their script is run again, which `make` does not do.
  `gen_models.py` wrote `mul_model.v`, the multiplication and the squaring of the field as Rocq
  functions, from the C source (`python3 gen_models.py ../src/secp521r1/field_9x58_int128_impl.h
  generated/mul_model.v`). Nothing depends on that translation being right: the proofs show that
  the C functions compute these models. `gen_n521_prime.py` wrote `n521_prime.v` and
  `n521_prime_1.v` to `n521_prime_6.v`; it needs PARI (the Python package `cypari2`).

## Building

Needs Rocq 9.2, CompCert (the opam package `coq-compcert` 3.18; its `clightgen` reports 3.17),
VST 2.17 and Coqprime, for instance from opam: `opam install coq-compcert coq-vst coq-coqprime`.

    make -j 40      # compiles the files *.v here and in generated/
    make theorem    # writes the files of gen_all.py again
    make specs      # prints the specifications of the functions; needs only Python
    make clean

The long files: `cv_converge.v` takes 18 minutes (one computation), `verif_fe_mul_inner.v` 9
minutes and 10 GB of memory, the six files `generated/n521_prime_1.v` to
`generated/n521_prime_6.v` 4 to 5 minutes each, `verif_sha_transform_impl.v` 3 minutes, and
`generated/pre_g.v`, the two tables as a Rocq term, 30 minutes and 5.5 GB; it also needs more
stack than the usual 8 MB, which the Makefile asks for (`ulimit -s`). Nothing but the proofs
about the tables waits for it (two more minutes). With `-j 40` on a machine with 64 cores
everything takes a little over half an hour.

`gen_all.py` finds the lemmas `body_...` in the files `verif_*.v` by their text (its first
comment says which forms it knows). If a function has a specification in one of the shared lists
and no lemma, the script names it, writes nothing and fails. `make theorem
GENFLAGS=--assume-missing` writes the theorem all the same: every such function is then a
hypothesis of `all_correct` and `all_correct_ext` ("its body satisfies its specification",
`semax_body Vprog Gfull f_... spec`), and `generated/FUNCTIONS.md` has it as not proved. If a
lemma is stated with another specification than the shared list has for its function (a
`..._spec'`), the theorem has the specification of the lemma, and the script says so; a lemma
about a caller of this function has to be stated with the same one. The script puts at most 24
functions in one file `generated/all_part_*.v` and writes as many files as that takes, which is
why `make` compiles the files that it finds, and `_CoqProject` has the options and no list of
files.

`make specs` is for reading the specifications without the proofs. For every function of the
program that has one, in the order of the program, it prints the definition as its file has it,
with the comment before it, after a line with the C function, its status and the file. `make
specs FUNCS="secp256k1_modinv64_521 secp256k1_i128_*"` prints those of the named functions only:
C names or names of specifications, in which `*` stands for any text and `?` for any character.
The script takes the text from the files, as it does for the theorem, so nothing has to be
compiled. What Rocq has for a specification is what `Print` shows for its name, in a file that
imports `fv521.base` and the file of the specification. The predicates and functions that the
specifications are written with are defined in the same files and in the files that they import;
the output does not have them.

`clightgen` writes its output again even when nothing changed, and `make` would then compile
everything again. `./check.sh` does not touch the files, and `./check.sh --update` only writes a
file whose text changes.
