# Machine-checked proofs

This directory has proofs, checked by Rocq, that C functions of this library do what their
specifications here say:

- the modular inverse for moduli of up to 521 bits (`secp256k1_modinv64_521` and
  `secp256k1_modinv64_521_var` of `src/modinv64_impl.h`, and what they call);
- the field of the secp521r1 module (`src/secp521r1/field*.h`);
- its scalars (`src/secp521r1/scalar.h`, `scalar_impl.h`, `scalar_9x64*.h`);
- its group (`src/secp521r1/group*.h`);
- the functions below these that they use: functions of the emulated 128-bit integers
  (`src/int128_struct_impl.h`), and `secp256k1_ctz64_var` with its software emulation
  `secp256k1_ctz64_var_debruijn`, `secp256k1_read_be64`, `secp256k1_write_be64` and
  `secp256k1_memclear_explicit` of `src/util.h`.

The tools are CompCert's `clightgen`, which translates the C code into a Rocq term, and
Verifiable C (VST), a program logic for that term which is itself proved sound in Rocq with
respect to CompCert's semantics of C.

`generated/FUNCTIONS.md` lists every function of the program that is verified, with its status,
specification and lemma, and what is assumed. The functions whose names end in `_verify` or
`_verify_magnitude` do nothing in a build without `VERIFY`, and their specifications say nothing
more than that.

## Is the code still the code of the proofs?

    ./check.sh

answers this in a few seconds. The proofs are about the program `generated/fe_ge.v`, which
`clightgen` wrote for `fe_ge.c`, a file that includes the code of the library. The script
translates the C code again and compares, ignoring white space. If it says that nothing differs,
the proofs are proofs about the code as it is now, and nothing has to be compiled. That is so
after every change that the translation does not see: comments, white space, the names of
macros, `VERIFY_CHECK`s, and code that the verified functions do not use (other modules, tests,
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

Two properties of the C code are there for the proofs, and differ from the code for secp256k1:

- The structures that the proofs name have tags (`typedef struct secp256k1_uint128 { ... }
  secp256k1_uint128;`). `clightgen` numbers a structure without a tag by its position in the
  translation unit, system headers included, so that its name changes with every declaration
  before it.
- Structures are copied by functions (`secp256k1_modinv64_521_signed62_copy`,
  `secp521r1_fe_copy`, `secp521r1_scalar_copy`, `secp521r1_ge_copy`, `secp521r1_gej_copy`) and
  not by assignments, for which Verifiable C has no rule.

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

## Assumptions

The hypotheses of `all_correct`, each of the form "this external function satisfies this
specification":

- `H_memcpy`: `memcpy` copies memory values: after it the destination holds the list of memory
  values (of CompCert's memory model) that the source holds, whatever they are
  (`memcpy_memvals_spec` in `by_memvals.v`; the regions do not overlap). It is called in
  `secp521r1_fe_impl_normalize`, `secp521r1_ge_impl_to_bytes` and
  `secp521r1_ge_impl_from_bytes`; the specification that the calls are verified with
  (`memcpy_spec` in `spec_libc.v`, for memory that holds 64-bit values) is derived from it.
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
  `inv_sqrt_facts.v`, `curve_order2.v`, `cg_group.v`) uses no axiom (`cg_assumptions.v` prints
  this for the group law).
- The specifications themselves, and the definitions that they use (`Word.v`, `divstep.v`,
  `Fe.v`, `Sc.v`, `curve.v`): the proofs show that the code agrees with them, not that they are
  what one wants. They are meant to be read.
- CompCert's semantics of C, and `clightgen` (which is not verified: the proofs are about its
  output `generated/fe_ge.v`). CompCert's correctness proof, which is about complete programs
  too, carries what holds of the Clight program to the machine code that CompCert produces; for
  any other compiler it is an assumption that the compiler implements a semantics that agrees
  with CompCert's on this code.

The table of `secp256k1_ctz64_var_debruijn` (`src/util.h`) is a constant that appears in the
specifications as a precondition, `ctz64_table_at gv`, for every function that reaches the
inverse in variable time.

The constants of the code that functions refer to appear in the specifications as preconditions
(`modinfo_fe_at gv` for the field; `sc_order_at gv`, `sc_order_c_at gv`, `sc_order_half_at gv`
for the scalars; `fe_one_rep gv`, `fe_const_b_rep gv` for the group). `globals_check.v` compares
the initializers of the constants of the field and the group with the values of these
predicates.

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
  `fe_storage_cmov` and `scalar_cmov`);
- `ASSERT_INT_CONST_AND_DO(expr, stmt)` is just `stmt` (`fe_ge.c` explains why);
- `restrict` (`SECP256K1_RESTRICT`, on an argument of `fe_mul`, `fe_mul_inner` and `fe_sqrt`)
  has no meaning in CompCert's semantics, so the proofs do not check it as such. The
  specifications of these functions do not allow the object that is written to overlap with that
  argument;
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

## Files

- `fe_ge.c`: the program, as a file that includes the code of the library.
- `check.sh`: compares the C code with its translation in `generated/` (see above).
- `base.v`: the types of the program and tactics. `spec_*.v`, `*_spec.v`: specifications (a few
  are in the file of their proof; `generated/FUNCTIONS.md` says where each one is).
- `verif_*.v`: one lemma `body_...` per C function. `*_lemmas.v`, `*_model.v`, `*_base.v`,
  `*_tac.v` and the like: what they need. The prefixes: `mi1`..`mi8` modular inverse; `i128`
  128-bit integers; `fe`, `mul`, `sqr`, `norm`, `ops`, `conv`, `inv` field; `cl` clearing; `sc`,
  `sca`..`sch` scalars; `gs`, `ga`, `gc`, `gm`, `gb`, `gej`, `by` group.
- `ctz_lemmas.v`, `verif_ctz.v`: counting trailing zero bits (`secp256k1_ctz64_var` and its
  software emulation).
- The mathematics that the specifications use: `Word.v`, `Fe.v`, `divstep.v`, `cv_*.v`,
  `fe_field.v`, `inv_sqrt_theory.v`, `p521_prime.v` (2^521 - 1 is prime), `Sc.v`,
  `inv_sqrt_facts.v`, `curve.v`, `curve_order2.v`, `cg_*.v`.
- `gen_all.py`: writes the theorem that combines everything, and the list of the functions
  (`make theorem`), and prints the specifications (`make specs`).
- `generated/`: the files that tools wrote, and no others. They are not edited by hand.
  `clightgen` wrote the program `fe_ge.v` (`./check.sh --update`), and `gen_all.py` the theorem,
  `all_defs.v`, `all_part_*.v` and `all_correct.v`, and `FUNCTIONS.md`, which has the status of
  every function and the hypotheses of the theorem.
- One more file of `generated/` only changes if its script is run again, which `make` does not
  do. `gen_models.py` wrote `mul_model.v`, the multiplication and the squaring of the field as
  Rocq functions, from the C source (`python3 gen_models.py
  ../src/secp521r1/field_9x58_int128_impl.h generated/mul_model.v`). Nothing depends on that
  translation being right: the proofs show that the C functions compute these models.

## Building

Needs Rocq 9.2, CompCert (the opam package `coq-compcert` 3.18; its `clightgen` reports 3.17),
VST 2.17 and Coqprime, for instance from opam: `opam install coq-compcert coq-vst coq-coqprime`.

    make -j 40      # compiles the files *.v here and in generated/
    make theorem    # writes the files of gen_all.py again
    make specs      # prints the specifications of the functions; needs only Python
    make clean

The long files: `cv_converge.v` takes 18 minutes (one computation), `verif_fe_mul_inner.v` 9
minutes and 10 GB of memory.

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
