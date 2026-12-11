# Machine-checked proofs

This directory has proofs, checked by Rocq, that C functions of this library do what their
specifications here say:

- the modular inverse for moduli of up to 521 bits (`secp256k1_modinv64_521` and
  `secp256k1_modinv64_521_var` of `src/modinv64_impl.h`, and what they call);
- the functions below these that they use: functions of the emulated 128-bit integers
  (`src/int128_struct_impl.h`), and `secp256k1_ctz64_var` with its software emulation
  `secp256k1_ctz64_var_debruijn` of `src/util.h`.

The tools are CompCert's `clightgen`, which translates the C code into a Rocq term, and
Verifiable C (VST), a program logic for that term which is itself proved sound in Rocq with
respect to CompCert's semantics of C.

`generated/FUNCTIONS.md` lists every function of the program that is verified, with its status,
specification and lemma, and what is assumed.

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
- Structures are copied by functions (`secp256k1_modinv64_521_signed62_copy`) and not by
  assignments, for which Verifiable C has no rule.

## What is proved

`generated/all_correct.v` (written by `gen_all.py`) ends in

    Theorem all_correct :
      semax_func Vprog Gfull (Genv.globalenv prog_ext) (prog_funct prog_ext) Gfull.

`Check @all_correct` at the end of the file prints the statement. Its hypotheses would be
everything that is assumed about code, one for every function that is taken as an external
function with a specification, and it has none: nothing is assumed about code ("Assumptions"
below). `all_correct_ext` is the same statement for the external specification of Verifiable C
that is made of the specifications of such functions (`Espec_ext`).

`prog_ext` is the program: `prog` of `generated/fe_ge.v`, in which the functions that are not
verified are external functions, that is, their definitions are replaced by declarations of the
same type (`prog_ext_defs` states this, and that nothing else differs). There is no such
function here, so `prog_ext` has the definitions of `prog`. `Gfull` gives a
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
- 128-bit integers (`spec_modinv_inner.v`): the functions of the emulated type compute the
  unsigned or signed 128-bit operations.

## Assumptions

`all_correct` has no hypotheses: no function of this program is taken as an external function,
and none calls a function of the C library. The result rests on:

- Rocq's kernel, and the axioms that VST and CompCert use: functional and propositional
  extensionality, excluded middle, extensionality of sets (`Ensembles`), `eq_rect_eq` (of
  `Eqdep`), and two axioms of the real numbers of the standard library. `Print Assumptions
  all_correct_ext` at the end of `generated/all_correct.v` lists them. The mathematics
  (`cv_converge.v`) uses no axiom.
- The specifications themselves, and the definitions that they use (`Word.v`, `divstep.v`): the
  proofs show that the code agrees with them, not that they are what one wants. They are meant
  to be read.
- CompCert's semantics of C, and `clightgen` (which is not verified: the proofs are about its
  output `generated/fe_ge.v`). CompCert's correctness proof, which is about complete programs
  too, carries what holds of the Clight program to the machine code that CompCert produces; for
  any other compiler it is an assumption that the compiler implements a semantics that agrees
  with CompCert's on this code.

The table of `secp256k1_ctz64_var_debruijn` (`src/util.h`) is a constant that appears in the
specifications as a precondition, `ctz64_table_at gv`, for every function that reaches the
inverse in variable time.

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
- `ASSERT_INT_CONST_AND_DO(expr, stmt)` is just `stmt` (`fe_ge.c` explains why);
- CompCert's preprocessor does not define `__GNUC__`, so `util.h` takes its portable variants.

The first two are configurations of the library that its tests can run. To test the code that
is verified in these respects, build the library with both overrides:

    ./configure --with-test-override-wide-multiply=int128_struct --with-test-override-ctz=debruijn
    make check

(with CMake: `-DSECP256K1_TEST_OVERRIDE_WIDE_MULTIPLY=int128_struct` and
`-DSECP256K1_TEST_OVERRIDE_CTZ=debruijn`). The CI has jobs with both overrides
(`WIDEMUL: 'int128_struct', CTZ: 'debruijn'` in `.github/workflows/ci.yml`).

The proofs are for 64-bit x86 as CompCert models it (`int` 32 bits, `long` and pointers 64 bits,
little endian). The checks of a `VERIFY` build (`VERIFY_CHECK`) are not part of the program; the
rules that they check are in the specifications instead, as preconditions and postconditions
(the list of differences below has the exceptions).

## Not covered

- A statement about the executions of a complete program (see "What is proved").
- Termination, as said above.
- Constant-time behaviour, and everything else that is not about values and memory safety.
- The `VERIFY` build, the build with native 128-bit integers, and compilers other than CompCert.

### Where a specification says less, or more, than the header

- `secp256k1_modinv64_521_update_fg_62` and `_var`: that the limbs of the result are in range
  has the precondition that the new values of f and g are, which the callers have from the
  bounds on divsteps.
- `i128_rshift` takes a shift below 128 (the code has a `VERIFY_CHECK` for it; `int128.h` does
  not say it). `i128_to_i64` accepts any value (the code has a `VERIFY_CHECK` against the
  others).

## Files

- `fe_ge.c`: the program, as a file that includes the code of the library.
- `check.sh`: compares the C code with its translation in `generated/` (see above).
- `base.v`: the types of the program and tactics. `spec_*.v`, `*_spec.v`: specifications (a few
  are in the file of their proof; `generated/FUNCTIONS.md` says where each one is).
- `verif_*.v`: one lemma `body_...` per C function. `*_lemmas.v`, `*_model.v`, `*_base.v`,
  `*_tac.v` and the like: what they need. The prefixes: `mi1`..`mi8` modular inverse.
- `ctz_lemmas.v`, `verif_ctz.v`: counting trailing zero bits (`secp256k1_ctz64_var` and its
  software emulation).
- The mathematics that the specifications use: `Word.v`, `Fe.v`, `divstep.v`, `cv_*.v`.
- `gen_all.py`: writes the theorem that combines everything, and the list of the functions
  (`make theorem`), and prints the specifications (`make specs`).
- `generated/`: the files that tools wrote, and no others. They are not edited by hand.
  `clightgen` wrote the program `fe_ge.v` (`./check.sh --update`), and `gen_all.py` the theorem,
  `all_defs.v`, `all_part_*.v` and `all_correct.v`, and `FUNCTIONS.md`, which has the status of
  every function and the hypotheses of the theorem.

## Building

Needs Rocq 9.2, CompCert (the opam package `coq-compcert` 3.18; its `clightgen` reports 3.17),
VST 2.17 and Coqprime, for instance from opam: `opam install coq-compcert coq-vst coq-coqprime`.

    make -j 40      # compiles the files *.v here and in generated/
    make theorem    # writes the files of gen_all.py again
    make specs      # prints the specifications of the functions; needs only Python
    make clean

The long files: `cv_converge.v` takes 18 minutes (one computation).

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
