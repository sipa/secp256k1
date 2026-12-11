# Builds the proofs. Needs Rocq 9.2, CompCert, VST 2.17 and Coqprime (see README.md).
#
#   make            compile everything: the files *.v of this directory (but not wip_*.v)
#                   and the files generated/*.v, which tools wrote
#   make theorem    write the files of gen_all.py again (generated/all_defs.v, all_part_*.v,
#                   all_correct.v and FUNCTIONS.md): after a change of the program, of the
#                   specifications or of the lemmas
#   make theorem GENFLAGS=--assume-missing
#                   the same when some functions have a specification and no lemma yet:
#                   they become hypotheses of the theorem (see gen_all.py). Without the
#                   flag gen_all.py names them and stops, and nothing is written.
#   make specs      print the specifications of the functions, and nothing else: the text of
#                   their definitions, in the order of the program (gen_all.py --specs).
#                   This compiles nothing and needs only Python.
#   make specs FUNCS="secp256k1_modinv64_521 secp256k1_i128_*"
#                   the same for these functions only: C names or names of specifications,
#                   which can have * and ?
#   make clean
#
# check.sh compares the programs generated/fe_ge.v, generated/pre_g.v and generated/pre_gen.v
# with the C code, and writes them again.
#
# The stack limit is raised for the build: pre_g.v, the tables of precomputed_ecmult.c as a
# term, needs more than the usual 8 MB.

GENFLAGS =
FUNCS =
# _CoqProject has the options only. The files are the ones that are there, because the tools
# decide how many files generated/ has.
VFILES = $(sort $(filter-out wip_%.v,$(wildcard *.v)) $(wildcard generated/*.v))

all: Makefile.coq
	ulimit -s unlimited 2>/dev/null || ulimit -s 1048576 2>/dev/null || true; \
	$(MAKE) -f Makefile.coq

# Written every time, for the files that there are now. This does not compile anything again.
Makefile.coq: FORCE
	@rocq makefile -f _CoqProject -o Makefile.coq $(VFILES)

theorem:
	python3 -B gen_all.py $(GENFLAGS)

# set -f: the shell leaves the * and ? of FUNCS alone.
specs:
	@set -f; python3 -B gen_all.py --specs $(FUNCS)

clean: Makefile.coq
	$(MAKE) -f Makefile.coq clean
	rm -f Makefile.coq Makefile.coq.conf

FORCE:

.PHONY: all theorem specs clean FORCE
