#!/bin/sh
# Checks that the proofs of this directory are about the C code of this tree.
#
#   ./check.sh             translates the C code again with clightgen and compares the result
#                          with the programs that the proofs are about, generated/fe_ge.v,
#                          generated/pre_g.v and generated/pre_gen.v. This takes a few seconds,
#                          and it is all that a change of the C code needs if it says that
#                          nothing differs.
#   ./check.sh --update    writes generated/fe_ge.v, generated/pre_g.v and generated/pre_gen.v
#                          again from the C code. A file whose text stays the same is not
#                          touched, so that "make" does not compile what depends on it again.
#   ./check.sh --proofs    the comparison, and then all proofs are compiled ("make", with the
#                          number of jobs of the second argument, or one for each processor).
#
# The comparison ignores white space, and the translation does not see comments, the names of
# macros, how the code is laid out, code that the verified functions do not use, and whatever
# a build without VERIFY leaves out. Everything else is a difference: the definitions that
# differ are listed, with the files of the lemmas about them, and the status is 1.
#
# Needs clightgen (CompCert); the proofs need what README.md says under "Building".
set -eu

cd "$(dirname "$0")"

mode=compare
case "${1-}" in
    "") ;;
    --update) mode=update ;;
    --proofs) mode=proofs ;;
    *) sed -n '2,/^set /p' "$0" | sed '$d; s/^# \{0,1\}//'; exit 2 ;;
esac

command -v clightgen > /dev/null || { echo "check.sh: clightgen is not found" >&2; exit 2; }

programs=
for p in fe_ge pre_g pre_gen; do
    if [ -f "$p.c" ]; then programs="$programs $p"; fi
done
if [ -z "$programs" ]; then
    echo "check.sh: there is no program here (fe_ge.c), so there is nothing to compare"
    exit 0
fi

tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT

if [ "$mode" = update ]; then
    mkdir -p generated
    for p in $programs; do
        clightgen -normalize "$p.c" -o "$tmp/$p.v"
        if cmp -s "generated/$p.v" "$tmp/$p.v"; then
            echo "generated/$p.v is unchanged"
        else
            cp "$tmp/$p.v" "generated/$p.v"
            echo "generated/$p.v is written"
        fi
    done
    exit 0
fi

# One line for each definition: its name, a tab, and its text without white space.
definitions() {
    awk '/^[A-Za-z]/ { if (name != "") print name "\t" text
                       name = ($1 == "Definition") ? $2 : $0; text = "" }
         { gsub(/[ \t\r]+/, ""); text = text $0 }
         END { if (name != "") print name "\t" text }' "$1"
}

status=0
for p in $programs; do
    if [ ! -f "generated/$p.v" ]; then
        echo "$p.c: generated/$p.v, its translation for the proofs, is not there"
        status=1
        continue
    fi
    clightgen -normalize "$p.c" -o "$tmp/$p.v"
    definitions "generated/$p.v" > "$tmp/$p.old"
    definitions "$tmp/$p.v" > "$tmp/$p.new"
    if cmp -s "$tmp/$p.old" "$tmp/$p.new"; then
        echo "$p.c: the code is the code of the proofs (generated/$p.v)"
        continue
    fi
    status=1
    echo "$p.c: the code is NOT the code of the proofs (generated/$p.v). The definitions that differ:"
    awk -F '\t' 'NR == FNR { old[$1] = $2; next }
                 { if (!($1 in old)) print "new\t" $1
                   else if (old[$1] != $2) print "changed\t" $1
                   seen[$1] = 1 }
                 END { for (name in old) if (!(name in seen)) print "gone\t" name }' \
        "$tmp/$p.old" "$tmp/$p.new" | sort |
    while IFS="$(printf '\t')" read -r what name; do
        files=
        case "$name" in
            f_*) files=$(grep -l -E "semax_body .* $name( |\$)" verif_*.v 2> /dev/null | tr '\n' ' ') ;;
        esac
        echo "  $what: $name${files:+ ($files)}" | sed 's/ )$/)/'
    done
done

if [ "$status" != 0 ]; then
    echo "\"./check.sh --update\" writes the programs again; see README.md for what to do then."
    exit 1
fi

if [ "$mode" = proofs ]; then
    jobs=${2:-$(getconf _NPROCESSORS_ONLN 2> /dev/null || echo 1)}
    make -j "$jobs"
    echo "all proofs are checked"
fi
