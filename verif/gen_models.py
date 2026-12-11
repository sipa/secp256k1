#!/usr/bin/env python3
"""Writes generated/mul_model.v: Rocq functions that mirror, statement by statement, the
multiplication and the squaring of src/secp521r1/field_9x58_int128_impl.h.

Nothing depends on this translation being right: the Verifiable C proofs show that the C functions
compute these models, and they fail if a model differs from the C code.
"""
import re
import sys

def body(src, start, end):
    i = src.index(start)
    return src[i + len(start):src.index(end, i)]

def operand(x, arrays):
    m = re.fullmatch(r'(\w+)\[(\d)\]', x)
    if m:
        return arrays[m.group(1)] + m.group(2)
    assert re.fullmatch(r'\w+', x), x
    return x

def translate(text, arrays):
    """The statements of text as lines "let x := e in"."""
    out = []
    for line in text.split('\n'):
        s = line.strip()
        if not s or s.startswith('/*') or s.startswith('*') or s.startswith('SECP521R1_VERIFY_BITS'):
            continue
        if s.startswith('VERIFY_CHECK') or s.startswith('#') or s.startswith('secp521r1_fe_inner_verify'):
            continue
        m = re.fullmatch(r'(d\d) = (\w+(?:\[\d\])?) \* 2;', s)
        if m:
            out.append('let %s := u64_mul %s 2 in' % (m.group(1), operand(m.group(2), arrays)))
            continue
        m = re.fullmatch(r'secp256k1_u128_mul\(&c, (\S+), (\S+)\);', s)
        if m:
            out.append('let c := u128_mul %s %s in' % (operand(m.group(1), arrays), operand(m.group(2), arrays)))
            continue
        m = re.fullmatch(r'secp256k1_u128_accum_mul\(&c, (\S+), (\S+)\);', s)
        if m:
            out.append('let c := u128_accum_mul c %s %s in' % (operand(m.group(1), arrays), operand(m.group(2), arrays)))
            continue
        m = re.fullmatch(r'(r\d) = secp256k1_u128_to_u64\(&c\) & (M5[78]);', s)
        if m:
            out.append('let %s := Z.land (u128_to_u64 c) %s in' % (m.group(1), m.group(2)))
            continue
        m = re.fullmatch(r'secp256k1_u128_rshift\(&c, (\d+)\);', s)
        if m:
            out.append('let c := u128_rshift c %s in' % m.group(1))
            continue
        m = re.fullmatch(r'secp256k1_u128_accum_u64\(&c, (r\d)\);', s)
        if m:
            out.append('let c := u128_accum_u64 c %s in' % m.group(1))
            continue
        m = re.fullmatch(r'(r\d) \+= secp256k1_u128_to_u64\(&c\);', s)
        if m:
            out.append('let %s := u64_add %s (u128_to_u64 c) in' % (m.group(1), m.group(1)))
            continue
        raise SystemExit('cannot translate: ' + s)
    return out

def definition(name, params, lines):
    r = 'Definition %s (%s : Z) : list Z :=\n' % (name, ' '.join(params))
    r += ''.join('  %s\n' % l for l in lines)
    r += '  [r0; r1; r2; r3; r4; r5; r6; r7; r8].\n'
    return r

def main():
    src = open(sys.argv[1]).read()
    A = ['a%d' % i for i in range(9)]
    B = ['b%d' % i for i in range(9)]
    mul = body(src, 'static void secp521r1_fe_mul_inner(', '    r[0] = r0;')
    mul = mul[mul.index('    d1 = '):]
    sqr = body(src, 'static void secp521r1_fe_sqr_inner(', '    r[0] = r0;')
    sqr = sqr[sqr.index('    d1 = '):]
    loop = body(src, 'static void secp521r1_fe_sqrn_inner(', '        t0 = r0;')
    loop = loop[loop.index('        d1 = '):]
    loop = re.sub(r'\bt(\d)\b', r'a\1', loop)
    out = '''(** Models of the multiplication and of the squaring of field_9x58_int128_impl.h, statement by
    statement, in terms of the operations of Word.v.

    Written by gen_models.py from the C source. Do not edit. *)
From Stdlib Require Import ZArith List.
Require Import fv521.Word.
Import ListNotations.
Local Open Scope Z_scope.

Definition M58 : Z := 288230376151711743.
Definition M57 : Z := 144115188075855871.

(** secp521r1_fe_mul_inner *)
''' + definition('mul_model', A + B, translate(mul, {'a': 'a', 'b': 'b'})) + '''
(** secp521r1_fe_sqr_inner *)
''' + definition('sqr_model', A, translate(sqr, {'a': 'a'})) + '''
(** One iteration of the loop of secp521r1_fe_sqrn_inner, with the limbs t0, ..., t8 named
    a0, ..., a8. *)
''' + definition('sqrn_loop_model', A, translate(loop, {})) + '''
(** The loop of secp521r1_fe_sqrn_inner has the statements of secp521r1_fe_sqr_inner. *)
Lemma sqrn_loop_model_eq : sqrn_loop_model = sqr_model.
Proof. reflexivity. Qed.
'''
    open(sys.argv[2], 'w').write(out)

main()
