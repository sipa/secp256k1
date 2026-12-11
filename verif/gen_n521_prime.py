"""Write the primality certificate for the order n of the group of secp521r1:
n521_prime_1.v ... n521_prime_K.v (the elliptic curve steps) and n521_prime.v.

usage: python3 -I gen_n521_prime.py <directory with cypari2> <output directory> [K]

The output directory is "generated": the files import each other from there.

The chain of elliptic curve steps comes from PARI (primecert). Each step "N is prime if q is"
becomes a lemma that Rocq checks by computation with ecpp_check.v; the steps are spread over K
files (default 6) so that they can be checked in parallel. The last prime of the chain and the
primes below it get Pocklington certificates from the factorization of p - 1, in the form of
Coqprime's PocklingtonCertificat. Nothing here is trusted: Rocq checks all of it.
"""
import sys
sys.path.insert(0, sys.argv[1])
import cypari2
pari = cypari2.Pari()
pari.allocatemem(10**9)
outdir = sys.argv[2]
K = int(sys.argv[3]) if len(sys.argv) > 3 else 6

n = 6864797660130609714981900799081393217269435300143305409394463459185543183397655394245057746333217197532963996371363321113864768612440380340372808892707005449

def ec_add(P, Q, a, N):
    if P is None: return Q
    if Q is None: return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % N == 0: return None
        l = (3 * x1 * x1 + a) * pow(2 * y1, -1, N) % N
    else:
        l = (y2 - y1) * pow(x2 - x1, -1, N) % N
    x3 = (l * l - x1 - x2) % N
    return (x3, (l * (x1 - x3) - y1) % N)

def ec_mul(k, P, a, N):
    R = None
    while k:
        if k & 1: R = ec_add(R, P, a, N)
        P = ec_add(P, P, a, N)
        k >>= 1
    return R

# The elliptic curve steps: (N, x, y, A, B, q, S) with q S (x, y) = infinity on
# y^2 = x^3 + A x + B modulo N.
steps = []
N = n
for st in pari.primecert(n):
    Ni, t, s, a, x, y = int(st[0]), int(st[1]), int(st[2]), int(st[3]), int(st[4][0]), int(st[4][1])
    assert Ni == N
    m = N + 1 - t
    assert m % s == 0
    q = m // s
    a %= N
    b = (y * y - x * x * x - a * x) % N
    # what ell_check tests
    assert N % 2 == 1 and N > 2 and 4 * N < (q - 1) ** 2
    assert (4 * a ** 3 + 27 * b * b) % N != 0
    sP = ec_mul(s, (x, y), a, N)
    assert sP is not None and ec_mul(q, sP, a, N) is None
    steps.append((N, x, y, a, b, q, s))
    N = q
last = N

# Pocklington certificates for the last prime and the primes below it.
certs = {}
def pock(p):
    if p in certs: return
    if p == 2:
        certs[p] = "(Proof_certif 2 prime_2')"
        return
    assert pari.isprime(p)
    f = pari.factor(p - 1)
    dec = [(int(f[0][i]), int(f[1][i])) for i in range(len(f[0]))]
    a = 2
    while not (pow(a, p - 1, p) == 1 and all(pow(a, (p - 1) // q, p) != 1 for q, _ in dec)):
        a += 1
    # F1 = p - 1, so R1 = 1, s = 0 and r = 1: the square root argument is not used.
    declist = "::".join("(%d,%d)" % (q, e) for q, e in sorted(dec, reverse=True))
    certs[p] = "(Pock_certif %d %d (%s::nil) 1)" % (p, a, declist)
    for q, _ in dec: pock(q)
pock(last)
order = sorted(certs, reverse=True)
assert order[0] == last

# Spread the steps over K files; the time of a step grows with the cube of the size of N.
files = [[] for _ in range(K)]
load = [0] * K
for i, st in sorted(enumerate(steps), key=lambda e: -e[1][0]):
    k = load.index(min(load))
    files[k].append(i)
    load[k] += st[0].bit_length() ** 3
names = {}
for k in range(K):
    with open("%s/n521_prime_%d.v" % (outdir, k + 1), "w") as f:
        f.write('''(** Elliptic curve steps of the proof that the order of the group of secp521r1 is prime
    (n521_prime.v). gen_n521_prime.py wrote this file. *)
From Stdlib Require Import ZArith Znumtheory List.
Require Import fv521.ecpp_check.
Local Open Scope Z_scope.
''')
        for i in sorted(files[k]):
            N, x, y, a, b, q, s = steps[i]
            names[i] = "n521_prime_%d.ecpp_step_%d" % (k + 1, i)
            f.write('''
Lemma ecpp_step_%d :
  prime %d ->
  prime %d.
Proof.
  intro Hq. apply (ell_check_prime1 _
    %d
    %d
    %d
    %d
    %d %d Hq).
  vm_cast_no_check (eq_refl true).
Qed.
''' % (i, q, N, x, y, a, b, q, s))

with open("%s/n521_prime.v" % outdir, "w") as f:
    f.write('''(** The order n of the group of secp521r1 is prime.

    gen_n521_prime.py wrote this file. The proof is a chain of %d elliptic curve steps
    (Goldwasser-Kilian, Atkin-Morain; the curves and points come from PARI's primecert), each
    "N is prime if q is" for a smaller q, down to a prime of %d bits, which has a Pocklington
    certificate. Rocq checks every step by computation with the integers of its standard
    library (ecpp_check.v, and PocklingtonCertificat of the Coqprime library), so nothing about
    the programs that found the certificate is assumed. The steps are in the files
    n521_prime_1.v to n521_prime_%d.v. *)
From Stdlib Require Import ZArith Znumtheory List.
From Coqprime Require Import PocklingtonCertificat.
Require Import fv521.Sc.
''' % (len(steps), last.bit_length(), K))
    f.write("Require Import %s.\n" % " ".join("fv521.generated.n521_prime_%d" % (k + 1) for k in range(K)))
    f.write('''Local Open Scope positive_scope.

Lemma prime_2' : prime 2.
Proof. apply prime_alt, Z.prime_2. Qed.

Lemma ecpp_last : prime %d.
Proof.
  apply (Pocklington_refl
    %s
    (''' % (last, certs[last]))
    for p in order[1:]:
        f.write("%s ::\n     " % certs[p])
    f.write('''nil)).
  vm_cast_no_check (eq_refl true).
Qed.

Theorem n521_prime : prime n521.
Proof.
''')
    for i in range(len(steps)):
        f.write("  apply %s.\n" % names[i])
    f.write("  exact ecpp_last.\nQed.\n")
print(len(steps), "elliptic steps in", K, "files; last prime", last, "(%d bits);" % last.bit_length(), len(order), "Pocklington certificates")
print("relative load of the files:", [round(l / max(load), 2) for l in load])
