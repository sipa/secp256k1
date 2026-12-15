(** The Schnorr signature scheme of the BIP draft "Schnorr Signatures for secp521r1", as
    functions of Rocq. The draft is "the document" here and in the other files.

    This file follows the section "Specification" of that document line by line; the comments
    quote it. Signing is the default signing algorithm of the document, which is what the C
    code implements; the alternative signing algorithms (such as the one with cSHAKE128 in
    the place of the function xSHA256), the algorithm SecKeyGen, which needs random numbers,
    and the algorithm BatchVerify are not translated. Byte arrays are lists of integers in
    [0, 256). Points are the points of curve.v: [Inf], or [Aff x y] with integers that stand
    for their residue classes modulo p.

    One function of the document is a parameter here: SHA256. Schnorr_props.v proves what the
    document claims about the scheme for every choice of it, and spec_schnorr.v has the scheme
    with the function of Sha256.v, which is what the C code is proved to compute.

    The functions here have a value for every argument, also for the ones that the document
    excludes: byte arrays of other lengths than 66 and 131, integers that are out of range,
    the point at infinity. They do not test these conditions. For instance,
    [point_from_bytes], [scalar_from_bytes_checked], [sig_from_bytes] and [Verify] read the
    bytes that the document names and ignore any that follow them, [scalar_to_bytes] reduces a
    number that is too large, and [xSHA256] takes the length of an input of 2^32 bytes or more
    modulo 2^32. The theorems of Schnorr_props.v and the specifications of spec_schnorr.v have
    the lengths and the ranges of the document as hypotheses where they matter. *)
From Stdlib Require Import ZArith List Bool String Ascii Lia.
Require Import VST.zlist.sublist.
Require Import fv521.Fe fv521.fe_field fv521.Sc fv521.curve fv521.Ecm fv521.conv_b66_lemmas.
Import ListNotations.
Local Open Scope Z_scope.

(** * Notation *)

(** "The constant p refers to the field size", [p521] of Fe.v; "the constant n refers to the
    curve order", [n521] of Sc.v; "the constant b refers to the curve coefficient", [b521] of
    curve.v; "the constant G refers to the base point", [G521] of Ecm.v. "Addition of points"
    is [pt_add], and "multiplication of an integer and a point" is [pt_mul]. *)

(** "is_infinite(P) returns whether or not P is the point at infinity." *)
Definition is_infinite (P : point) : bool :=
  match P with Inf => true | Aff _ _ => false end.

(** "x(P) and y(P) are integers in the range 0..p-1 and refer to the X and Y coordinates of a
    point P (assuming it is not infinity)." For infinity they are 0 here; nothing uses that. *)
Definition x_of (P : point) : Z :=
  match P with Inf => 0 | Aff x _ => x mod p521 end.
Definition y_of (P : point) : Z :=
  match P with Inf => 0 | Aff _ y => y mod p521 end.

(** Whether two points are the same point: both are infinity, or neither is and their
    coordinates are the same. The document compares points in one place, the last step of
    Verify. *)
Definition pt_eqb (P Q : point) : bool :=
  if is_infinite P then is_infinite Q
  else negb (is_infinite Q) && (x_of P =? x_of Q) && (y_of P =? y_of Q).

(** "||" is [++]. "x & y, where x and y are non-negative integers, refers to their bitwise
    and": [Z.land x y]. "x >> i, where x and i are non-negative integers, refers to the right
    shift of x by i bits, i.e., floor(x / 2^i)": [Z.shiftr x i]. "The function x[i:j], where x
    is a byte array and i, j >= 0, returns a (j - i)-byte array with a copy of the i-th byte
    (inclusive) to the j-th byte (exclusive) of x": [sublist i j x]. "The function len(x),
    where x is a byte array, returns the length of x in bytes": [Zlength x]. *)

(** "The function bytes(l, x), where l and x are integers with 0 <= x < 2^(8l), returns the
    l-byte encoding of x, most significant byte first." *)
Definition bytes (l : Z) (x : Z) : list Z := be_bytes (Z.to_nat l) x.

(** "The function int(x), where x is a byte array, returns the unsigned integer whose most
    significant byte first encoding is x." *)
Definition int (x : list Z) : Z := be_val x.

(** The UTF-8 encoding of a name. All names of the document are ASCII. *)
Definition utf8 (name : string) : list Z :=
  map (fun c => Z.of_nat (nat_of_ascii c)) (list_ascii_of_string name).

(** The byte-wise xor of two byte arrays of the same length. *)
Definition xor_bytes (a b : list Z) : list Z := map (fun ab => Z.lxor (fst ab) (snd ab)) (combine a b).

(** * Encodings *)

(** "The function point_to_bytes(P), where P is a point for which not is_infinite(P), returns
    the 66-byte array bytes(1, 8 + 2 (y(P) & 1) + (x(P) >> 520)) || bytes(66, x(P))[1:66]." *)
Definition point_to_bytes (P : point) : list Z :=
  bytes 1 (8 + 2 * Z.land (y_of P) 1 + Z.shiftr (x_of P) 520) ++ sublist 1 66 (bytes 66 (x_of P)).

(** "The function scalar_to_bytes(s), where s is an integer in the range 0..n-1, returns the
    66-byte array bytes(1, 16 + 4 (s >> 520)) || bytes(66, s)[1:66]." *)
Definition scalar_to_bytes (s : Z) : list Z :=
  bytes 1 (16 + 4 * Z.shiftr s 520) ++ sublist 1 66 (bytes 66 s).

(** "The function sig_to_bytes(R, s), where R is a point for which not is_infinite(R) and s
    is an integer in the range 0..n-1, returns the 131-byte array
    bytes(1, int(point_to_bytes(R)[0:1]) + int(scalar_to_bytes(s)[0:1])) ||
    point_to_bytes(R)[1:66] || scalar_to_bytes(s)[1:66]." *)
Definition sig_to_bytes (R : point) (s : Z) : list Z :=
  bytes 1 (int (sublist 0 1 (point_to_bytes R)) + int (sublist 0 1 (scalar_to_bytes s)))
  ++ sublist 1 66 (point_to_bytes R) ++ sublist 1 66 (scalar_to_bytes s).

(** "The function point_from_bytes(x), where x is a 66-byte array, returns the point P for
    which point_to_bytes(P) = x, or fails if no such point exists. It is equivalent to the
    following pseudocode:" ([None] is failure.) *)
Definition point_from_bytes (x : list Z) : option point :=
  (* "Let h = int(x[0:1]); fail if h < 8 or h > 11." *)
  let h := int (sublist 0 1 x) in
  if (h <? 8) || (11 <? h) then None else
  (* "Let u = int(bytes(1, h & 1) || x[1:66]); fail if u >= p." *)
  let u := int (bytes 1 (Z.land h 1) ++ sublist 1 66 x) in
  if p521 <=? u then None else
  (* "Let c = u^3 - 3u + b mod p." *)
  let c := (u ^ 3 - 3 * u + b521) mod p521 in
  (* "Let y = c^((p+1)/4) mod p." *)
  let y := c ^ ((p521 + 1) / 4) mod p521 in
  (* "Fail if c <> y^2 mod p." *)
  if negb (c =? y ^ 2 mod p521) then None else
  (* "Return the unique point P such that x(P) = u and y(P) = y if y & 1 = (h >> 1) & 1, or
     y(P) = p - y otherwise." *)
  Some (Aff u (if Z.land y 1 =? Z.land (Z.shiftr h 1) 1 then y else p521 - y)).

(** "The function scalar_from_bytes_checked(x), where x is a 66-byte array, returns the
    integer s for which scalar_to_bytes(s) = x, or fails if no such integer exists. It is
    equivalent to the following pseudocode:" *)
Definition scalar_from_bytes_checked (x : list Z) : option Z :=
  (* "Let h = int(x[0:1]); fail if h <> 16 and h <> 20." *)
  let h := int (sublist 0 1 x) in
  if negb (h =? 16) && negb (h =? 20) then None else
  (* "Let s = int(bytes(1, (h >> 2) & 1) || x[1:66]); fail if s >= n." *)
  let s := int (bytes 1 (Z.land (Z.shiftr h 2) 1) ++ sublist 1 66 x) in
  if n521 <=? s then None else
  (* "Return s." *)
  Some s.

(** "The function scalar_from_bytes_nonzero_checked(x), where x is a 66-byte array, returns
    the integer s in the range 1..n-1 for which scalar_to_bytes(s) = x, or fails if no such
    integer exists. It is equivalent to the following pseudocode:" *)
Definition scalar_from_bytes_nonzero_checked (x : list Z) : option Z :=
  (* "Let s = scalar_from_bytes_checked(x); fail if that fails or if s = 0." *)
  match scalar_from_bytes_checked x with
  | None => None
  | Some s =>
      if s =? 0 then None else
      (* "Return s." *)
      Some s
  end.

(** "The function sig_from_bytes(x), where x is a 131-byte array, returns the pair (R, s) for
    which sig_to_bytes(R, s) = x, or fails if no such pair exists. It is equivalent to the
    following pseudocode:" *)
Definition sig_from_bytes (x : list Z) : option (point * Z) :=
  (* "Let h = int(x[0:1]); fail if h < 24 or h > 31." *)
  let h := int (sublist 0 1 x) in
  if (h <? 24) || (31 <? h) then None else
  (* "Let R = point_from_bytes(bytes(1, h & 11) || x[1:66]); fail if that fails." *)
  match point_from_bytes (bytes 1 (Z.land h 11) ++ sublist 1 66 x) with
  | None => None
  | Some R =>
      (* "Let s = scalar_from_bytes_checked(bytes(1, h & 20) || x[66:131]); fail if that
         fails." *)
      match scalar_from_bytes_checked (bytes 1 (Z.land h 20) ++ sublist 66 131 x) with
      | None => None
      | Some s =>
          (* "Return (R, s)." *)
          Some (R, s)
      end
  end.

Section Scheme.

(** SHA256, from byte arrays to 32-byte arrays. *)
Variable SHA256 : list Z -> list Z.

(** "The function hash_name(x), where x is a byte array, returns the 32-byte hash
    SHA256(SHA256(tag) || SHA256(tag) || x), where tag is the UTF-8 encoding of name." *)
Definition hash (name : string) (x : list Z) : list Z :=
  SHA256 (SHA256 (utf8 name) ++ SHA256 (utf8 name) ++ x).

(** "The function xSHA256_name(x, l), where x is a byte array with len(x) < 2^32 and l is an
    integer in the range 1..2^37, is defined as:" (The document has this function and
    hash_name in its section "Notation".) *)
Definition xSHA256 (name : string) (x : list Z) (l : Z) : list Z :=
  (* "Let z = bytes(4, len(x)) || x." *)
  let z := bytes 4 (Zlength x) ++ x in
  (* "For i = 0, 1, 2, ..., let v_i = hash_name(z || bytes(4, i)). (Because l <= 2^37, at most
     2^32 blocks are needed, so i fits in 4 bytes.)" *)
  let v (i : nat) := hash name (z ++ bytes 4 (Z.of_nat i)) in
  (* "Return the first l bytes of v_0 || v_1 || v_2 || ...": the blocks v_0 to
     v_(ceil(l / 32) - 1) have l bytes or more (if SHA256 returns 32 bytes). *)
  sublist 0 l (List.concat (map v (seq 0 (Z.to_nat ((l + 31) / 32))))).

(** * Public Key Generation *)

(** "The algorithm PubKey(sk) is defined as:" ([None] is failure.) *)
Definition PubKey (sk : list Z) : option (list Z) :=
  (* "Let d = scalar_from_bytes_nonzero_checked(sk); fail if that fails." *)
  match scalar_from_bytes_nonzero_checked sk with
  | None => None
  | Some d =>
      (* "Return point_to_bytes(d G)." *)
      Some (point_to_bytes (pt_mul d G521))
  end.

(** * Verification *)

(** The challenge
    "e = int(hash_secp521r1-schnorr/challenge(point_to_bytes(R) || point_to_bytes(P) || m))",
    as a function of the three byte arrays. *)
Definition challenge (r66 pk66 m : list Z) : Z :=
  int (hash "secp521r1-schnorr/challenge" (r66 ++ pk66 ++ m)).

(** "The algorithm Verify(pk, m, sig) is defined as:" for a public key [pk] of 66 bytes, a
    message [m] and a signature [sig] of 131 bytes. [false] is failure. *)
Definition Verify (pk m sig : list Z) : bool :=
  (* "Let P = point_from_bytes(pk); fail if that fails." *)
  match point_from_bytes pk with
  | None => false
  | Some P =>
      (* "Let (R, s) = sig_from_bytes(sig); fail if that fails." *)
      match sig_from_bytes sig with
      | None => false
      | Some (R, s) =>
          (* "Let e = int(hash_secp521r1-schnorr/challenge(point_to_bytes(R) ||
             point_to_bytes(P) || m))." *)
          let e := challenge (point_to_bytes R) (point_to_bytes P) m in
          (* "Fail if s G <> R + e P." *)
          if negb (pt_eqb (pt_mul s G521) (pt_add R (pt_mul e P))) then false else
          (* "Return success iff no failure occurred before reaching this point." *)
          true
      end
  end.

(** * Default Signing *)

(** The steps of Sign from "Fail if k = 0 or k >= n" on, for the secret key [d] and a nonce
    [k] that is given. Schnorr_props.v shows that they succeed for every nonce in 1..n-1,
    whatever it was derived from. *)
Definition sign_with_nonce (d : Z) (m : list Z) (k : Z) : option (list Z) :=
  let P := pt_mul d G521 in
  (* "Fail if k = 0 or k >= n." *)
  if (k =? 0) || (n521 <=? k) then None else
  (* "Let R = k G." *)
  let R := pt_mul k G521 in
  (* "Let e = int(hash_secp521r1-schnorr/challenge(point_to_bytes(R) || point_to_bytes(P) ||
     m))." *)
  let e := challenge (point_to_bytes R) (point_to_bytes P) m in
  (* "Let s = (k + ed) mod n." *)
  let s := (k + e * d) mod n521 in
  (* "Let sig = sig_to_bytes(R, s)." *)
  let sig := sig_to_bytes R s in
  (* "Fail if Verify(point_to_bytes(P), m, sig) (see Verification) fails." *)
  if negb (Verify (point_to_bytes P) m sig) then None else
  (* "Return the signature sig." *)
  Some sig.

(** The nonce of the default signing algorithm: the steps of Sign from "Let mask =" to
    "Let k =", for the secret key [d], the message [m] and the auxiliary random data [a] of
    32 bytes. *)
Definition default_nonce (d : Z) (m a : list Z) : Z :=
  let P := pt_mul d G521 in
  (* "Let mask = xSHA256_secp521r1-schnorr/aux(a || point_to_bytes(P), 66)." *)
  let mask := xSHA256 "secp521r1-schnorr/aux" (a ++ point_to_bytes P) 66 in
  (* "Let t be the byte-wise xor of bytes(66, d) and mask." *)
  let t := xor_bytes (bytes 66 d) mask in
  (* "Let k = int(xSHA256_secp521r1-schnorr/nonce(t || point_to_bytes(P) || m, 66)) mod 2^521." *)
  int (xSHA256 "secp521r1-schnorr/nonce" (t ++ point_to_bytes P ++ m) 66) mod 2 ^ 521.

(** "The algorithm Sign(sk, m, a) is defined as:" for a secret key [sk] of 66 bytes, a
    message [m] "with len(m) < 2^32 - 132" and auxiliary random data [a] of 32 bytes. [None]
    is failure. *)
Definition Sign (sk m a : list Z) : option (list Z) :=
  (* "Let d = scalar_from_bytes_nonzero_checked(sk); fail if that fails." *)
  match scalar_from_bytes_nonzero_checked sk with
  | None => None
  | Some d =>
      (* "Let P = d G" and the steps up to "Let k =". *)
      let k := default_nonce d m a in
      (* The steps from "Fail if k = 0 or k >= n" on. *)
      sign_with_nonce d m k
  end.

End Scheme.
