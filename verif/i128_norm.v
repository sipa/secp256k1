(** The values that the functions of int128_struct_impl.h compute, as the symbolic execution
    leaves them, in terms of the operations of Word.v and of [lo32], [lo64], [hi64]. *)
Require Import fv521.base fv521.i128_lemmas.

(** [(uint32_t)x] for a uint64_t [x]. *)
Lemma cast32_u64 : forall x, Int.unsigned (Int.repr (Int64.unsigned (Int64.repr x))) = lo32 x.
Proof.
  intro. rewrite Int64.unsigned_repr_eq, Int.unsigned_repr_eq. unfold lo32.
  change Int64.modulus with (2^64). change Int.modulus with (2^32).
  apply Z.mod_mod_divide. exists (2^32). reflexivity.
Qed.

(** Shifts by a 64-bit amount. *)
Lemma shru64_u64' : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shru (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftr x n).
Proof.
  unfold is_u64; intros. unfold Int64.shru. rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.
Lemma shl64_u64' : forall x n, is_u64 x -> 0 <= n < 64 ->
  Int64.shl (Int64.repr x) (Int64.repr n) = Int64.repr (Z.shiftl x n).
Proof.
  unfold is_u64; intros. unfold Int64.shl. rewrite !Int64.unsigned_repr by rep_lia. reflexivity.
Qed.

(** [x < y] for uint64_t, and its result as an int. *)
Lemma ltu64_u64 : forall x y, is_u64 x -> is_u64 y ->
  Int64.ltu (Int64.repr x) (Int64.repr y) = (x <? y).
Proof.
  unfold is_u64; intros. unfold Int64.ltu. rewrite !Int64.unsigned_repr by rep_lia.
  destruct (zlt x y); symmetry; [apply Z.ltb_lt | apply Z.ltb_ge]; lia.
Qed.
Lemma signed_b2z : forall b, Int.signed (Int.repr (Z.b2z b)) = Z.b2z b.
Proof. destruct b; reflexivity. Qed.

Lemma is_u64_lo32 : forall x, is_u64 (lo32 x).
Proof. exact lo32_range. Qed.
Lemma is_u64_lo64 : forall c, is_u64 (lo64 c).
Proof. exact lo64_range. Qed.
Lemma is_u64_hi64 : forall c, 0 <= c < 2^128 -> is_u64 (hi64 c).
Proof. exact hi64_range. Qed.
Lemma is_u64_b2z : forall b, is_u64 (Z.b2z b).
Proof. unfold is_u64. destruct b; simpl; lia. Qed.
#[export] Hint Resolve is_u64_lo32 is_u64_lo64 is_u64_hi64 is_u64_b2z : u64.

(** The members of a secp256k1_uint128. *)
Lemma u128_at_eq : forall sh c p,
  u128_at sh c p = !! (0 <= c < 2^128) && data_at sh t_u128 (u64 (lo64 c), u64 (hi64 c)) p.
Proof. reflexivity. Qed.

Lemma u128_at_intro_mod : forall sh c lo hi p,
  0 <= c < 2^128 -> lo mod 2^64 = c mod 2^64 -> hi = c / 2^64 ->
  data_at sh t_u128 (u64 lo, u64 hi) p |-- u128_at sh c p.
Proof.
  intros sh c lo hi p Hc Hlo Hhi. unfold u128_at.
  rewrite <- (repr64_mod lo), Hlo, Hhi. entailer!.
Qed.

Lemma u128_at_intro : forall sh c lo hi p,
  0 <= c < 2^128 -> lo = c mod 2^64 -> hi = c / 2^64 ->
  data_at sh t_u128 (u64 lo, u64 hi) p |-- u128_at sh c p.
Proof.
  intros sh c lo hi p Hc Hlo Hhi. apply u128_at_intro_mod; [assumption | | assumption].
  subst lo. apply Z.mod_mod. lia.
Qed.

(** The same with the two members apart, the member [hi] as a uint64_t of its own: that is how
    secp256k1_u128_mul passes it to secp256k1_umul128. *)
Lemma u128_uninit_fields : forall sh p,
  data_at_ sh t_u128 p =
  (field_at sh t_u128 [StructField _lo] Vundef p *
   data_at sh tulong Vundef (field_address t_u128 [StructField _hi] p))%logic.
Proof.
  intros. change (data_at_ sh t_u128 p) with (data_at sh t_u128 (Vundef, Vundef) p).
  unfold_data_at (data_at sh t_u128 _ p).
  rewrite (field_at_data_at sh t_u128 [StructField _hi]). reflexivity.
Qed.

Lemma u128_at_fields_intro : forall sh c lo hi p,
  0 <= c < 2^128 -> lo = c mod 2^64 -> hi = c / 2^64 ->
  (data_at sh tulong (u64 hi) (field_address t_u128 [StructField _hi] p) *
   field_at sh t_u128 [StructField _lo] (u64 lo) p)%logic |-- u128_at sh c p.
Proof.
  intros sh c lo hi p Hc Hlo Hhi.
  eapply derives_trans; [|apply (u128_at_intro sh c lo hi p Hc Hlo Hhi)].
  unfold_data_at (data_at sh t_u128 _ p).
  rewrite (field_at_data_at sh t_u128 [StructField _hi]). simpl nested_field_type. cancel.
Qed.

#[global] Opaque lo32 lo64 hi64.

Ltac norm128 :=
  repeat first [ rewrite cast32_u64 | rewrite sub_repr | rewrite signed_b2z ];
  norm64;
  repeat first
    [ rewrite shru64_u64' by first [solve_u64 | lia]
    | rewrite shl64_u64' by first [solve_u64 | lia]
    | rewrite ltu64_u64 by solve_u64
    | rewrite signed_b2z
    | progress norm64 ].

Ltac fwd128 := forward; norm128.
