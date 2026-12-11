(** secp521r1_fe_inv and secp521r1_fe_inv_var satisfy their specifications, given those of the
    functions that they call, among them secp256k1_modinv64_521 and secp256k1_modinv64_521_var
    (spec_modinv.v; proved in verif_mi8_modinv.v and verif_mi7_modinv_var.v). *)
Require Import fv521.base fv521.spec_modinv fv521.spec_fe fv521.spec_inv_signed62.
Require Import fv521.fe_lemmas fv521.inv_lemmas fv521.inv_base.

Definition Gprog : funspecs := modinv_specs ++ signed62_specs ++ fe_specs.

Lemma body_fe_inv : semax_body Vprog Gprog f_secp521r1_fe_impl_inv fe_inv_spec.
Proof.
  start_function.
  rename H into Halias.
  destruct Ers_split as (sh1 & sh2 & Hsh1 & Hsh2 & Hjoin).
  (* tmp = x, normalized *)
  forward_call (v_tmp, a, Tsh, (if alias then shr else sha), ma, na, xa, false).
  { destruct alias; auto. }
  forward_call (v_tmp, Tsh, ma, na, xa).
  sep_apply (fe_rep_norm_elim Tsh 1 xa v_tmp). Intros l.
  rename H into Hn, H0 into Hl.
  (* s = tmp *)
  forward_call (v_s, v_tmp, Tsh, Tsh, l).
  Intros v. rename H into Hlen, H0 into Hr, H1 into Hv.
  (* s = 1/s, with one share of the modulus data *)
  unfold modinfo_fe_at.
  sep_apply (modinfo_fe_split gv sh1 sh2 Hjoin). Intros.
  forward_call (v_s, gv _secp521r1_const_modinfo_fe, Tsh, sh2, v, p521).
  { apply (modinv_pre_fe l); assumption. }
  Intros v'. rename H into Hpost.
  destruct (modinv_post_fe l v v' xa Hn Hl Hv Hpost) as (Hlen' & Hr' & Hv' & Hinv).
  sep_apply (modinfo_fe_join gv sh1 sh2 Hsh1 Hsh2 Hjoin).
  (* r = s *)
  sep_apply (fe_out_alias alias shr sha ma na xa a r Halias). Intros.
  forward_call (r, v_s, shr, Tsh, v').
  Intros l'. rename H into Hn', H0 into Hl'.
  sep_apply (fe_rep_intro shr 1 true (finv xa) l' r).
  { apply fe_norm_mag; assumption. }
  { intro; assumption. }
  { rewrite Hl'; assumption. }
  unfold fe_at, signed62_at.
  entailer!.
Qed.

(** The same proof: the function differs in the two functions that it calls, whose
    specifications are the same. *)
Lemma body_fe_inv_var : semax_body Vprog Gprog f_secp521r1_fe_impl_inv_var fe_inv_var_spec.
Proof.
  start_function.
  rename H into Halias.
  destruct Ers_split as (sh1 & sh2 & Hsh1 & Hsh2 & Hjoin).
  (* tmp = x, normalized *)
  forward_call (v_tmp, a, Tsh, (if alias then shr else sha), ma, na, xa, false).
  { destruct alias; auto. }
  forward_call (v_tmp, Tsh, ma, na, xa).
  sep_apply (fe_rep_norm_elim Tsh 1 xa v_tmp). Intros l.
  rename H into Hn, H0 into Hl.
  (* s = tmp *)
  forward_call (v_s, v_tmp, Tsh, Tsh, l).
  Intros v. rename H into Hlen, H0 into Hr, H1 into Hv.
  (* s = 1/s, with one share of the modulus data *)
  unfold modinfo_fe_at.
  sep_apply (modinfo_fe_split gv sh1 sh2 Hjoin). Intros.
  forward_call (v_s, gv _secp521r1_const_modinfo_fe, Tsh, sh2, v, p521, gv).
  { apply (modinv_pre_fe l); assumption. }
  Intros v'. rename H into Hpost.
  destruct (modinv_post_fe l v v' xa Hn Hl Hv Hpost) as (Hlen' & Hr' & Hv' & Hinv).
  sep_apply (modinfo_fe_join gv sh1 sh2 Hsh1 Hsh2 Hjoin).
  (* r = s *)
  sep_apply (fe_out_alias alias shr sha ma na xa a r Halias). Intros.
  forward_call (r, v_s, shr, Tsh, v').
  Intros l'. rename H into Hn', H0 into Hl'.
  sep_apply (fe_rep_intro shr 1 true (finv xa) l' r).
  { apply fe_norm_mag; assumption. }
  { intro; assumption. }
  { rewrite Hl'; assumption. }
  unfold fe_at, signed62_at.
  entailer!.
Qed.
