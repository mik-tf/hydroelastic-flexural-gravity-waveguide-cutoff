namespace HydroelasticWaveguide

def dOddEval (v dv S : Rat) : Rat :=
  S * (v - 2 * (1 - S) * dv)

def clearedResidual (a p z S : Rat) : Rat :=
  let h := 1 - a * S
  let D := h ^ 3
  let A := D - 3 / 8
  let B := z * (2 * D + 1 / 2)
  let dD := -3 * a * h ^ 2
  let d2D := 6 * a ^ 2 * h
  let Dp_e := -2 * S * dD
  let dDp_e := -2 * (dD + S * d2D)
  let Dpp := dOddEval Dp_e dDp_e S
  let C := (D - 1) * z ^ 2 + (p - 1) * z * Dpp
  let d := (28 - 18 * p) / 25
  let g0 := 1 + d * a * S
  let gp := S * (1 + d * a * (3 * S - 2))
  let dgp := 1 + d * a * (6 * S - 2)
  let g2 := -2 * S * dgp
  let dg2 := -2 * (dgp + 6 * d * a * S)
  let d2g2 := -24 * d * a
  let u := A * g2
  let du := dD * g2 + A * dg2
  let d2u := d2D * g2 + 2 * dD * dg2 + A * d2g2
  let d_Ag2_p := (u + S * du) - 2 * (du + S * d2u) + 2 * (2 * S * du + S ^ 2 * d2u)
  let Ag2_pp_y := -2 * S * d_Ag2_p
  let dB := 2 * z * dD
  let Bgp_p_y := -2 * S * (dB * gp + B * dgp)
  Ag2_pp_y - Bgp_p_y + C * g0

def P0 (a p z : Rat) : Rat :=
  -(24 / 5) * a * p * z - (36 / 5) * a * p - 3 * a * z ^ 2 + (4 / 5) * a * z + (56 / 5) * a + 5 * z - 5

def P1 (a p z : Rat) : Rat :=
  (216 / 25) * a ^ 2 * p ^ 2 * z + (54 / 25) * a ^ 2 * p * z ^ 2 - (216 / 25) * a ^ 2 * p * z
  + (3456 / 25) * a ^ 2 * p - (9 / 25) * a ^ 2 * z ^ 2 + (96 / 5) * a ^ 2 * z
  - (5376 / 25) * a ^ 2 - (18 / 5) * a * p * z + 108 * a * p - (42 / 5) * a * z - 72 * a + 15

def P2 (a p z : Rat) : Rat :=
  -(864 / 25) * a ^ 3 * p ^ 2 * z - (54 / 25) * a ^ 3 * p * z ^ 2 + (2604 / 25) * a ^ 3 * p * z
  - (7776 / 25) * a ^ 3 * p + (59 / 25) * a ^ 3 * z ^ 2 - (492 / 5) * a ^ 3 * z
  + (12096 / 25) * a ^ 3 - (324 / 25) * a ^ 2 * p ^ 2 * z + (1272 / 25) * a ^ 2 * p * z
  - (29808 / 25) * a ^ 2 * p - (1128 / 25) * a ^ 2 * z + (40968 / 25) * a ^ 2 - 162 * a * p + 72 * a

def P3 (a p z : Rat) : Rat :=
  (648 / 25) * a ^ 4 * p ^ 2 * z + (18 / 25) * a ^ 4 * p * z ^ 2 - (2232 / 25) * a ^ 4 * p * z
  + (4608 / 25) * a ^ 4 * p - (28 / 25) * a ^ 4 * z ^ 2 + (1904 / 25) * a ^ 4 * z
  - (7168 / 25) * a ^ 4 + (216 / 5) * a ^ 3 * p ^ 2 * z - (4302 / 25) * a ^ 3 * p * z
  + (53568 / 25) * a ^ 3 * p + (4262 / 25) * a ^ 3 * z - (80128 / 25) * a ^ 3
  + (36288 / 25) * a ^ 2 * p - (48048 / 25) * a ^ 2

def P4 (a p z : Rat) : Rat :=
  -(756 / 25) * a ^ 4 * p ^ 2 * z + (3012 / 25) * a ^ 4 * p * z - (5616 / 5) * a ^ 4 * p
  - (2856 / 25) * a ^ 4 * z + (8736 / 5) * a ^ 4 - (11664 / 5) * a ^ 3 * p + (17244 / 5) * a ^ 3

def P5 (a p : Rat) : Rat :=
  (28512 / 25) * a ^ 4 * p - (44352 / 25) * a ^ 4

def P_poly (a p z S : Rat) : Rat :=
  P0 a p z + S * (P1 a p z + S * (P2 a p z + S * (P3 a p z + S * (P4 a p z + S * P5 a p))))

def F_poly (p S : Rat) : Rat :=
  (-12 * p + 9) + S * ((216 / 25) * p ^ 2 + (2658 / 25) * p - 824 / 25
  + S * (-(108 / 5) * p ^ 2 - (416 / 5) * p + 151 / 45))

def R0 (a p h_s : Rat) : Rat :=
  -3 * a * h_s ^ 2 + (24 / 5) * h_s * p + (26 / 5) * h_s

def R1 (a p h_s : Rat) : Rat :=
  (54 / 25) * a ^ 2 * h_s ^ 2 * p - (9 / 25) * a ^ 2 * h_s ^ 2
  + (216 / 125) * a * h_s * p ^ 2 - (1332 / 125) * a * h_s * p + (2466 / 125) * a * h_s
  + (18 / 5) * h_s * p - (48 / 5) * h_s - (5184 / 625) * p ^ 3
  + (7272 / 625) * p ^ 2 + (71358 / 625) * p - 143321 / 625

def R2 (a p h_s : Rat) : Rat :=
  -(54 / 25) * a ^ 3 * h_s ^ 2 * p + (59 / 25) * a ^ 3 * h_s ^ 2
  - (3456 / 125) * a ^ 2 * h_s * p ^ 2 + (12472 / 125) * a ^ 2 * h_s * p - (38198 / 375) * a ^ 2 * h_s
  - (324 / 25) * a * h_s * p ^ 2 + (1092 / 25) * a * h_s * p - (2794 / 75) * a * h_s
  + (31104 / 625) * a * p ^ 3 - (87712 / 625) * a * p ^ 2 - (423014 / 1875) * a * p + (3134639 / 5625) * a
  + (2592 / 125) * p ^ 3 - (14748 / 125) * p ^ 2 - (74336 / 75) * p + 1689794 / 1125

def R3 (a p h_s : Rat) : Rat :=
  (18 / 25) * a ^ 4 * h_s ^ 2 * p - (28 / 25) * a ^ 4 * h_s ^ 2
  + (2952 / 125) * a ^ 3 * h_s * p ^ 2 - (10844 / 125) * a ^ 3 * h_s * p + (29176 / 375) * a ^ 3 * h_s
  + (216 / 5) * a ^ 2 * h_s * p ^ 2 - (4242 / 25) * a ^ 2 * h_s * p + (12506 / 75) * a ^ 2 * h_s
  - (24768 / 625) * a ^ 2 * p ^ 3 + (76664 / 625) * a ^ 2 * p ^ 2 + (235678 / 1875) * a ^ 2 * p - (1930348 / 5625) * a ^ 2
  - (1728 / 25) * a * p ^ 3 + (35376 / 125) * a * p ^ 2 + (694334 / 375) * a * p - (3600526 / 1125) * a
  + 72 * p ^ 2 + (29168 / 25) * p - 369202 / 225

def R4 (a p h_s : Rat) : Rat :=
  -(756 / 25) * a ^ 3 * h_s * p ^ 2 + (3012 / 25) * a ^ 3 * h_s * p - (2856 / 25) * a ^ 3 * h_s
  + (6048 / 125) * a ^ 2 * p ^ 3 - (21324 / 125) * a ^ 2 * p ^ 2 - (128596 / 125) * a ^ 2 * p + (228872 / 125) * a ^ 2
  - (252 / 5) * a * p ^ 2 - 2132 * a * p + (16292 / 5) * a

def R5 (a p : Rat) : Rat :=
  (28512 / 25) * a ^ 2 * p - (44352 / 25) * a ^ 2

def R_poly (a p S h_s : Rat) : Rat :=
  R0 a p h_s + S * (R1 a p h_s + S * (R2 a p h_s + S * (R3 a p h_s + S * (R4 a p h_s + S * R5 a p))))

def P_spec (S : Rat) : Rat :=
  P_poly (1 / 100) 0 (829 / 5) S

def upperIntegrand_166 (y : Rat) : Rat :=
  let S := 1 - y ^ 2
  let a : Rat := 1 / 100
  let z : Rat := 166
  let da : Rat := 7 / 625
  let h := 1 - a * S
  let D := h ^ 3
  let A := D - 3 / 8
  let B := z * (2 * D + 1 / 2)
  let Dpp := 6 * a * S * (1 - a * S) * ((3 * S - 2) + a * S * (6 - 7 * S))
  let C := (D - 1) * z ^ 2 - z * Dpp
  let w := y * (1 + da * S)
  let wp := S * (1 + da * (3 * S - 2))
  let wpp := y * S * (-2 + da * (4 - 12 * S))
  let wppp := S * (-2 * (3 * S - 2) + da * (-8 + 60 * S - 60 * S ^ 2))
  A * wpp ^ 2 + (5 / 16) / z * wppp ^ 2 + B * wp ^ 2 + C * w ^ 2

def upperPolyEven14 (y : Rat) : Rat :=
  let u := y ^ 2
  1678940163137557 / 4052734375000
  + u * (-10343659123957933 / 8105468750000
  + u * (88321557932433 / 1621093750000
  + u * (2482270507789 / 4052734375000
  + u * (49399973683 / 8105468750000
  + u * (-10866837691 / 8105468750000
  + u * (-52311 / 12207031250
  + u * (-441 / 24414062500)))))))

def upperMoment14 : Rat :=
  1678940163137557 / 4052734375000
  + (-10343659123957933 / 8105468750000) / 3
  + (88321557932433 / 1621093750000) / 5
  + (2482270507789 / 4052734375000) / 7
  + (49399973683 / 8105468750000) / 9
  + (-10866837691 / 8105468750000) / 11
  + (-52311 / 12207031250) / 13
  + (-441 / 24414062500) / 15

def symUpperMargin (x : Rat) : Rat :=
  let t := x * (x + 2)
  (1 + x) * (1 - t / 2 + 3 * t ^ 2 / 8) - 1

def symLowerMargin (x : Rat) : Rat :=
  let t := x * (x + 2)
  1 - (1 + x) * (1 - t / 2 + 3 * t ^ 2 / 8 - 5 * t ^ 3 / 16)

def symDerivMargin (x : Rat) : Rat :=
  let t := x * (x + 2)
  (3 * t ^ 2 / 8) * (1 + x) ^ 3 - ((1 + x) ^ 3 - (1 + x) ^ 2 - t / 2)

theorem wet_symbol_identities (x : Rat) :
    symUpperMargin x = x ^ 3 * (3 * x ^ 2 + 15 * x + 20) / 8 ∧
    symLowerMargin x = x ^ 4 * (5 * x ^ 3 + 35 * x ^ 2 + 84 * x + 70) / 16 ∧
    symDerivMargin x = x ^ 3 * (3 * x ^ 4 + 21 * x ^ 3 + 57 * x ^ 2 + 75 * x + 40) / 8 := by
  unfold symUpperMargin symLowerMargin symDerivMargin
  grind

private theorem rat_pow_nonneg {a : Rat} (ha : 0 ≤ a) : ∀ n : Nat, 0 ≤ a ^ n
  | 0 => by
      have h0 : a ^ 0 = 1 := by grind
      rw [h0]
      decide
  | n + 1 => by
      have hn := rat_pow_nonneg ha n
      have h : 0 ≤ a ^ n * a := Rat.mul_nonneg hn ha
      grind

private theorem rat_inv_nonneg_of_pos {b : Rat} (hb : 0 < b) : 0 ≤ b⁻¹ := by
  by_cases hneg : b⁻¹ < 0
  · have h1 : 0 < (-b⁻¹) := by grind
    have h2 : 0 < b * (-b⁻¹) := Rat.mul_pos hb h1
    have hne : b ≠ 0 := by grind
    have hinv : b * b⁻¹ = 1 := Rat.mul_inv_cancel b hne
    grind
  · grind

private theorem rat_le_of_mul_pos {u v c : Rat} (hc : 0 < c) (h : u * c ≤ v * c) : u ≤ v := by
  have hc_inv : 0 ≤ c⁻¹ := rat_inv_nonneg_of_pos hc
  have hm := Rat.mul_le_mul_of_nonneg_right h hc_inv
  have hc_ne : c ≠ 0 := by grind
  have hinv : c * c⁻¹ = 1 := Rat.mul_inv_cancel c hc_ne
  rw [Rat.mul_assoc, Rat.mul_assoc, hinv, Rat.mul_one, Rat.mul_one] at hm
  exact hm

theorem wet_symbol_bounds (x : Rat) (hx : 0 ≤ x) :
    1 - (x * (x + 2)) / 2 + 3 * (x * (x + 2)) ^ 2 / 8 - 5 * (x * (x + 2)) ^ 3 / 16 ≤ 1 / (1 + x) ∧
    1 / (1 + x) ≤ 1 - (x * (x + 2)) / 2 + 3 * (x * (x + 2)) ^ 2 / 8 ∧
    (1 - 1 / (1 + x)) - (x * (x + 2)) / (2 * (1 + x) ^ 3) ≤ 3 * (x * (x + 2)) ^ 2 / 8 := by
  have hx1 : 0 < 1 + x := by grind
  have hx1_ne : 1 + x ≠ 0 := by grind
  have hx1_inv : (1 + x) * (1 + x)⁻¹ = 1 := Rat.mul_inv_cancel (1 + x) hx1_ne
  have hx1_2 : 0 < (1 + x) ^ 2 := by
    have hp := Rat.mul_pos hx1 hx1
    grind
  have hx1_3 : 0 < (1 + x) ^ 3 := by
    have hp := Rat.mul_pos hx1_2 hx1
    grind
  have hx1_3_ne : (1 + x) ^ 3 ≠ 0 := by grind
  have hx1_3_inv : (1 + x) ^ 3 * ((1 + x) ^ 3)⁻¹ = 1 := Rat.mul_inv_cancel ((1 + x) ^ 3) hx1_3_ne
  have hx3 : 0 ≤ x ^ 3 := rat_pow_nonneg hx 3
  have hx4 : 0 ≤ x ^ 4 := rat_pow_nonneg hx 4
  have hid := wet_symbol_identities x
  unfold symUpperMargin symLowerMargin symDerivMargin at hid
  dsimp only at hid
  have h_up_num : 0 ≤ x ^ 3 * (3 * x ^ 2 + 15 * x + 20) / 8 := by
    have hx2 : 0 ≤ x ^ 2 := rat_pow_nonneg hx 2
    have hp : 0 ≤ 3 * x ^ 2 + 15 * x + 20 := by grind
    have hm := Rat.mul_nonneg hx3 hp
    grind
  have h_lo_num : 0 ≤ x ^ 4 * (5 * x ^ 3 + 35 * x ^ 2 + 84 * x + 70) / 16 := by
    have hx2 : 0 ≤ x ^ 2 := rat_pow_nonneg hx 2
    have hp : 0 ≤ 5 * x ^ 3 + 35 * x ^ 2 + 84 * x + 70 := by grind
    have hm := Rat.mul_nonneg hx4 hp
    grind
  have h_der_num : 0 ≤ x ^ 3 * (3 * x ^ 4 + 21 * x ^ 3 + 57 * x ^ 2 + 75 * x + 40) / 8 := by
    have hx2 : 0 ≤ x ^ 2 := rat_pow_nonneg hx 2
    have hp : 0 ≤ 3 * x ^ 4 + 21 * x ^ 3 + 57 * x ^ 2 + 75 * x + 40 := by grind
    have hm := Rat.mul_nonneg hx3 hp
    grind
  have h1 : 1 - x * (x + 2) / 2 + 3 * (x * (x + 2)) ^ 2 / 8 - 5 * (x * (x + 2)) ^ 3 / 16 ≤ 1 / (1 + x) := by
    apply rat_le_of_mul_pos hx1
    have hdiv : 1 / (1 + x) * (1 + x) = 1 := by
      rw [Rat.div_def, Rat.one_mul, Rat.mul_comm, hx1_inv]
    rw [hdiv, Rat.mul_comm]
    grind
  have h2 : 1 / (1 + x) ≤ 1 - x * (x + 2) / 2 + 3 * (x * (x + 2)) ^ 2 / 8 := by
    apply rat_le_of_mul_pos hx1
    have hdiv : 1 / (1 + x) * (1 + x) = 1 := by
      rw [Rat.div_def, Rat.one_mul, Rat.mul_comm, hx1_inv]
    rw [hdiv, Rat.mul_comm (1 - x * (x + 2) / 2 + 3 * (x * (x + 2)) ^ 2 / 8) (1 + x)]
    grind
  have h3 : (1 - 1 / (1 + x)) - x * (x + 2) / (2 * (1 + x) ^ 3) ≤ 3 * (x * (x + 2)) ^ 2 / 8 := by
    apply rat_le_of_mul_pos hx1_3
    have hpow3 : (1 + x) ^ 3 = (1 + x) ^ 2 * (1 + x) := by grind
    have hdiv1 : (1 / (1 + x)) * (1 + x) ^ 3 = (1 + x) ^ 2 := by
      rw [hpow3, Rat.div_def, Rat.one_mul]
      calc (1 + x)⁻¹ * ((1 + x) ^ 2 * (1 + x))
          = (1 + x) ^ 2 * ((1 + x) * (1 + x)⁻¹) := by grind
        _ = (1 + x) ^ 2 * 1 := by rw [hx1_inv]
        _ = (1 + x) ^ 2 := Rat.mul_one _
    have hdiv2 : (x * (x + 2) / (2 * (1 + x) ^ 3)) * (1 + x) ^ 3 = x * (x + 2) / 2 := by
      rw [Rat.div_def, Rat.mul_assoc]
      have hsub : (2 * (1 + x) ^ 3)⁻¹ * (1 + x) ^ 3 = 2⁻¹ := by
        have h2ne : (2 : Rat) ≠ 0 := by decide
        have hi : (2 * (1 + x) ^ 3) * (2⁻¹ * ((1 + x) ^ 3)⁻¹) = 1 := by
          calc (2 * (1 + x) ^ 3) * (2⁻¹ * ((1 + x) ^ 3)⁻¹)
              = (2 * 2⁻¹) * ((1 + x) ^ 3 * ((1 + x) ^ 3)⁻¹) := by grind
            _ = 1 * 1 := by rw [Rat.mul_inv_cancel 2 h2ne, hx1_3_inv]
            _ = 1 := Rat.one_mul 1
        have huniq := Rat.inv_mul_cancel (2 * (1 + x) ^ 3) (by grind)
        have hstep : (2 * (1 + x) ^ 3)⁻¹ = 2⁻¹ * ((1 + x) ^ 3)⁻¹ := by
          have hc : (2 * (1 + x) ^ 3)⁻¹ * (2 * (1 + x) ^ 3 * (2⁻¹ * ((1 + x) ^ 3)⁻¹)) = (2 * (1 + x) ^ 3)⁻¹ * 1 :=
            congrArg ((2 * (1 + x) ^ 3)⁻¹ * ·) hi
          rw [Rat.mul_one, ← Rat.mul_assoc, huniq, Rat.one_mul] at hc
          exact hc.symm
        rw [hstep, Rat.mul_assoc, Rat.mul_comm ((1 + x) ^ 3)⁻¹, hx1_3_inv, Rat.mul_one]
      rw [hsub, ← Rat.div_def]
    have hlhs : ((1 - 1 / (1 + x)) - x * (x + 2) / (2 * (1 + x) ^ 3)) * (1 + x) ^ 3 =
        (1 + x) ^ 3 - (1 / (1 + x)) * (1 + x) ^ 3 - (x * (x + 2) / (2 * (1 + x) ^ 3)) * (1 + x) ^ 3 := by
      grind
    rw [hlhs, hdiv1, hdiv2]
    grind
  exact ⟨h1, h2, h3⟩

private theorem P_cleared_eq (a p z S : Rat) :
    a ^ 2 * P_poly a p z S =
      (a ^ 2 * (-(36 / 5) * a * p + (56 / 5) * a - 5) +
       a * (a * z) * (-(24 / 5) * a * p + (4 / 5) * a + 5) +
       (a * z) ^ 2 * (-3 * a))
      + S * (
        a ^ 2 * ((3456 / 25) * a ^ 2 * p - (5376 / 25) * a ^ 2 + 108 * a * p - 72 * a + 15) +
        a * (a * z) * ((216 / 25) * a ^ 2 * p ^ 2 - (216 / 25) * a ^ 2 * p + (96 / 5) * a ^ 2 - (18 / 5) * a * p - (42 / 5) * a) +
        (a * z) ^ 2 * ((54 / 25) * a ^ 2 * p - (9 / 25) * a ^ 2))
      + S ^ 2 * (
        a ^ 2 * (-(7776 / 25) * a ^ 3 * p + (12096 / 25) * a ^ 3 - (29808 / 25) * a ^ 2 * p + (40968 / 25) * a ^ 2 - 162 * a * p + 72 * a) +
        a * (a * z) * (-(864 / 25) * a ^ 3 * p ^ 2 + (2604 / 25) * a ^ 3 * p - (492 / 5) * a ^ 3 - (324 / 25) * a ^ 2 * p ^ 2 + (1272 / 25) * a ^ 2 * p - (1128 / 25) * a ^ 2) +
        (a * z) ^ 2 * (-(54 / 25) * a ^ 3 * p + (59 / 25) * a ^ 3))
      + S ^ 3 * (
        a ^ 2 * ((4608 / 25) * a ^ 4 * p - (7168 / 25) * a ^ 4 + (53568 / 25) * a ^ 3 * p - (80128 / 25) * a ^ 3 + (36288 / 25) * a ^ 2 * p - (48048 / 25) * a ^ 2) +
        a * (a * z) * ((648 / 25) * a ^ 4 * p ^ 2 - (2232 / 25) * a ^ 4 * p + (1904 / 25) * a ^ 4 + (216 / 5) * a ^ 3 * p ^ 2 - (4302 / 25) * a ^ 3 * p + (4262 / 25) * a ^ 3) +
        (a * z) ^ 2 * ((18 / 25) * a ^ 4 * p - (28 / 25) * a ^ 4))
      + S ^ 4 * (
        a ^ 2 * (-(5616 / 5) * a ^ 4 * p + (8736 / 5) * a ^ 4 - (11664 / 5) * a ^ 3 * p + (17244 / 5) * a ^ 3) +
        a * (a * z) * (-(756 / 25) * a ^ 4 * p ^ 2 + (3012 / 25) * a ^ 4 * p - (2856 / 25) * a ^ 4))
      + S ^ 5 * (a ^ 2 * P5 a p) := by
  unfold P_poly P0 P1 P2 P3 P4 P5
  grind

private theorem sub_S0 (a p h_s az : Rat) (haz : az = 5 / 3 - a * ((11 + 24 * p) / 15) + h_s * a ^ 2) :
    (a ^ 2 * (-(36 / 5) * a * p + (56 / 5) * a - 5) +
     a * az * (-(24 / 5) * a * p + (4 / 5) * a + 5) +
     az ^ 2 * (-3 * a)) = a ^ 3 * (-12 * p + 9 - 5 * h_s + a * R0 a p h_s) := by
  unfold R0
  grind

private theorem sub_S1 (a p h_s az : Rat) (haz : az = 5 / 3 - a * ((11 + 24 * p) / 15) + h_s * a ^ 2) :
    (a ^ 2 * ((3456 / 25) * a ^ 2 * p - (5376 / 25) * a ^ 2 + 108 * a * p - 72 * a + 15) +
     a * az * ((216 / 25) * a ^ 2 * p ^ 2 - (216 / 25) * a ^ 2 * p + (96 / 5) * a ^ 2 - (18 / 5) * a * p - (42 / 5) * a) +
     az ^ 2 * ((54 / 25) * a ^ 2 * p - (9 / 25) * a ^ 2)) =
    a ^ 3 * ((216 / 25) * p ^ 2 + (2658 / 25) * p - 824 / 25 + a * R1 a p h_s) := by
  unfold R1
  grind

private theorem sub_S2 (a p h_s az : Rat) (haz : az = 5 / 3 - a * ((11 + 24 * p) / 15) + h_s * a ^ 2) :
    (a ^ 2 * (-(7776 / 25) * a ^ 3 * p + (12096 / 25) * a ^ 3 - (29808 / 25) * a ^ 2 * p + (40968 / 25) * a ^ 2 - 162 * a * p + 72 * a) +
     a * az * (-(864 / 25) * a ^ 3 * p ^ 2 + (2604 / 25) * a ^ 3 * p - (492 / 5) * a ^ 3 - (324 / 25) * a ^ 2 * p ^ 2 + (1272 / 25) * a ^ 2 * p - (1128 / 25) * a ^ 2) +
     az ^ 2 * (-(54 / 25) * a ^ 3 * p + (59 / 25) * a ^ 3)) =
    a ^ 3 * (-(108 / 5) * p ^ 2 - (416 / 5) * p + 151 / 45 + a * R2 a p h_s) := by
  unfold R2
  grind

private theorem sub_S3 (a p h_s az : Rat) (haz : az = 5 / 3 - a * ((11 + 24 * p) / 15) + h_s * a ^ 2) :
    (a ^ 2 * ((4608 / 25) * a ^ 4 * p - (7168 / 25) * a ^ 4 + (53568 / 25) * a ^ 3 * p - (80128 / 25) * a ^ 3 + (36288 / 25) * a ^ 2 * p - (48048 / 25) * a ^ 2) +
     a * az * ((648 / 25) * a ^ 4 * p ^ 2 - (2232 / 25) * a ^ 4 * p + (1904 / 25) * a ^ 4 + (216 / 5) * a ^ 3 * p ^ 2 - (4302 / 25) * a ^ 3 * p + (4262 / 25) * a ^ 3) +
     az ^ 2 * ((18 / 25) * a ^ 4 * p - (28 / 25) * a ^ 4)) =
    a ^ 3 * (a * R3 a p h_s) := by
  unfold R3
  grind

private theorem sub_S4 (a p h_s az : Rat) (haz : az = 5 / 3 - a * ((11 + 24 * p) / 15) + h_s * a ^ 2) :
    (a ^ 2 * (-(5616 / 5) * a ^ 4 * p + (8736 / 5) * a ^ 4 - (11664 / 5) * a ^ 3 * p + (17244 / 5) * a ^ 3) +
     a * az * (-(756 / 25) * a ^ 4 * p ^ 2 + (3012 / 25) * a ^ 4 * p - (2856 / 25) * a ^ 4)) =
    a ^ 3 * (a * R4 a p h_s) := by
  unfold R4
  grind

private theorem sub_S5 (a p : Rat) :
    a ^ 2 * P5 a p = a ^ 3 * (a * R5 a p) := by
  unfold P5 R5
  grind

theorem wet_residual_identity (a p z h_s S : Rat) (ha : a ≠ 0) :
    clearedResidual a p z S = S * P_poly a p z S ∧
    a ^ 2 * P_poly a p (5 / (3 * a) - (11 + 24 * p) / 15 + h_s * a) S =
      a ^ 3 * (F_poly p S - 5 * h_s + a * R_poly a p S h_s) := by
  constructor
  · unfold clearedResidual dOddEval P_poly P0 P1 P2 P3 P4 P5
    grind
  · have haz : a * (5 / (3 * a) - (11 + 24 * p) / 15 + h_s * a) =
        5 / 3 - a * ((11 + 24 * p) / 15) + h_s * a ^ 2 := by
      have h3a : 3 * a ≠ 0 := by grind
      have hinv : a * (3 * a)⁻¹ = 3⁻¹ := by
        have h3ne : (3 : Rat) ≠ 0 := by decide
        have hi : (3 * a) * (3⁻¹ * a⁻¹) = 1 := by
          calc (3 * a) * (3⁻¹ * a⁻¹) = (3 * 3⁻¹) * (a * a⁻¹) := by grind
            _ = 1 * 1 := by rw [Rat.mul_inv_cancel 3 h3ne, Rat.mul_inv_cancel a ha]
            _ = 1 := Rat.one_mul 1
        have huniq := Rat.inv_mul_cancel (3 * a) h3a
        have hstep : (3 * a)⁻¹ = 3⁻¹ * a⁻¹ := by
          have h1 : (3 * a)⁻¹ = (3 * a)⁻¹ * 1 := (Rat.mul_one _).symm
          rw [h1, ← hi, ← Rat.mul_assoc, huniq, Rat.one_mul]
        calc a * (3 * a)⁻¹ = a * (3⁻¹ * a⁻¹) := by rw [hstep]
          _ = 3⁻¹ * (a * a⁻¹) := by grind
          _ = 3⁻¹ := by rw [Rat.mul_inv_cancel a ha, Rat.mul_one]
      have h5 : a * (5 / (3 * a)) = 5 / 3 := by
        rw [Rat.div_def, ← Rat.mul_assoc, Rat.mul_comm a 5, Rat.mul_assoc, hinv, ← Rat.div_def]
      grind
    rw [P_cleared_eq]
    have h0 := sub_S0 a p h_s _ haz
    have h1 := sub_S1 a p h_s _ haz
    have h2 := sub_S2 a p h_s _ haz
    have h3 := sub_S3 a p h_s _ haz
    have h4 := sub_S4 a p h_s _ haz
    have h5 := sub_S5 a p
    rw [h0, h1, h2, h3, h4, h5]
    unfold F_poly R_poly
    grind

theorem wet_lower (S : Rat) (hS0 : 0 ≤ S) (hS1 : S ≤ 1) :
    (839795191 / 1953125000 : Rat) ≤ P_spec S := by
  have h1mS : 0 ≤ 1 - S := by grind
  have hS2 : 0 ≤ S ^ 2 := rat_pow_nonneg hS0 2
  have hS3 : 0 ≤ S ^ 3 := rat_pow_nonneg hS0 3
  have hS4 : 0 ≤ S ^ 4 := rat_pow_nonneg hS0 4
  have hS5 : 0 ≤ S ^ 5 := rat_pow_nonneg hS0 5
  have hT2 : 0 ≤ (1 - S) ^ 2 := rat_pow_nonneg h1mS 2
  have hT3 : 0 ≤ (1 - S) ^ 3 := rat_pow_nonneg h1mS 3
  have hT4 : 0 ≤ (1 - S) ^ 4 := rat_pow_nonneg h1mS 4
  have hT5 : 0 ≤ (1 - S) ^ 5 := rat_pow_nonneg h1mS 5
  have hbern : P_spec S =
      (1873 / 2500 : Rat) * (1 - S) ^ 5 +
      5 * (21287531 / 31250000 : Rat) * S * (1 - S) ^ 4 +
      10 * (3948029319 / 6250000000 : Rat) * S ^ 2 * (1 - S) ^ 3 +
      10 * (11404677651 / 19531250000 : Rat) * S ^ 3 * (1 - S) ^ 2 +
      5 * (40767904461 / 78125000000 : Rat) * S ^ 4 * (1 - S) +
      (839795191 / 1953125000 : Rat) * S ^ 5 := by
    unfold P_spec P_poly P0 P1 P2 P3 P4 P5
    grind
  have hpart : (1 - S) ^ 5 + 5 * S * (1 - S) ^ 4 + 10 * S ^ 2 * (1 - S) ^ 3 +
      10 * S ^ 3 * (1 - S) ^ 2 + 5 * S ^ 4 * (1 - S) + S ^ 5 = 1 := by
    grind
  have ht0 : 0 ≤ (1 - S) ^ 5 := hT5
  have ht1 : 0 ≤ 5 * S * (1 - S) ^ 4 := by
    have h := Rat.mul_nonneg hS0 hT4
    grind
  have ht2 : 0 ≤ 10 * S ^ 2 * (1 - S) ^ 3 := by
    have h := Rat.mul_nonneg hS2 hT3
    grind
  have ht3 : 0 ≤ 10 * S ^ 3 * (1 - S) ^ 2 := by
    have h := Rat.mul_nonneg hS3 hT2
    grind
  have ht4 : 0 ≤ 5 * S ^ 4 * (1 - S) := by
    have h := Rat.mul_nonneg hS4 h1mS
    grind
  have hm0 := Rat.mul_nonneg (show (0 : Rat) ≤ 1873 / 2500 - 839795191 / 1953125000 by grind) ht0
  have hm1 := Rat.mul_nonneg (show (0 : Rat) ≤ 21287531 / 31250000 - 839795191 / 1953125000 by grind) ht1
  have hm2 := Rat.mul_nonneg (show (0 : Rat) ≤ 3948029319 / 6250000000 - 839795191 / 1953125000 by grind) ht2
  have hm3 := Rat.mul_nonneg (show (0 : Rat) ≤ 11404677651 / 19531250000 - 839795191 / 1953125000 by grind) ht3
  have hm4 := Rat.mul_nonneg (show (0 : Rat) ≤ 40767904461 / 78125000000 - 839795191 / 1953125000 by grind) ht4
  grind

theorem wet_lower_ellipticity (S : Rat) (hS0 : 0 ≤ S) (hS1 : S ≤ 1) :
    (595299 / 1000000 : Rat) ≤ (1 - S / 100) ^ 3 - 3 / 8 ∧
    (404 : Rat) < (829 / 5 : Rat) * (2 * (1 - S / 100) ^ 3 + 1 / 2) ∧
    S * (-2 + (28 / 2500 : Rat) * (4 - 12 * S)) ≤ 0 := by
  have h1mS : 0 ≤ 1 - S := by grind
  have h_pos : 0 ≤ 1 - S / 100 := by grind
  have hD_lb : (99 / 100 : Rat) ^ 3 ≤ (1 - S / 100) ^ 3 := by
    have ha : 0 ≤ (1 - S / 100) - 99 / 100 := by grind
    have hb : 0 ≤ (1 - S / 100) ^ 2 + (99 / 100) * (1 - S / 100) + (99 / 100) ^ 2 := by
      have hsq : 0 ≤ (1 - S / 100) ^ 2 := rat_pow_nonneg h_pos 2
      grind
    have hprod := Rat.mul_nonneg ha hb
    grind
  have hr : S * (-2 + (28 / 2500 : Rat) * (4 - 12 * S)) ≤ 0 := by
    have hneg : 0 ≤ 2 - (28 / 2500 : Rat) * (4 - 12 * S) := by grind
    have hprod := Rat.mul_nonneg hS0 hneg
    grind
  grind

private theorem termA_u_eq (u : Rat) :
    let S := 1 - u
    let a : Rat := 1 / 100
    let da : Rat := 7 / 625
    let A := (1 - a * S) ^ 3 - 3 / 8
    A * u * S ^ 2 * (-2 + da * (4 - 12 * S)) ^ 2 =
    S * ((0) + u * ((253840851291 / 97656250000) + u * ((-68489122053 / 24414062500) +
      u * ((9839787237 / 48828125000) + u * ((29504044 / 6103515625) +
      u * ((-35533201 / 97656250000) + u * ((-116823 / 24414062500) + u * (-441 / 24414062500)))))))) := by
  grind

private theorem term3_u_eq (u : Rat) :
    let S := 1 - u
    let z : Rat := 166
    let da : Rat := 7 / 625
    let wppp := S * (-2 * (3 * S - 2) + da * (-8 + 60 * S - 60 * S ^ 2))
    (5 / 16) / z * wppp ^ 2 =
    S * ((426409 / 51875000) + u * ((-3149419 / 51875000) + u * ((1468899 / 10375000) +
      u * ((-1099437 / 10375000) + u * ((4599 / 259375) + u * (-441 / 518750)))))) := by
  grind

private theorem termB_u_eq (u : Rat) :
    let S := 1 - u
    let a : Rat := 1 / 100
    let z : Rat := 166
    let da : Rat := 7 / 625
    let B := z * (2 * (1 - a * S) ^ 3 + 1 / 2)
    let wp := S * (1 + da * (3 * S - 2))
    B * wp ^ 2 =
    S * ((2528474171588 / 6103515625) + u * ((-527116462831 / 1220703125) +
      u * ((1703463808137 / 97656250000) + u * ((670095437 / 6103515625) +
      u * ((-223193059 / 48828125000) + u * ((-1078917 / 12207031250) + u * (-36603 / 97656250000))))))) := by
  grind

private theorem termC_u_eq (u : Rat) :
    let S := 1 - u
    let a : Rat := 1 / 100
    let z : Rat := 166
    let da : Rat := 7 / 625
    let D := (1 - a * S) ^ 3
    let Dpp := 6 * a * S * (1 - a * S) * ((3 * S - 2) + a * S * (6 - 7 * S))
    let C := (D - 1) * z ^ 2 - z * Dpp
    C * u * (1 + da * S) ^ 2 =
    S * ((0) + u * ((-5168812127032 / 6103515625) + u * ((48465527826 / 1220703125) +
      u * ((795225241 / 1953125000) + u * ((-232409877 / 19531250000) +
      u * ((-93541 / 2441406250) + u * (85407 / 97656250000))))))) := by
  grind

private theorem upperIntegrand_u_eq (u : Rat) :
    let S := 1 - u
    let a : Rat := 1 / 100
    let z : Rat := 166
    let da : Rat := 7 / 625
    let h := 1 - a * S
    let D := h ^ 3
    let A := D - 3 / 8
    let B := z * (2 * D + 1 / 2)
    let Dpp := 6 * a * S * (1 - a * S) * ((3 * S - 2) + a * S * (6 - 7 * S))
    let C := (D - 1) * z ^ 2 - z * Dpp
    let wp := S * (1 + da * (3 * S - 2))
    let wppp := S * (-2 * (3 * S - 2) + da * (-8 + 60 * S - 60 * S ^ 2))
    A * u * S ^ 2 * (-2 + da * (4 - 12 * S)) ^ 2 +
      (5 / 16) / z * wppp ^ 2 + B * wp ^ 2 + C * u * (1 + da * S) ^ 2 =
    S * (1678940163137557 / 4052734375000
      + u * (-10343659123957933 / 8105468750000
      + u * (88321557932433 / 1621093750000
      + u * (2482270507789 / 4052734375000
      + u * (49399973683 / 8105468750000
      + u * (-10866837691 / 8105468750000
      + u * (-52311 / 12207031250
      + u * (-441 / 24414062500)))))))) := by
  have hA := termA_u_eq u
  have h3 := term3_u_eq u
  have hB := termB_u_eq u
  have hC := termC_u_eq u
  dsimp only at hA h3 hB hC ⊢
  rw [hA, h3, hB, hC]
  grind

theorem wet_upper_moment (y : Rat) :
    upperIntegrand_166 y = (1 - y ^ 2) * upperPolyEven14 y ∧
    upperMoment14 = -2733026518184861 / 22819427490234375 ∧
    upperMoment14 < 0 := by
  constructor
  · have hu := upperIntegrand_u_eq (y ^ 2)
    unfold upperIntegrand_166 upperPolyEven14
    dsimp only
    dsimp only at hu
    have h_wpp : ∀ r : Rat, (y * (1 - y ^ 2) * r) ^ 2 = y ^ 2 * (1 - y ^ 2) ^ 2 * r ^ 2 := by intro; grind
    have h_w : ∀ r : Rat, (y * r) ^ 2 = y ^ 2 * r ^ 2 := by intro; grind
    have h_a1 : ∀ a b c : Rat, a * (y ^ 2 * b * c) = a * y ^ 2 * b * c := by intros; grind
    have h_a2 : ∀ a b : Rat, a * (y ^ 2 * b) = a * y ^ 2 * b := by intros; grind
    rw [h_wpp, h_w, h_a1, h_a2]
    exact hu
  · constructor
    · unfold upperMoment14; grind
    · unfold upperMoment14; grind

theorem h_sub_D_pos (a S : Rat) (ha0 : 0 < a) (ha1 : a < 1) (hS0 : 0 < S) (hS1 : S ≤ 1) :
    0 < (1 - a * S) - (1 - a * S) ^ 3 := by
  have h1 : 0 < a * S := Rat.mul_pos ha0 hS0
  have h2 : a * S < 1 := by
    have ha_pos : 0 ≤ a := by grind
    have h1mS : 0 ≤ 1 - S := by grind
    have : a * S ≤ a := by
      have := Rat.mul_nonneg ha_pos h1mS
      grind
    grind
  have h3 : 0 < (1 - a * S) := by grind
  have h4 : 0 < 2 - a * S := by grind
  have hp1 : 0 < (a * S) * (2 - a * S) := Rat.mul_pos h1 h4
  have hp2 : 0 < (1 - a * S) * ((a * S) * (2 - a * S)) := Rat.mul_pos h3 hp1
  grind

end HydroelasticWaveguide
