/-!
Compact statement-audit file (`Challenge.lean`) for:
  "Universal Even Trapping, Nonlocal-to-Local Symbol Sandwich, Two-Term Odd-Mode
   Cutoff Law, and Certified Shallow-Lead Bracket for the 2D Hydroelastic
   Flexural-Gravity Waveguide"
-/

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
  sorry

theorem wet_symbol_bounds (x : Rat) (hx : 0 ≤ x) :
    1 - (x * (x + 2)) / 2 + 3 * (x * (x + 2)) ^ 2 / 8 - 5 * (x * (x + 2)) ^ 3 / 16 ≤ 1 / (1 + x) ∧
    1 / (1 + x) ≤ 1 - (x * (x + 2)) / 2 + 3 * (x * (x + 2)) ^ 2 / 8 ∧
    (1 - 1 / (1 + x)) - (x * (x + 2)) / (2 * (1 + x) ^ 3) ≤ 3 * (x * (x + 2)) ^ 2 / 8 := by
  sorry

theorem wet_residual_identity (a p z h_s S : Rat) (ha : a ≠ 0) :
    clearedResidual a p z S = S * P_poly a p z S ∧
    a ^ 2 * P_poly a p (5 / (3 * a) - (11 + 24 * p) / 15 + h_s * a) S =
      a ^ 3 * (F_poly p S - 5 * h_s + a * R_poly a p S h_s) := by
  sorry

theorem wet_lower (S : Rat) (hS0 : 0 ≤ S) (hS1 : S ≤ 1) :
    (839795191 / 1953125000 : Rat) ≤ P_spec S := by
  sorry

theorem wet_lower_ellipticity (S : Rat) (hS0 : 0 ≤ S) (hS1 : S ≤ 1) :
    (595299 / 1000000 : Rat) ≤ (1 - S / 100) ^ 3 - 3 / 8 ∧
    (404 : Rat) < (829 / 5 : Rat) * (2 * (1 - S / 100) ^ 3 + 1 / 2) ∧
    S * (-2 + (28 / 2500 : Rat) * (4 - 12 * S)) ≤ 0 := by
  sorry

theorem wet_upper_moment (y : Rat) :
    upperIntegrand_166 y = (1 - y ^ 2) * upperPolyEven14 y ∧
    upperMoment14 = -2733026518184861 / 22819427490234375 ∧
    upperMoment14 < 0 := by
  sorry

theorem h_sub_D_pos (a S : Rat) (ha0 : 0 < a) (ha1 : a < 1) (hS0 : 0 < S) (hS1 : S ≤ 1) :
    0 < (1 - a * S) - (1 - a * S) ^ 3 := by
  sorry

end HydroelasticWaveguide
