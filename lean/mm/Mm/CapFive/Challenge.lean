import Mathlib.Basic.Real.Basic

noncomputable section

namespace CapFive

def r : ℝ := 4 / 125

def a : ℝ := 33 / 32

def b : ℝ := 5 * a ^ 2 / 6 + r * a

/-- At cap five, this is the polynomial `L` in the support-line bound. -/
def ell (cap h : ℝ) : ℝ :=
  (64 * a * b / 9 + 8 * b * r / 3) * h ^ 2 - 4 * b / 3 * h ^ 3 -
    (32 * b * a ^ 2 / 9 + 4 * b ^ 2 / 3) * h -
    cap ^ 2 * h ^ 2 * (h - 6 * r) ^ 2 / 108

def quad (h : ℝ) : ℝ := h ^ 2 / 12 - 7 * r * h / 3 - r ^ 2

def supportLine (h : ℝ) : ℝ := 1 + 1 / 3200 + (124 / 25) * (h - a)

def lowerGap (cap h : ℝ) : ℝ := ell cap h + quad h * h ^ 4 - supportLine h

def upperGap (cap h : ℝ) : ℝ := ell cap h + quad h * (cap ^ 2 * h ^ 2) - supportLine h

def LowerEndpoint : Prop := ∀ h : ℝ, 0 ≤ h → h ≤ 5 → 0 ≤ lowerGap 5 h

def UpperEndpoint : Prop := ∀ h : ℝ, 0 ≤ h → h ≤ 5 → 0 ≤ upperGap 5 h

def LargeSupport : Prop :=
  ∀ h z : ℝ, 0 ≤ h → h ≤ 5 → h ^ 4 ≤ z → z ≤ 25 * h ^ 2 →
    supportLine h ≤ ell 5 h + quad h * z

def ratioGap (z : ℝ) : ℝ := 17 - 125 * z + 267 * z ^ 2 - 125 * z ^ 3

def RatioBound : Prop := ∀ z : ℝ, 0 ≤ z → z ≤ 1 → 0 ≤ ratioGap z

def seventhGap (u c h : ℝ) : ℝ :=
  (u + h / 3) * (c * (1 - h) ^ 2 + h / 2 - 2 / 5) - 25 * u * h ^ 6 / 243 + h ^ 9 / 243

def SeventhBounds : Prop :=
  (∀ h : ℝ, 0 ≤ h → h ≤ 5 → 0 ≤ seventhGap (3 / 2) 4 h) ∧
  (∀ h : ℝ, 0 ≤ h → h ≤ 5 → 0 ≤ seventhGap 2 6 h) ∧
  (∀ h : ℝ, 0 ≤ h → h ≤ 5 → 0 ≤ seventhGap 5 18 h)

def fourthGap (z : ℝ) : ℝ := 2 - z * (1 - z) * (51 / 25 - z) ^ 4

def FourthBound : Prop := ∀ z : ℝ, 0 ≤ z → z ≤ 1 → 0 ≤ fourthGap z

def oddPeak : ℝ := (23 / 50) * (5 + (50 / 13) * (1 - 23 / 50)) ^ 4

def PeakBound : Prop :=
  ∀ z : ℝ, 0 ≤ z → z ≤ 1 → z * (5 + (50 / 13) * (1 - z)) ^ 4 ≤ oddPeak

def NumericBounds : Prop :=
  oddPeak < 1154 ∧
  (5 * oddPeak) ^ 2 < 27 * (1120 : ℝ) ^ 2 ∧
  ((1 + 4 * (421 / 1000 : ℝ)) / 3) ^ 2 * (2 + 1120 * (421 / 1000 : ℝ) ^ 6) < 699 / 100 ∧
  32 * (421 : ℝ) ^ 4 > (1000 : ℝ) ^ 4 ∧
  (51 / 25 : ℝ) ^ 4 / 4 < 499 / 100

def CapNegativeControl : Prop := lowerGap (51 / 10) a < 0

end CapFive
