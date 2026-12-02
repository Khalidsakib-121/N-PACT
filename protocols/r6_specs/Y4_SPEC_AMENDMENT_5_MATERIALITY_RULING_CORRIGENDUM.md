# Corrigendum to the materiality ruling 49d29f62 (Y4 amendment 5): the description of the exposed rows

Oracle, 2026-11-15 (UTC). It corrects one description in Y4_SPEC_AMENDMENT_5_MATERIALITY_RULING.md (49d29f62, logged,
unchanged) and is relayed with it. The ruling's conclusion ("met in substance") and its other consequences are unchanged.

**The error.** §1 and §4 of the ruling say that the scratch check displayed the cut counts of "4 single draws" / "four single
draws". By the logged identities (Y4_EXPOSED_ROW_IDS.json bfe61b52, from r6_y4_exposed_ids 80600c85), the four displayed rows
are per-draw rows of TWO draws: unit U1, table T1, ε = 0.20, t = 679 and t = 1643. Each draw was shown once for the CertiN rule
and once for the uncertified negative control NC-i. The materiality reasoning (§2–§3) holds either way: two draws are fewer
than four, and no summary was computed.

**The corrected binding wording** replaces the clause of the ruling's §4, first bullet:
- LaTeX (paper): "No Y4 summary (mean $R$, interval, PASS/FAIL, non-empty share or negative-control result) had been computed
  before the crash resume; a scratch key check displayed the cut counts of four per-draw rows (two draws, each for
  \MethodName{} and for the uncertified negative control)."
- Plain text (documents): "No Y4 summary (mean R, interval, PASS/FAIL, non-empty share or negative-control result) had been
  computed before the crash resume; a scratch key check displayed the cut counts of four per-draw rows (two draws, each for
  CertiN and for the uncertified negative control)."
- Forbidden anywhere: "no Y4 result was seen" and "four single draws".

The ruling's §2 sentence "Four draws, in unknown units, arms and tables, ..." reads "Two draws, each under two rules, ...". Its
conclusion is unchanged.
