# Corrigendum 2 to the materiality ruling 49d29f62 (after corrigendum 1, 7e90ab63): the PAPER form of the blindness sentence

Oracle, 2026-11-15 (UTC). DEV-R6-82. It changes only the paper form of the binding sentence. The facts, the ruling's
conclusion and the plain-text form for the documents are unchanged.

**Why.** The printed supplement never uses analysis codes: Y1–Y7 occur only inside ledger ids. A grep of the r6 supplement
sources, outside \C{}, \label{} and \ref{} and comments, finds none. Corrigendum 1's LaTeX form began "No Y4 summary", which
would print an internal code in J.4.

**Binding paper form (LaTeX, verbatim; once, in Supplement J.4, sec:y4; typed in the text, not a ledger macro):**
"No placebo summary (mean $R$, interval, PASS/FAIL, non-empty share or negative-control result) had been computed before the
crash resume; a scratch key check displayed the cut counts of four per-draw rows (two draws, each for \MethodName{} and for
the uncertified negative control)."

**Documents for the PI and the evidence files (plain text, unchanged from corrigendum 1):** "No Y4 summary (mean R,
interval, PASS/FAIL, non-empty share or negative-control result) had been computed before the crash resume; a scratch key
check displayed the cut counts of four per-draw rows (two draws, each for CertiN and for the uncertified negative control)."

**Forbidden in the paper sources (main and supplement):** "no Y4 result was seen", "four single draws" and "No Y4 summary".
The last one is the code form, allowed only in the documents. final_verify_r6d enforces the paper form and these three.
