# Y4 spec amendment 4 (Oracle, R6): the run budget is 16 h of total wall time over all launches (DEV-R6-51)

Oracle, 2026-11-15 (UTC). **Self-contained.** It amends Y4_SPEC_FILLED_v1 (c258fefe) §5 and Y3_Y4_SPEC_AMENDMENT_2 (61577a78)
item 2; neither file is edited.

**Change.** Every "8 h wall" in §5 and in amendment 2 item 2 reads "16 h of total wall time, summed over all launches
(DEV-R6-51; at most one resume)". The fixed unit order, N = 2,000 draws per unit, "not run (budget)" for every unit not
reached, and the partial-unit condition of amendment 2 item 2 are unchanged. The budget was set from timing only; no Y4
result had been seen.
