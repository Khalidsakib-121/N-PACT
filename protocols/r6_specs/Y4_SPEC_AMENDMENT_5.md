# Y4 spec amendment 5 (Oracle, R6): the crash resume (DEV-R6-76, DEV-R6-77)

Oracle, 2026-11-15 (UTC). **Self-contained.** It amends Y4_SPEC_AMENDMENT_4 (bd93f8fc), which itself amends Y4_SPEC_FILLED_v1
(c258fefe) §5 and Y3_Y4_SPEC_AMENDMENT_2 (61577a78) item 2. No file is edited.

**Status of this amendment: written AFTER the event it covers.** The crash relaunch (launch 3) started at 13:32:20Z. This
amendment was written after that, from the Developer's freeze-log rows of 13:29:37Z–13:33:37Z. It records an unplanned
resume forced by an external event. It is not a choice made before the run, and it changes no rule that depends on a Y4
result. **Condition of validity:** no Y4 endpoint (R, interval, PASS/FAIL, non-empty share, NC outcome) was read by anyone
before the relaunch decision. The crash count script r6_crash_counts_mc read draw and status counts only. The Developer
confirms this in the log row that records this amendment. If any endpoint had been read, this amendment is void and the
case goes to the PI.

## 1. The event (from the logged rows; times UTC)

- Launch 1: 02:11:26Z–03:36:18Z. Launch 2 (the one resume that amendment 4 allows): from 03:36:38Z.
- Launch 2 ended in a machine crash, not by the runner.
  - Last sign of life: the freeze-log row of 04:29:41Z.
  - The Y4 rows carry no timestamps. The draw count of launch 2 puts the crash near 04:30Z.
  - The Windows System log records an unclean shutdown (event 41) at 13:10:41Z. Its event 6008 heartbeat (04:06:41Z) is
    stale, earlier than the 04:29:41Z row, and is not used.
  - Windows Update then restarted the machine at 13:11:29Z and 13:20:15Z.
- **Crash bound for the budget:** 05:00:00Z. It is conservative: it counts more wall time as used than can have been used, so
  the total stays at or under 16 h.

## 2. Changes

**2.1 A second resume (launch 3) is allowed, only for this crash.** In amendment 4, "at most one resume" reads "at most one
planned resume, plus one resume after the machine crash of 2026-11-15 (launch 3)". No further launch is allowed without a new
amendment.

**2.2 The 16 h budget is unchanged (DEV-R6-76 keeps it in full).** The wall time is summed over the time each launch ran:
- launch 1: 1 h 24 min 52 s (02:11:26Z–03:36:18Z);
- launch 2: 1 h 23 min 22 s (03:36:38Z to the 05:00:00Z bound);
- launch 3: --wall-hours 13.19. The remainder is 16 h − 2 h 48 min 14 s = 13 h 11 min 46 s = 13.1961 h, rounded DOWN
  to 13.19 h. The Developer's row gives 1.4144 + 1.3895 = 13.196, the same.
The downtime between the crash and the relaunch is not run time and is not counted. Rounding down and the conservative bound
both act against the run, so the total is at most 16 h.

**2.3 Launch 3 resumes exactly; nothing is reordered or re-chosen.**
- The runner and spec are unchanged: r6_launch_v3 f51bb87f, --runner r6_y4_placebo_v3 e7df54c3, --spec Y4_SPEC_FILLED_v1
  c258fefe, --workers 19, --extra "--wall-hours 13.19".
- It is launched at IDLE with affinity 0xfffff0 (read back), and the R4SET9 builder identity is re-passed.
- Every (unit, t) with a '_draw_done' line in any earlier part is skipped.
- U1 continues from its completed draws. A draw in flight at the crash is re-run from its own stream and gives the same
  result.
- The fixed unit order of §5 is unchanged. A unit's status is its LAST status line (amendment 4 / DEV-R6-51).
- The worker count (13, then 18, then 19) changes only speed, not any draw.

**2.4 The wall rule and the partial-unit condition are unchanged.** At the end of launch 3's 13.19 h no new unit starts. A unit
still running is stopped and reported "not run (budget)". Its partial draws are stored, flagged and never summarized; only its
completed-draw count is reported (amendment 2 item 2).

**2.5 Crash-time parts.**
- The parts written by launches 1 and 2 may end in a truncated gzip tail. Readers accept a truncated tail only at the end of
  a file (DEV-R6-68), and only for a non-final part in launch order. The last part, from launch 3, must be complete.
- Before the Y4 summary or the clean room reads these parts, Evaluation's tolerant readers check every crash-time part,
  including the CSV parts, and report each as complete or clean tail. The Developer's r6_crash_counts_mc found no zlib error
  and a clean truncated state in every gzip part it read; it did not read the CSV parts.
- A part whose tail is not a clean truncation (zero-filled or garbage blocks) is a STOP. The handling, cutting at the last
  complete line (logged) or re-running that launch's units, is ruled before any reader proceeds.

## 3. Not covered

Y6b (paused at 1,167 of 2,000, resuming after Y4 ends) and the DEV-R6-52 extraction (relaunched 13:32:56Z at 989 of 3,000) are
not covered here. If the Y6 specification limits launches or wall time, the Y6b resume needs its own note. The extraction has
no budget rule. Their crash-time parts fall under §2.5 in the same way.
