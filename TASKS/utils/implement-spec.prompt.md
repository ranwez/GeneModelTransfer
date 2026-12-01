---
mode: agent
description: Implement an approved specification with verification and report
---

# Task: Implement Specification

Read  `TASKS/utils/task_workflow.md`, the approved spec, and focused source
context. 

## Pre-Implementation

1. Confirm the spec is approved, or list unresolved **USER DECISION NEEDED** items.
2. Plan small, testable steps.

## Implementation Discipline

- Make one logical change at a time.
- Keep the repository runnable.
- Validate incrementally with the fastest relevant command.
- Fix failures immediately and distinguish pre-existing failures from introduced
  failures.
- For the same failing command and same underlying error, make at most two fix
  attempts before changing strategy or asking for guidance.
- Do not modify expected test values without explicit approval.

## Verification
use bash bin/run_tests.sh to run all tests and verify that the implementation meets the spec.

## Report

Create `report.md` in the task folder using `TASKS/_TEMPLATE/report.md`.
Include commands run, results, deviations, risks, and significant self-critique:
what could have materially improved time, quality, cost, testing, benchmarking,
reporting, or handoff?

## Output Sanity Management

Do not print full generated files, reports, logs, or large diffs. Write artifacts
to disk and summarize. Final response:
`Implementation completed. <verification summary>. See <report path> for details.`
