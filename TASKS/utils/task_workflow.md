# Task Workflow

Use this file for task creation, specification refinement, implementation, and
report conventions.

## Lifecycle

1. Draft a task spec in `TASKS/<task_name>/V0.md`.
2. Run one or two refinement rounds to produce `V1.md`, `V2.md`, etc.
3. Implement the approved spec.
4. Validate with the tier selected in the spec.
5. Write `report.md` using `TASKS/_TEMPLATE/report.md`.
6. After several feature tasks, run a refactoring-check task.

## Specification Rules

- Preserve original requirements while refining.
- Mark unresolved choices as **USER DECISION NEEDED**.
- Include alternatives, pros/cons, recommendation, risks, and validation.
- Include panic-risk analysis when data flow, coordinate spaces, scripts, or CLI
  flag combinations could fail.
- Do not implement during a refine-spec task.
- Do not print the full generated spec; write it to disk and summarize.

## Implementation Rules

- Verify the spec is approved or clearly state unresolved decisions.
- Make one logical change at a time.
- Validate incrementally with the fastest relevant command.
- Diagnose failures before more edits.
- For the same command and same underlying error, make at most two fix attempts
  before changing strategy or asking for guidance.
- Distinguish pre-existing baseline failures from introduced failures.

## Reports

Reports should include:

- Summary.
- Files created/modified at a useful level of detail.
- Verification commands and results.
- Benchmark evidence when relevant.
- Deviations from spec.
- Significant self-critique and follow-up tasks.
- Tentative git message and description.

Do not paste full logs. Link or name log files and summarize important lines.

## Prompt Output Pattern

Spec refinement final response:

`Specification updated in <path> with <N> open questions.`

Implementation final response:

`Implementation completed. <verification summary>. See <report path> for details.`
