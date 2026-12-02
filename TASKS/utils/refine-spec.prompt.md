---
mode: agent
description: Refine a task specification with analysis, alternatives, questions, and validation plan
---

# Task: Refine Specification

Read `TASKS/utils/task_workflow.md`, the current spec, and only the
architecture/testing/search references needed for the task. Use targeted `rg`
searches for affected files.

## Required Work

1. Preserve all original requirements and user remarks.
2. Create the next versioned spec file in the same task folder.
3. Add feasibility analysis, edge cases, risks, and implementation phases.
4. For significant choices, clearly explain why this is an important choice; document 2-3 alternatives (named A; B etc for easy reference) with pros/cons, recommendation, and **USER DECISION NEEDED**.
5. Add grouped numbered questions for unresolved issues.
6. Define validation tier and benchmark expectations.
7. Add panic-risk requirements when data flow, coordinate spaces, scripts, or CLI
   flags could fail.
8. Add model introspection:
   - What assumptions did you make that you did not state explicitly?
   - Where did you make a judgment call that could be wrong?

## Output Sanity Management

Write the refined spec to disk. Do not echo the full spec in chat. Final response:
`Specification updated in <path> with <N> open questions.`

## Critical Rules

- Do not implement anything.
- Do not remove information from earlier specs.
- Do not decide significant unresolved choices for the user.
- Prefer recent reports and focused source excerpts over broad archive reads.
