---
description: Port the next bundle of the planner, or the unit given as argument
---
Port one unit to moose-rs: $ARGUMENTS

1. Without an argument run `cargo xtask plan --top 10` and take the first bundle that belongs to
   the current phase of `docs/ROADMAP.md`.
2. Give the unit to the `porter` agent.
3. Give the result to the `reviewer` agent, with the class names and the spec directory only.
4. Fix what the review proves. Run `scripts/check.sh` and `scripts/sweep.sh`.
5. Update `tests/exceptions.txt` only for failures that test upstream's solver or tooling and not
   the ported physics, each with its reason.
