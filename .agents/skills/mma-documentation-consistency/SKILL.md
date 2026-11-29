---
name: mma-documentation-consistency
description: "Check that MMA's documentation, AI-support files and code agree: links, paths and anchors, entity structure and names, signposts, namelists, the input list, the deviations log, stale statements about the project's state, dangling references and the meaning of statements. Use after editing README.md, a module README, AGENTS.md, anything under docs/ai or .agents/skills, the namelists or a core module, and whenever someone asks to verify, review or proofread MMA documentation."
metadata:
  mma-status: maintained
  mma-track: documentation
  mma-owner: maintainers
---

# Check documentation consistency

Two kinds of checks complement each other. Structural checks are deterministic and gate CI. Semantic checks need judgement; their findings are advisory and go to a human. Small inconsistencies count: a stale clause or a dangling reference misleads an agent as much as a wrong fact.

## Procedure

1. **Mode and scope.** The ownership map in `docs/ai/README.md` says which document owns which fact.
   - *Change review*, after an edit: the changed files, for example from `git diff --name-only` against the base branch, and the documents that describe them. When an authoritative document changed, add the AI-support files that link to it or summarise it (question M12).
   - *Full audit*, when someone asks generally to check the documentation, and before a release: every file that the structural checks scan, the module READMEs, every row of the ownership map, every workflow and skill, and the planned entities with what they wait for.
2. **Structural checks.** Run `python3 ai/check_ai_layer.py --with-readme`. Report errors and warnings verbatim. Never fix generated signposts by hand; run `python3 ai/ai_signposts.py`.
3. **Semantic checks.** Work through section C of `references/verification-summary.md` for every statement in scope. Compare each statement with its authoritative source, not with another summary. Treat statements about the project's state, such as "until … exists" or "not yet", as claims to verify (question M11).
4. **Classify** every finding as one of:
   - *inconsistency*: the statement contradicts its source; propose a fix;
   - *justified difference*: cite the reason; a departure from the CPC paper's model or approach needs an entry in `docs/deviations-from-paper.md`;
   - *duplication*: the statement restates a fact owned elsewhere; propose a link;
   - *unclear*: the source is ambiguous or missing; ask.
5. **Fix or propose.** Apply fixes only within the autonomy the user has given. Changes to authoritative documents need the user's agreement unless the user has authorised them.

## Report

State the mode and the files covered. Then use this table, followed by the output of the structural checks:

| File and line | Statement | Authoritative source | Classification | Proposed fix |
| --- | --- | --- | --- | --- |

State which checks could not be performed, for example because a referenced file is missing.
