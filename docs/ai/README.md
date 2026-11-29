# MMA AI support: handbook

This handbook defines how MMA supports AI agents: which kinds of files exist, where they live, how they are named and checked, and how anyone can extend them. It is the authoritative source for these conventions. Agents enter through [AGENTS.md](../../AGENTS.md); humans start here.

Conventions version: 3 (see the [changelog](#14-changelog)).

## 1. Principles

- **Provider independence.** Everything is plain Markdown in two open formats: [AGENTS.md](https://agents.md) for instructions and [Agent Skills](https://agentskills.io/specification) for skills. Agent-specific files are generated signposts that point to these.
- **One authoritative source per fact.** Other files summarise in at most a sentence and link to it; the [ownership map](#12-ownership-map) says which file owns which fact.
- **Layers of knowledge.** The CPC paper introduces MMA's core philosophy and physical model, as of version v1.1.0. Decisive analyses and details live in the lower layers, the module READMEs and the source, which are authoritative for them.
- **Links run one way.** AI-support files link into authoritative documentation, never the reverse. The one exception is a short note in the Docker section of `README.md`: it says that AI agents are optional and points to `docker/agents/README.md`. That file's section "How agents work with MMA" says that autonomy is the user's choice, that AI-assisted work is traced and that anyone can extend the AI support, and it points agents to `AGENTS.md` and humans here.
- **Autonomy is the user's choice.** Traceability is a property of commits and pull requests, defined in [CONTRIBUTING.md](../../CONTRIBUTING.md), and holds at every level of autonomy.
- **Open by design.** The shipped entities are templates and intended uses, not a closed set. Users and developers are invited to add entities of every kind, on their own responsibility.
- **Deterministic checks gate; judgement advises.** CI runs only reproducible checks. AI-assisted reviews produce findings for humans.
- **Soft guidance.** The AI support guides agents, and through them users of any background, towards safe and traceable work, such as never changing the numerical core silently. It is not a manual for using AI.
- **Tested in the Docker image.** The AI-support scripts and the agent recipes are developed and tested in the reference Docker image; they are not tested outside it, for example on macOS. The files of the AI support need no particular environment.

## 2. Entity model

| Entity | Purpose | Lives in | Contains | Must not contain |
| --- | --- | --- | --- | --- |
| Router | The one file every agent loads | `AGENTS.md` | Map, routing, repository rules, autonomy defaults | Technical content owned elsewhere |
| Track | Entry point for a broad use case | A heading under Routing in `AGENTS.md` | Routes to workflows and skills | Procedures or facts |
| Workflow | Route to an objective | `docs/ai/workflows/<name>.md` | Entry conditions, route, decisions, exit criteria, links | Commands or technical facts |
| Skill | Reusable procedure | `.agents/skills/<name>/SKILL.md` | Steps, commands, interpretation of results, pitfalls | Facts owned elsewhere |
| Knowledge | What is true about MMA | `README.md`, module READMEs, namelists, source, the CPC paper | Physics, numerics, interfaces, formats, build facts | Agent-specific instructions |
| Record | Dated observation, such as experience with a machine | `docs/ai/records/` | Machine, date, commit, status, findings | Copies of module lists or install steps; personal or sensitive data |
| Signpost | Lets a given agent find an entity | Each agent's standard paths, generated | An import line, a link or a one-line pointer | Any content of its own |

Glossary:

- **Core module**: a module with defined inputs that performs calculations and provides outputs; today CUPRAD, CTDSE and Hankel, listed in the core block of `.github/CODEOWNERS`.
- **Numerical-impact class**: `none`, `roundoff` or `intended`, as defined in [CONTRIBUTING.md](../../CONTRIBUTING.md).
- **Consequential action**: an action that needs explicit authorisation unless granted in advance; the list is in [AGENTS.md](../../AGENTS.md).
- **Tier**: the level of support for an agent; see [section 10](#10-signposts-and-supported-agents).

## 3. Where things live

```text
AGENTS.md                        router (hand-written)
CONTRIBUTING.md                  commit and pull-request conventions
.agents/skills/<name>/           skills; workflow signpost skills are generated here too
docs/ai/README.md                this handbook
docs/ai/workflows/               workflows
docs/ai/templates/               one template per entity type
docs/ai/records/                 records
docs/ai/signposts.yml            signpost manifest
docs/ai/local/                   personal entities, ignored by Git
docs/deviations-from-paper.md    departures from the published version
docker/agents/                   optional AI agents in the Docker image: use and recipes
ai/ai_signposts.py               generates and verifies signposts
ai/check_ai_layer.py             structural checks
ai/tests/                        the structural checks, run as pytest tests
```

Generated signposts live at each agent's standard paths, listed in [section 10](#10-signposts-and-supported-agents).

## 4. Naming

- Use lowercase letters, digits and single hyphens. A skill's name equals its folder name, as the Agent Skills specification requires; a workflow's name equals its file name.
- Every repository skill carries the `mma-` prefix, and personal skills must not use it. In Claude Code a personal skill overrides a project skill of the same name, and a project skill overrides a bundled one; the prefix prevents both silent replacements.
- The prefix is not exclusive to skills: other files of the package may use it too, such as the container commands `mma-build` and `mma-jupyter`.
- Skill names are unique. Workflows are named after their objective (`modify-core`) and their signpost skills add the prefix (`mma-modify-core`), so no hand-written skill may take that name.
- Name entities after what they do, not after a tool or a person.

## 5. Metadata and status

Workflows start with YAML front matter; skills put the same keys in the specification's `metadata` map. Values are strings; quote them when they contain a colon.

| Key | Meaning | Values |
| --- | --- | --- |
| `description` | When to use the entity. For workflows it also becomes the trigger of their signpost skill; skills use the standard `description` field. | One or two sentences, at most 1024 characters |
| `mma-status` | Support level | `maintained`, `community`, `experimental`, `generated` |
| `mma-track` | Track or tracks served | `operation`, `applications`, `core`, `documentation`, comma-separated |
| `mma-owner` | Who maintains it | A GitHub handle, a team or `maintainers` |

An agent decides from the description alone whether to load a skill. Write it as the request a user would make: what the skill achieves and when to use it ("Use when …"), also in words that avoid MMA's terms. Make each skill a coherent unit: too narrow, and several skills load for one task with conflicting steps; too broad, and agents cannot tell when it applies. Agents shorten or drop descriptions when a project has many skills, so keep them specific. See also the [Agent Skills best practices](https://agentskills.io/skill-creation/best-practices).

Records use their own keys, including `record-status` (`unverified` or `verified`); see `docs/ai/templates/record-hpc.md`.

## 6. Scopes and precedence

| Scope | Where | Status label | What the project guarantees |
| --- | --- | --- | --- |
| Maintained | Repository, owned by a maintainer | `maintained` | Structure checks and a named owner who keeps it current |
| Contributed | Repository, merged through a pull request | `community` or `experimental` | Structure checks only; listed apart in `AGENTS.md` |
| Personal | The agent's user directory, such as `~/.agents/skills/`, or `docs/ai/local/` | None | Nothing; the user's own responsibility |

Precedence between scopes differs from agent to agent. Do not rely on it: use distinct names, and keep the `mma-` prefix for repository skills.

## 7. Templates

| Entity | Template |
| --- | --- |
| Track | `docs/ai/templates/track.md` |
| Workflow | `docs/ai/templates/workflow.md` |
| Skill | `docs/ai/templates/skill.md`, copied to `.agents/skills/<name>/SKILL.md` |
| Record | `docs/ai/templates/record-hpc.md` |
| Signpost entry | `docs/ai/templates/signpost-entry.yml` |

## 8. Adding or changing an entity

1. Pick the entity type from the table in [section 2](#2-entity-model). If none fits, see [section 9](#9-proposing-a-new-entity-type).
2. Copy the template, choose a name ([section 4](#4-naming)) and fill in the metadata ([section 5](#5-metadata-and-status)).
3. Link to authoritative documents instead of restating them. Keep within the sizes that the structural checks watch: `AGENTS.md` at most 150 lines, a workflow at most 80 lines, a skill's body at most 500 lines, with longer material in a references folder, and descriptions at most 1024 characters.
4. For a workflow or skill meant for others, add one line to the Routing section of `AGENTS.md`; contributed entities go under "Contributed entities".
5. Run `python3 ai/ai_signposts.py`, then `python3 ai/check_ai_layer.py --with-readme`, and fix every error.
6. Open a pull request following [CONTRIBUTING.md](../../CONTRIBUTING.md), or keep the entity personal.

## 9. Proposing a new entity type

Open a pull request that adds all of the following, so that the new type is as well defined as the existing ones:

1. a row in the entity model ([section 2](#2-entity-model));
2. a template in `docs/ai/templates/`;
3. its location and naming rule;
4. how agents discover it, including any new signpost kind in `ai/ai_signposts.py`;
5. its structural check in `ai/check_ai_layer.py`;
6. an entry in the [changelog](#14-changelog).

## 10. Signposts and supported agents

Signposts let each agent find MMA's entities at the paths it already knows. They are generated from `docs/ai/signposts.yml` by `ai/ai_signposts.py` and contain no content of their own: an import line, a link or a one-line pointer. Never edit them by hand; CI fails when they drift from the manifest.

Tier 1 agents get generated signposts from the project. Consistent files do not prove that an agent loads them; the verification table below records what was actually observed.

| Entity | Canonical | Claude Code | Codex | GitHub Copilot | Gemini CLI | Cursor | Antigravity CLI |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Router | `AGENTS.md` | `CLAUDE.md` imports it | Native | Native | `.gemini/settings.json` lists it | Native | Native |
| Skills | `.agents/skills/` | Pointer skills in `.claude/skills/` | Native | Native | Native | Native | Native |
| Workflows | `docs/ai/workflows/` | Signpost skills | Signpost skills | Signpost skills | Signpost skills | Signpost skills | Signpost skills |
| Core-module rule | `AGENTS.md` | `.claude/rules/mma-numerical-core.md` | Nested `AGENTS.md` in each module | `.github/instructions/mma-numerical-core.instructions.md` | Nested `AGENTS.md` in each module | `.cursor/rules/mma-numerical-core.mdc` | Nested `AGENTS.md` in each module |

For Claude Code, the generator also writes `.claude/.gitignore`, so that the files that Claude Code may create there for a single user, its local settings and worktrees, stay out of Git.

Verified discovery, recorded after testing an agent against this repository:

| Agent | Version and date | Router loaded | Skills listed | Core-module rule |
| --- | --- | --- | --- | --- |
| Claude Code | 2.1.332, 2026-11-29 | Yes, through `CLAUDE.md` | 8 of 8, through `.claude/skills/` | Yes: `.claude/rules/mma-numerical-core.md` loaded on reading a file in `CUPRAD/` |
| Codex | not yet tested | | | |
| GitHub Copilot | not yet tested | | | |
| Gemini CLI | not yet tested | | | |
| Cursor | not yet tested | | | |
| Antigravity CLI | Reported in a review, November 2026; version not recorded | Yes | 7 of 7, before `mma-unit-tests` existed | Not reported |
| Antigravity IDE | Reported in a review, November 2026; version not recorded | Yes | 7 of 7, before `mma-unit-tests` existed | Not reported |

The Antigravity IDE has no signposts of its own: it reads the same files as Antigravity CLI.

Tier 2 is open to everyone: add an entry of kind `pointer-file` to the manifest (template: `docs/ai/templates/signpost-entry.yml`), mark it `community` and say how you tested it. The project does not test Tier 2 signposts.

Signposts only let an installed agent find MMA's entities; they do not install it. Installing agents in the Docker image is separate: one recipe per agent in `docker/agents/`, with the contract in `docker/agents/README.md`. A new agent may need a signpost, a recipe or both.

Known caveats:

- GitHub Copilot and Cursor read both `.claude/skills/` and `.agents/skills/` and may list a skill twice.
- Claude Code reads `CLAUDE.md` instead of `AGENTS.md` when both exist, so the generated `CLAUDE.md` holds only the import line. GitHub Copilot also reads `CLAUDE.md`; the import adds no content of its own.
- Codex builds its initial instruction chain from the repository root to its working directory, and Antigravity CLI reads the `AGENTS.md` files from its working directory up to the repository root, not those below it. Keep cross-module rules in the root `AGENTS.md`; nested files provide local reminders. Launch these agents in the repository root for work spanning modules.
- Nested `AGENTS.md` files exist only for the core directories. The core block also lists the file `shared_python/MMA_administration.py`, for which Codex, Gemini CLI and Antigravity CLI get no local reminder; the rule in the root `AGENTS.md` covers it.

## 11. Verification

- **Structural checks.** `python3 ai/check_ai_layer.py` checks skills, workflows, `AGENTS.md`, links and anchors, skill references, signposts, the core block, records and the sources named in the ownership map. With `--with-readme` it also checks the links, anchors and skill references in `README.md`, reporting findings there as warnings. CI runs it with this option on every pull request.
- **Semantic checks.** The skill `mma-documentation-consistency` and its verification summary, `.agents/skills/mma-documentation-consistency/references/verification-summary.md`. Their findings are advisory.
- **Tests.** `ai/tests/` runs the structural checks as pytest tests, with `pytest ai -v`. Like the AI support, these tests are optional; MMA's default test run covers the core modules only. The agent recipes in `docker/agents/` have no automated tests: each run checks the agent it installs.

## 12. Ownership map

| Knowledge | Authoritative source |
| --- | --- |
| Core philosophy, physical model and modelling assumptions | The CPC paper on version v1.1.0 ([doi:10.1016/j.cpc.2026.110417](https://doi.org/10.1016/j.cpc.2026.110417), open access) |
| Departures from the paper | `docs/deviations-from-paper.md` |
| Module concepts, numerics and decisive analyses | The module READMEs: [CUPRAD](../../CUPRAD/README.md), [CTDSE](../../1DTDSE/README.md) and [Hankel](../../Hankel/README.md) |
| Input parameters and constraints | [README.md, Inputs](../../README.md#inputs) |
| HDF5 layout, the modules' inputs and outputs | [README.md, HDF5 data organisation](../../README.md#hdf5-data-organisation) and the namelists `shared_python/MMA_administration.py`, `1DTDSE/sources/h5namelist.h` and `CUPRAD/sources/global_variables.f90` |
| Tests, their options and the reference datasets | [README.md, Running unit tests](../../README.md#running-unit-tests) |
| Installation and environment | [README.md, Installations](../../README.md#installations) and the `Dockerfile` |
| AI agents in the Docker image | `docker/agents/README.md`: use, recipes and their contract |
| Execution order | [README.md, Execution pipeline](../../README.md#execution-pipeline) |
| Machine configurations | `Modules/load_modules.sh` |
| Experience with machines | Records in `docs/ai/records/` |
| Commit and pull-request conventions | [CONTRIBUTING.md](../../CONTRIBUTING.md) |
| Core modules and their owners | The core block of `.github/CODEOWNERS` |
| Autonomy defaults and repository rules for agents | [AGENTS.md](../../AGENTS.md) |
| AI-support conventions | This handbook, `docs/ai/README.md` |
| Agent entry points | Signposts generated from `docs/ai/signposts.yml` |

## 13. Planned entities

These entities are planned but do not exist yet; their names are reserved.

| Name | Kind | Purpose | Waits for |
| --- | --- | --- | --- |
| `mma-numerical-validation` | Skill | Compare results before and after a change, as evidence for the numerical-impact classes `roundoff` and `intended` | A comparison script |
| `mma-extend-ai` | Skill | Guide contributors through adding entities to the AI support | Templates that have been used in practice |
| `mma-doxygen-compliance` | Skill | Check source documentation against Doxygen conventions | Written conventions and the choice of a pilot module; Doxygen configurations exist in `1DTDSE/Doxyfile` and `CUPRAD/doxygen/Doxyfile` |
| `environment/mma-env.sh` | Tool | Re-create the environment in non-interactive shells | An up-to-date list of the variables to set; `environment/set_env_vars.sh` no longer matches [README.md, Paths](../../README.md#paths) |

## 14. Changelog

- **Version 3** (2026-11-29):
  - Module contracts are no longer an entity type. The interfaces of the core modules are owned by `README.md` and the namelists ([section 12](#12-ownership-map)); [CONTRIBUTING.md](../../CONTRIBUTING.md) says when a new module joins the core.
  - Every source in the ownership map is a link or a repository path, which the new structural check S9 enforces; the map gained a row for tests and reference datasets ([section 11](#11-verification), [section 12](#12-ownership-map)).
  - The skill `mma-documentation-consistency` has a change-review mode and a full-audit mode, and asks whether statements about the project's state still hold and which files depend on a changed source.
  - The new skill `mma-unit-tests` runs and writes the tests of the core modules. The planned `mma-numerical-validation` covers only comparisons of results before and after a change ([section 13](#13-planned-entities)).
  - The offline tests of the agent recipes were removed. The structural checks accept HTML anchors, and CI runs them with `--with-readme` ([section 11](#11-verification)).
  - Two new principles, soft guidance and testing in the Docker image ([section 1](#1-principles)); [section 5](#5-metadata-and-status) explains how a description decides whether agents use a skill.
  - `AGENTS.md` asks agents to check for a covering workflow or skill before a task. Changing authoritative documentation and changing shared software installations are consequential actions, and agents commit only under the user's own Git identity ([AGENTS.md](../../AGENTS.md)). Documentation and the AI support form a track like the others.
  - Discovery was verified for Claude Code and reported for Antigravity ([section 10](#10-signposts-and-supported-agents)). The planned entities state their purpose ([section 13](#13-planned-entities)).
- **Version 2** (2026-11-27):
  - The AI-support scripts and their tests moved from the former tools directory to `ai/`. The planned environment wrapper is reserved in `environment/` ([section 13](#13-planned-entities)).
  - Antigravity CLI joined the supported agents ([section 10](#10-signposts-and-supported-agents)), with a recipe in `docker/agents/`.
  - Every AI-assisted commit carries a `Numerical-impact:` trailer, `none` when results cannot change ([CONTRIBUTING.md](../../CONTRIBUTING.md)).
  - Links to agent sessions or their IDs never enter files, commits or pull requests ([AGENTS.md](../../AGENTS.md), [CONTRIBUTING.md](../../CONTRIBUTING.md)).
  - `README.md` mentions the optional AI agents in one note in its Docker section; the introduction to the AI support is in `docker/agents/README.md` ([section 1](#1-principles)).
- **Version 1** (2026-11-15): initial conventions.
