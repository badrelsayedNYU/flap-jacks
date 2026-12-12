# Tool hubs: how work requests move through this repo

The Flap Jacks main project coordinates three tool hubs, each a separate Claude project with access to one engineering tool:

| Hub | Label | Typical work | Usual destination |
|---|---|---|---|
| SolidWorks Hub | `hub:solidworks` | CAD changes, drawings, mass properties, linkage and clearance checks | `cad/` |
| ANSYS Hub | `hub:ansys` | Fluent CFD, Mechanical static and fatigue, modal | `aero/` (CFD), `structures/` (FEA), `controls/case4-modal/` (modal) |
| MATLAB Hub | `hub:matlab` | Simulink SIL, controller tuning, BEM, post-processing | `controls/`, `aero/bem/` |

The hubs and the main project can't message each other, so **GitHub issues and pull requests are the handoff**.

## The loop

1. **Request.** The main project opens an issue from the *Hub request* template and labels it with one `hub:` label. The issue holds the goal, the inputs (repo paths), the expected outputs and where they go, the acceptance checks, and the section owner.
2. **Pick up.** A hub lists its open issues by label:
   `gh api "repos/badrelsayedNYU/flap-jacks/issues?labels=hub:ansys&state=open"`
   It comments on the issue when it starts, and adds the `blocked` label with a comment if an input is missing.
3. **Work.** On a branch named `hub/<tool>/<issue>-<short-slug>` (for example `hub/ansys/12-rig-flap-sweep`). If the hub's environment assigns its own branch name, it uses that one.
4. **Deliver.** The hub opens a pull request into `main` whose body contains `Closes #<issue>`, and adds the `needs-review` label. It does **not** merge.
5. **Review and merge.** The main project checks the PR against the acceptance checks and the existing data in the repo, flags any mismatch to Bebo, then merges and brings the results back to the team.

## Rules for every PR

- **Right folder.** Results go in the section folder named in the issue: `aero/`, `structures/`, `controls/`, `cad/`, `integration/` or `project/`. Nothing new at the top level.
- **Owner credit.** Each section credits its owner by name at the top of its README, and that stays as is. A hub adds its result to that section and says in the PR who the work was for.
- **Units and assumptions.** SI units throughout (state rpm and degrees where used). Every result lists its inputs, model revision (R3 is the analysis basis unless the issue says otherwise), operating point, mesh or solver settings, and assumptions.
- **What gets committed.** Markdown summaries, CSV data, PNG figures and short scripts. No native CAD, STEP, solver case/data files, or large binaries in this public repo: list them in the PR and say where they live.
- **In progress is labelled.** Anything not final is marked **in progress**.
- **Public repo.** Issues and PRs here are public. Never post the OMAE draft, emails, Odoo records, Brightspace material, credentials, or a teammate's unpublished work without the owner's OK. Requests that need unpublished material go to the private `flap-jacks-archive` repo instead, with the same labels and template.

## Labels

| Label | Meaning |
|---|---|
| `hub:solidworks`, `hub:ansys`, `hub:matlab` | Which hub should take the issue |
| `needs-review` | A hub PR is open and waiting on the main project |
| `blocked` | Waiting on an input, a decision or another issue (say which in a comment) |
