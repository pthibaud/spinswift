# Constraints

Last reviewed: 2026-12-23

This file records the naming, documentation, and formatting bar for
`Sources/spinswift/core`. Read it before writing code. Do not weaken it to make a
change pass.

## Floor (always enforced)

- No new `swift-format-ignore` / `swift-format-ignore-file` suppressions.
- No new undocumented declarations in `Sources/spinswift/core`.
- No skipped or deleted tests without a reason in the commit message.
- Every core Swift file starts with the CC BY-SA 4.0 license header.
- Do not change `.swift-format`, the physics-symbol allowlist, or these commands to
  make a change pass.
- Physical behavior and JSON wire keys must not change unless explicitly requested.

## Enforced with commands

| Dimension | Rule | Checked by | Runs at |
|---|---|---|---|
| Formatting | 2-space indent, 100-column lines, no trailing whitespace, line-comment headers | `swift format lint --strict --configuration .swift-format $(git ls-files 'Sources/spinswift/core/*.swift')` | every edit; CI |
| Public docs | Every public declaration has a one-sentence summary and matching parameter/return/throws sections | same `swift-format lint` command (`AllPublicDeclarationsHaveDocumentation`, `BeginDocumentationCommentWithOneLineSummary`, `ValidateDocumentationComments`) | every edit; CI |
| Internal docs & naming | All public/internal declarations in core are documented; identifiers follow the rules below | `python3 scripts/check-core-style.py` | task end; CI |
| Build & tests | Library and tests compile and pass | `swift build`; `PYTHON_LOADER_LOGGING=TRUE PYTHON_VERSION=$(cat .python-version) swift test` | task end; CI |

## Naming rules

- Types, protocols, typealiases: UpperCamelCase (`CIFReader`, `Integrator`, `DMI`).
- Functions, methods, properties, enum cases, parameters: ASCII lowerCamelCase.
- No `get` prefix. Use `compute…` for derived physical calculations, noun names for
  algebraic/lookup operations (`trace()`, `atomicMass(_:)`), and imperative verbs for
  mutating/action methods (`advanceMoments`, `normalize()`, `display()`).
- Booleans read as assertions (`isComputed`, `needsNeighborRebuild`).
- Domain operators (`×`, `°`, `⊗`, `**`) are preserved and documented.
- JSON wire keys are preserved with explicit `CodingKeys` whenever a Codable
  property is renamed.

### Physics-symbol allowlist

Conventional physics notation is allowed as an exception and must stay explicit in
`scripts/check-core-style.py`: single-letter and subscripted constants (`α`, `β`,
`γ`, `δ`, `ε`, `ζ`, `π`, `σ`, `τ`, `χ`, `ω`, `Γ`, `Σ`, `Φ`, `Ω`, `ℏ`, `Δt`, `ΔT`,
`μ_B`, `μ_0`, `k_B`, `g_e`, `τ_ls`) and the local temperature/heat-capacity shorthand
(`T`, `Tc`, `T_ref`, `Te`, `Ti`, `Ts`, `Ce`, `Cp`, `Cs`, `Cp0`, `Kb`, `Gep`, `N_os`).
All other identifiers, including `elementaryCharge`, `atomicNumber`, `Z_short`-style
names, and PascalCase properties, must follow the ASCII lowerCamelCase rule.

## Measured baseline (2026-12-23)

Recorded before the standardization pass; the direction is "must not return".

| Metric | Baseline | Reason / direction |
|---|---|---|
| Default `swift-format lint` warnings in core | 205 (121 casing, 44 non-ASCII, 18 line length, 15 block comments, 5 trailing whitespace, 2 assignment-in-expression) | Shows the pre-existing drift; target is 0 under `.swift-format`. |
| `swift-format` doc-rule warnings in core | 40 missing public docs, 13 summary issues, 7 doc/signature mismatches | Shows missing/stale docs; target is 0. |
| `scripts/check-core-style.py` violations | 66 on the first recorded checker run (42 docs, 21 naming, 3 license) | Target is 0. |

Run the commands above on tracked files only until the untracked
`Sources/spinswift/core/ParallelSpinIntegration.swift` is resolved by its owner.
