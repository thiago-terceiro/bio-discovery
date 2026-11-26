# BioDiscovery Frontend

**Status:** Phase 0 directory skeleton (`BIO-001`). Frontend scaffolding and UI implementation begin in Phase 6 (`BIO-032` onward), after backend scientific workflows are implemented and validated.

## Planned Layout

```text
frontend/src/
  app/                    # Application shell, routing, providers
  components/             # Custom accessible design system primitives & shared UI
  features/
    diseases/             # Disease scope & context explorer
    datasets/             # Dataset metadata, QC & provenance views
    expression/           # Differential expression, volcano plots, heatmaps, PCA
    pathways/             # Pathway enrichment & biological network visualisation
    targets/              # Prioritised targets & supporting/contradictory evidence
    compounds/            # Compound & drug-repurposing hypothesis explorer
    reports/              # Reproducible research report viewer & export
  services/               # Typed API clients
  hooks/                  # TanStack Query and UI hooks
  types/                  # Strict TypeScript domain contracts
```

## Proposed Tooling & Quality Standards (Pending `BIO-005` / Phase 6 Review)

React, TypeScript, Vite, shadcn/ui, TanStack Query, and Plotly reflect the Master Project Plan direction; specific tooling (`pnpm`, Biome), design-system details, accessibility conformance target, localisation scope, and testing libraries (Playwright, Storybook, Vitest) are **proposed defaults pending confirmation in `BIO-005` / Phase 6**.

- **Proposed package manager:** `pnpm` (on Windows PowerShell if `.ps1` execution is restricted, `pnpm.cmd` is present locally, though not yet verified for package installs in Phase 0)
- **Language (baseline):** TypeScript (proposed strict `.ts` / `.tsx` only)
- **Proposed linter & formatter:** Biome (`@biomejs/biome`)
- **Core UI stack (baseline):** React, Vite, TanStack Query, Plotly, shadcn/ui (with proposed internal design system tokens)
- **Proposed accessibility target (pending confirmation):** WCAG 2.1/2.2 Level AAA (`>= 7.0:1` normal text contrast, `44x44px` minimum touch targets, WCAG 2.5.3 Label in Name, full keyboard navigation)
- **Proposed localisation scope (pending confirmation):** English (`en`), Portuguese - Brazil (`pt-BR`), and Spanish (`es`)
- **Proposed testing tools (pending confirmation):** Playwright + `@axe-core/playwright` (E2E & a11y), Storybook + `@storybook/addon-a11y` (component isolation), Vitest (unit tests)
