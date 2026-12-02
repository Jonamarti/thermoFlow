# ADR-0001 — Minimal, reproducible static toolchain

Status: accepted provisionally for the single-page CPU laboratory. Revisit when a concrete limitation appears.

## Context
The original M00 plan proposed npm workspaces, Vite and Vitest. The first public laboratory has instead been implemented and verified using TypeScript, native ES modules, a single npm lockfile, a small static build, Node's built-in test runner, Playwright and Biome. Introducing a second toolchain now would not improve the physical model and would risk regressions in the already validated Pages pipeline.

## Decision
- Keep the single root npm package and exact dependency versions. The logical monorepo has public package entry points under packages/*/src/index.ts; AST dependency checks and the core-only typecheck enforce the dependency direction and prevent browser/Node coupling in the numerical core.
- Keep the static TypeScript build with locally packaged Three.js and relative paths. No CDN or server runtime is needed for Pages.
- Keep node:test for deterministic unit and integration tests and Playwright for browser tests. Biome provides lint and formatting for selected source files.
- Keep the CPU experiment CLI and manual Actions workflow. Exercise a non-default configuration in PR CI when its workflow or implementation changes.
- Do not create a placeholder numerical mesh. Introduce the real mesh API when M02 requires it, using the validated M01 geometry contract.
- The small JS renderer adapter is an explicit exception to strict TypeScript for now; convert and type it when the editor/renderer contract expands.

These are functional alternatives to the initial tooling choices, not a reduction in test coverage or architectural requirements. The owner has requested the physical simulator and maintainability, not a particular bundler or test framework.

## Consequences
The current static app and physical core can be developed and tested independently. The handwritten build is deliberately small; it does not offer Vite's HMR, chunking or package-level publishing. Reconsider Vite/npm workspaces if multiple independent apps, a worker/WASM pipeline, package exports, dependency isolation or build complexity justify them. Reconsider Vitest if mocking, browser component tooling or test performance requires it. Record any migration separately and run the complete physical/browser regression suite.
