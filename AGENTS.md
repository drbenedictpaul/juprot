# AGENTS.md — juProt Project Rules & Guardrails

## 1. Git & Branching Rules
- Always use `master` as the primary branch (NEVER rename to or push to `main`).
- Before starting major v3 changes, create a working branch (e.g., `v3-dev`) or confirm with the user before committing to `master`.
- NEVER commit `.tar`, `.tar.gz`, `.zip`, `.CondaPkg/`, or temporary test PDB files.

## 2. Non-Destructive Editing Rules (STRICT)
- Make surgical, minimal edits only.
- NEVER rewrite, shorten, summarize, or remove existing text, hyperlinks, citations, or styling in:
  - `route("/about")`
  - `route("/how-to-use")`
  - `README.md` / `INSTALL_GUIDE.md`
  - The Development Team footer (`Developed and Maintained by`: Dr. Benedict Christopher Paul (`https://www.drpaul.cc/`), Deepak S P, MSc Biotechnology (`https://deepakshankar810.github.io/portfolio/`), Siva V, MSc Biotechnology (`https://siva1106.github.io/website/`)).
- NEVER place raw Markdown syntax (such as `**bold**` or `[text](url)`) inside HTML strings. Always use valid HTML tags (`<b>`, `<strong>`, `<a href="..." target="_blank">`).

## 3. Julia / Genie.jl / Plotting Technical Constraints
- Always pass `forceparse=false` to `Genie.Renderer.Html.html(...)` when returning inline HTML strings containing CSS/JS/`$` characters.
- Always qualify `Plots.text(...)` explicitly because `text` conflicts with `Genie.Renderer.Html.text`.
- Keep `ENV["GKSwstype"] = "100"` set before plotting for headless compatibility.
- Keep `bootstrap.jl` dynamically reading `ENV["PORT"]` (default `8888` locally; respects cloud `PORT` when deployed).
- For local testing on Linux, run with `JULIA_PYTHONCALL_EXE="@CondaPkg"` (as configured in `bin/server`).
- In `Dockerfile`, NEVER move `Pkg.precompile()` before `COPY . .` (keep dependency install cached, copy source, then precompile).

## 4. Scientific Backwards Compatibility
- Standard small-molecule RCSB PDB complexes (e.g., `3EQM`) AND docked complexes (e.g., AutoDock Vina outputs with empty Chain IDs, `UNL`/`UNK` residue names, and `ENDMDL` records) must remain 100% functional with zero regressions.
- Keep the Results Page section order intact:
  1. Interaction Count Profile (Bar Plot)
  2. Analytical Summary
  3. 2D Spatial Pocket Projection
  4. Interaction Details (Tables)
  5. Downloads
