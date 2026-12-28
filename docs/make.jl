# SPDX-License-Identifier: AGPL-3.0-only
# Copyright (c) 2026 Younes AJEDDIG

using Documenter
using MultiphaseReactors

makedocs(;
    sitename = "MultiphaseReactors.jl",
    authors = "Younes AJEDDIG",
    modules = [MultiphaseReactors],
    repo = Documenter.Remotes.GitHub("yajeddig", "MultiphaseReactors.jl"),
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        edit_link = "main",
    ),
    pages = [
        "Home" => "index.md",
        "Thermodynamic database" => "database.md",
        "Chemical system" => "chemistry.md",
        "Activity models" => "activity.md",
        "Speciation" => "speciation.md",
        "Reactor model" => "reactor.md",
        "Solids and surfaces" => "solids.md",
        "Rate laws" => "rate_laws.md",
        "Feeds and events" => "feeds.md",
        "Biology" => "biology.md",
        "Observation and data" => "observation.md",
        "Calibration and sensitivity" => "calibration.md",
        "Configuration files" => "configuration.md",
        "Verification" => "verification.md",
        "Known limits" => "limits.md",
        "References" => "references.md",
    ],
    checkdocs = :exports,
)

# Publication on GitHub Pages. Prepared, not activated: only the deployment job of the
# continuous integration sets DEPLOY_DOCS (see .github/workflows/CI.yml), so that a local
# build and the build of a pull request publish nothing.
if get(ENV, "DEPLOY_DOCS", "false") == "true"
    deploydocs(; repo = "github.com/yajeddig/MultiphaseReactors.jl.git", devbranch = "main")
end
